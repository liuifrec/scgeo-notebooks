#!/usr/bin/env python3
"""Per-mouse CellPhoneDB application with explicit orthology and RNA coverage.

Nothing executes on import. The caller supplies the prepared measured-RNA
AnnData, planned sample roster, and population coverage. All run artifacts must
be written outside this repository. CellPhoneDB supplies expression-based
candidate means; no label-permutation or condition p-value is computed here.
"""
from __future__ import annotations

from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import importlib.metadata
import json
import os
import shutil
from pathlib import Path
import tempfile
import time
import zipfile

import numpy as np
import pandas as pd
from scipy import sparse


SOURCE = "GSE211713"
RECEIVER = "fibroblast/stromal"
SENDERS = ("myeloid", "epithelial", "endothelial", "lymphoid")
STATES = SENDERS + (RECEIVER,)
MIN_CELLS = 30
EXPRESSION_THRESHOLD = 0.10
NORMALIZATION = "log1p(10000 * raw counts / full deposited gene-library total)"
DATABASE_VERSION = "5.0.0"
DATABASE_SHA256 = "b726745421b6c8f091f9b464e1d20fc676908d18a6669a969eb08877f6dff07f"
DATABASE_RELEASE_URL = "https://github.com/ventolab/cellphonedb-data/archive/refs/tags/v5.0.0.zip"
BOOTSTRAP_DRAWS = 2000
BOOTSTRAP_SEED = 1729
_META = ["id_cp_interaction", "interacting_pair", "partner_a", "partner_b", "gene_a", "gene_b",
         "secreted", "receptor_a", "receptor_b", "annotation_strategy", "is_integrin",
         "directionality", "classification"]
_PAIR_KEY = ["id_cp_interaction", "cell_type_a", "cell_type_b"]
_SAMPLE_KEY = ["source_id", "sample_id", "condition"]


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _download_database(target_dir, version):
    from cellphonedb.utils import db_utils
    db_utils.download_database(str(target_dir), version)


def _database_path(data_dir):
    """Obtain the pinned official database, without replacing an existing file."""
    database = Path(data_dir) / f"cellphonedb_database_v{DATABASE_VERSION}" / "cellphonedb.zip"
    if not database.exists():
        database.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".cpdb_download_", dir=database.parent) as temporary:
            stage = Path(temporary)
            _download_database(stage, f"v{DATABASE_VERSION}")
            downloaded = stage / "cellphonedb.zip"
            if not downloaded.is_file() or _sha256(downloaded) != DATABASE_SHA256:
                raise ValueError("Downloaded CellPhoneDB database differs from the pinned v5.0.0 SHA256")
            # Same-filesystem linking installs the verified bytes atomically and
            # refuses to overwrite a file created concurrently by another run.
            try:
                os.link(downloaded, database)
            except FileExistsError:
                pass
    if _sha256(database) != DATABASE_SHA256:
        raise ValueError("Existing CellPhoneDB database differs from the pinned v5.0.0 SHA256; it was not overwritten")
    return database


def _write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def _same(a, b):
    if pd.isna(a) or pd.isna(b):
        return bool(pd.isna(a) and pd.isna(b))
    return bool(a == b)


def _strict_bool(series, name):
    def convert(value):
        if isinstance(value, (bool, np.bool_)):
            return bool(value)
        if isinstance(value, str) and value.lower() in {"true", "false"}:
            return value.lower() == "true"
        raise ValueError(f"{name} contains an invalid boolean: {value!r}")
    return series.map(convert)


def _unique(frame, keys, name):
    if frame[keys].isna().any().any() or frame.duplicated(keys).any():
        raise ValueError(f"{name} requires complete unique keys {keys}")


def _database_model(database, orthology, features):
    """Resolve required proteins conservatively using the actual database ZIP."""
    with zipfile.ZipFile(database) as archive:
        tables = {name.removesuffix(".csv"): pd.read_csv(archive.open(name)) for name in (
            "protein_table.csv", "gene_table.csv", "complex_table.csv",
            "complex_composition_table.csv", "multidata_table.csv", "interaction_table.csv",
            "receptor_to_transcription_factor.csv")}
    proteins, genes = tables["protein_table"], tables["gene_table"]
    multidata, interactions = tables["multidata_table"], tables["interaction_table"]
    composition = tables["complex_composition_table"]
    for frame, key, name in ((proteins, "id_protein", "database proteins"),
                             (multidata, "id_multidata", "database multidata"),
                             (interactions, "id_cp_interaction", "database interactions")):
        _unique(frame, [key], name)
    for column in ("is_complex", "receptor", "secreted", "integrin"):
        multidata[column] = _strict_bool(multidata[column], f"multidata.{column}")
    interactions["is_ppi"] = _strict_bool(interactions["is_ppi"], "interaction.is_ppi")
    _unique(composition, ["complex_multidata_id", "protein_multidata_id"], "complex components")
    md = multidata.set_index("id_multidata")
    pg = genes.merge(proteins[["id_protein", "protein_multidata_id"]], left_on="protein_id",
                     right_on="id_protein", how="left", validate="many_to_one")
    if pg["protein_multidata_id"].isna().any():
        raise ValueError("Database gene references a missing protein")
    required_orthology = {"mouse_ensembl_id", "mouse_symbol", "human_ensembl_id", "human_symbol",
                          "orthology_type", "orthology_confidence", "status"}
    if not required_orthology <= set(orthology.columns):
        raise ValueError("Strict orthology table is missing required provenance fields")
    for column in ("mouse_ensembl_id", "human_ensembl_id", "human_symbol"):
        _unique(orthology, [column], f"strict orthology {column}")
    if (not orthology["orthology_type"].eq("ortholog_one2one").all()
            or not pd.to_numeric(orthology["orthology_confidence"], errors="raise").eq(1).all()
            or not orthology["status"].eq("retained_confident_one2one").all()):
        raise ValueError("Only explicitly retained confident one-to-one orthology is accepted")
    orth = orthology.set_index("human_ensembl_id")
    features = set(features)
    genes_per_protein = {int(key): group for key, group in pg.groupby("protein_multidata_id", sort=True)}
    proteins_per_gene = pg.groupby("ensembl")["protein_multidata_id"].nunique()
    component_map = {}
    for protein in proteins.itertuples(index=False):
        pid = int(protein.protein_multidata_id)
        group = genes_per_protein.get(pid, pg.iloc[:0])
        human_ids = sorted(set(group["ensembl"].dropna().astype(str)))
        names = sorted(set(group["gene_name"].dropna().astype(str)))
        item = {"protein_multidata_id": pid, "uniprot": str(md.loc[pid, "name"]),
                "protein_name": str(protein.protein_name), "db_human_ensembl_ids": ";".join(human_ids),
                "db_gene_name": names[0] if len(names) == 1 else None,
                "human_ensembl_id": human_ids[0] if len(human_ids) == 1 else None,
                "human_symbol": None, "mouse_ensembl_id": None, "mouse_symbol": None}
        if not human_ids:
            status = "missing_database_gene"
        elif len(human_ids) != 1:
            status = "ambiguous_protein_to_gene"
        elif proteins_per_gene.loc[human_ids[0]] != 1:
            status = "ambiguous_gene_to_protein"
        elif len(names) != 1:
            status = "ambiguous_database_gene_name"
        elif human_ids[0] not in orth.index:
            status = "strict_orthology_unavailable"
        else:
            match = orth.loc[human_ids[0]]
            item.update(human_symbol=str(match.human_symbol), mouse_ensembl_id=str(match.mouse_ensembl_id),
                        mouse_symbol=None if pd.isna(match.mouse_symbol) else str(match.mouse_symbol))
            status = "mapped" if item["mouse_ensembl_id"] in features else "mouse_feature_unavailable"
        item["mapping_status"] = status
        component_map[pid] = item
    partner_components = {}
    for key, row in md.iterrows():
        if not row.is_complex:
            partner_components[int(key)] = [int(key)]
            continue
        group = composition[composition["complex_multidata_id"].eq(key)]
        components = sorted(group["protein_multidata_id"].astype(int).tolist())
        if not components or any(pid not in component_map for pid in components):
            raise ValueError(f"Missing required protein component for database complex {row['name']}")
        if not group["total_protein"].eq(len(components)).all():
            raise ValueError(f"Inconsistent required component count for database complex {row['name']}")
        partner_components[int(key)] = components
    tf_table = tables["receptor_to_transcription_factor"].drop_duplicates()
    tf_priors = {str(name): sorted(set(group["TF"].dropna().astype(str)))
                 for name, group in tf_table.groupby("Receptor", sort=True)}
    selected = interactions[interactions["is_ppi"] & interactions["directionality"].eq("Ligand-Receptor")]
    if selected.duplicated(["multidata_1_id", "multidata_2_id"]).any():
        raise ValueError("Directional protein interaction universe has duplicate molecular pairs")
    rows = []
    for interaction in selected.itertuples(index=False):
        a_id, b_id = int(interaction.multidata_1_id), int(interaction.multidata_2_id)
        a, b = md.loc[a_id], md.loc[b_id]
        a_gene = None if a.is_complex else component_map[a_id]["db_gene_name"]
        b_gene = None if b.is_complex else component_map[b_id]["db_gene_name"]
        a_label, b_label = (a["name"] if a.is_complex else a_gene), (b["name"] if b.is_complex else b_gene)
        a_label = str(a["name"]) if a_label is None else str(a_label)
        b_label = str(b["name"]) if b_label is None else str(b_label)
        prior_key = str(b["name"]) if b.is_complex else b_gene
        priors = tf_priors.get(prior_key, [])
        rows.append({"id_cp_interaction": str(interaction.id_cp_interaction),
            "interacting_pair": f"{a_label}_{b_label}",
            "partner_a": f"{'complex' if a.is_complex else 'simple'}:{a['name']}",
            "partner_b": f"{'complex' if b.is_complex else 'simple'}:{b['name']}",
            "gene_a": a_gene, "gene_b": b_gene, "secreted": bool(a.secreted or b.secreted),
            "secreted_a": bool(a.secreted), "secreted_b": bool(b.secreted),
            "transmembrane_a": a.get("transmembrane", None), "transmembrane_b": b.get("transmembrane", None),
            "receptor_a": bool(a.receptor), "receptor_b": bool(b.receptor),
            "annotation_strategy": str(interaction.annotation_strategy),
            "is_integrin": bool(a.integrin or b.integrin), "directionality": "Ligand-Receptor",
            "classification": interaction.classification, "db_multidata_a": a_id, "db_multidata_b": b_id,
            "interaction_prior_source": str(interaction.source), "is_ppi": True,
            "receiver_tf_prior": ";".join(priors),
            "receiver_tf_prior_source": "CellPhoneDB-data v5.0.0 receptor_to_transcription_factor.csv",
            "receiver_tf_prior_evidence_status": "database_prior_only",
            "receiver_tf_activity_measured": False})
    universe = pd.DataFrame(rows).sort_values("id_cp_interaction").reset_index(drop=True)
    if universe.empty:
        raise ValueError("No directional protein-protein interactions in the supplied database")
    feature_map = pd.DataFrame(component_map.values())
    participating = set(interactions["multidata_1_id"]) | set(interactions["multidata_2_id"])
    participating_proteins = {pid for partner in participating for pid in partner_components[int(partner)]}
    feature_map["participates_in_database_interaction"] = feature_map["protein_multidata_id"].isin(participating_proteins)
    inputs = feature_map[feature_map["mapping_status"].eq("mapped") &
                         feature_map["participates_in_database_interaction"]].sort_values("human_ensembl_id").copy()
    for column in ("human_ensembl_id", "mouse_ensembl_id"):
        _unique(inputs, [column], "native CellPhoneDB input feature map")
    return {"universe": universe, "component_map": component_map,
            "partner_components": partner_components, "feature_map": feature_map, "input_map": inputs}


def _validate_design(adata, roster, coverage):
    for frame, columns, name in ((adata.obs, _SAMPLE_KEY + ["state"], "measured cell metadata"),
                                 (roster, _SAMPLE_KEY + ["contrast_id", "group0", "group1", "donor_id"], "roster"),
                                 (coverage, _SAMPLE_KEY + ["state", "n_cells", "measurement_status", "analysis_status"], "coverage")):
        if not set(columns) <= set(frame.columns) or frame[columns].isna().any().any():
            raise ValueError(f"{name} has missing required identities or coverage fields")
    _unique(roster, ["source_id", "sample_id"], "planned samples")
    _unique(roster, ["source_id", "donor_id"], "independent mouse donor identity")
    _unique(coverage, _SAMPLE_KEY + ["state"], "sample/state coverage")
    if len(roster) != 9 or roster["condition"].value_counts().to_dict() != {"control": 5, "late_17Gy": 4}:
        raise ValueError("This application requires the planned five control and four late-irradiated independent mice")
    if (not roster["source_id"].eq(SOURCE).all() or not roster["group0"].eq("control").all()
            or not roster["group1"].eq("late_17Gy").all() or roster["contrast_id"].nunique() != 1):
        raise ValueError("Unexpected source, contrast direction, or study design")
    expected = roster[_SAMPLE_KEY].sort_values(_SAMPLE_KEY).reset_index(drop=True)
    observed = adata.obs[_SAMPLE_KEY].astype(str).drop_duplicates().sort_values(_SAMPLE_KEY).reset_index(drop=True)
    if not observed.equals(expected.astype(str)):
        raise ValueError("Measured sample and condition identities differ from the planned roster")
    coverage_samples = coverage[_SAMPLE_KEY].drop_duplicates().sort_values(_SAMPLE_KEY).reset_index(drop=True)
    if not coverage_samples.astype(str).equals(expected.astype(str)):
        raise ValueError("Population coverage has foreign or missing sample/condition identities")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Measured cell and gene identifiers must be unique")
    if "counts" not in adata.layers or adata.layers["counts"].shape != adata.shape:
        raise ValueError("The full-gene raw counts layer is required")
    for row in coverage.itertuples(index=False):
        actual = int((adata.obs["sample_id"].eq(row.sample_id) & adata.obs["state"].eq(row.state)).sum())
        if isinstance(row.n_cells, (bool, np.bool_)) or row.n_cells != actual:
            raise ValueError(f"Coverage count differs from measured cells: {row.sample_id}/{row.state}")
        status = "absent" if actual == 0 else "observed"
        if row.measurement_status != status:
            raise ValueError("Population observed/absent status contradicts its measured cell count")
        if row.state in STATES:
            analysis = "absent" if actual == 0 else ("eligible" if actual >= MIN_CELLS else "insufficient_cells")
            if row.analysis_status != analysis:
                raise ValueError("Population analysis_status does not implement the predeclared 30-cell rule")
    required = pd.MultiIndex.from_product([roster["sample_id"], STATES], names=["sample_id", "state"])
    if not required.isin(pd.MultiIndex.from_frame(coverage[["sample_id", "state"]])).all():
        raise ValueError("Coverage must retain every planned sample and candidate population, including zero counts")
    # Check the all-gene denominator on deterministic cells before any feature
    # restriction. This verifies the preparation contract without a dense copy.
    check_ids = np.linspace(0, adata.n_obs - 1, min(64, adata.n_obs), dtype=int)
    counts = sparse.csr_matrix(adata.layers["counts"][check_ids], dtype=np.float64)
    observed_x = sparse.csr_matrix(adata.X[check_ids], dtype=np.float64)
    if np.any(~np.isfinite(counts.data)) or np.any(counts.data < 0):
        raise ValueError("Raw counts contain nonfinite or negative values")
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if np.any(totals <= 0):
        raise ValueError("Retained cells must have positive full-gene library totals")
    expected_x = sparse.diags(10000.0 / totals) @ counts
    np.log1p(expected_x.data, out=expected_x.data)
    residual = (observed_x - expected_x).tocsr()
    maximum = float(np.max(np.abs(residual.data))) if residual.nnz else 0.0
    if maximum > 1e-6:
        raise ValueError(f"AnnData.X is not the declared all-gene log1p(CP10k) normalization: residual={maximum}")
    return {"n_normalization_check_cells": len(check_ids), "normalization_max_abs_residual": maximum}


def _population_expression(adata, sample_mask, input_map, coverage):
    columns = adata.var_names.get_indexer(input_map["mouse_ensembl_id"])
    if (columns < 0).any():
        raise ValueError("Mapped input gene disappeared from measured RNA")
    expression = {}
    for state in STATES:
        count = int(coverage.loc[state, "n_cells"])
        eligible = coverage.loc[state, "analysis_status"] == "eligible"
        mask = sample_mask & adata.obs["state"].eq(state).to_numpy()
        if int(mask.sum()) != count:
            raise ValueError("Sample expression and coverage population identities differ")
        if not eligible:
            continue
        x = sparse.csr_matrix(adata.X[mask][:, columns], dtype=np.float64)
        counts = sparse.csr_matrix(adata.layers["counts"][mask][:, columns])
        if np.any(~np.isfinite(x.data)) or np.any(x.data < 0) or np.any(counts.data < 0):
            raise ValueError("Eligible mapped RNA contains invalid expression values")
        means = np.asarray(x.mean(axis=0)).ravel()
        detected = np.asarray((counts > 0).sum(axis=0)).ravel().astype(np.int64)
        for pid, mean, numerator in zip(input_map["protein_multidata_id"], means, detected):
            expression[(state, int(pid))] = {"mean_log1p_cp10k": float(mean),
                "fraction_expressing": int(numerator) / count,
                "n_detected": int(numerator), "n_population": count}
    return expression


def _partner_support(partner_id, state, coverage, model, expression):
    """Assess all required components; missing components never become zeros."""
    components = model["partner_components"][int(partner_id)]
    population_status = str(coverage.loc[state, "analysis_status"])
    details, reasons = [], []
    for pid in components:
        component = model["component_map"][pid]
        detail = {key: component[key] for key in ("protein_multidata_id", "uniprot", "db_gene_name",
                  "human_ensembl_id", "human_symbol", "mouse_ensembl_id", "mouse_symbol", "mapping_status")}
        detail.update(mean_log1p_cp10k=None, fraction_expressing=None, n_detected=None,
                      n_population=None, expression_threshold_pass=None)
        if population_status != "eligible":
            reason = "population_absent" if population_status == "absent" else "insufficient_cells"
        elif component["mapping_status"] != "mapped":
            reason = component["mapping_status"]
        elif (state, pid) not in expression:
            reason = "measured_expression_unavailable"
        else:
            detail.update(expression[(state, pid)])
            detected, denominator = detail["n_detected"], detail["n_population"]
            if (isinstance(detected, (bool, np.bool_)) or not isinstance(detected, (int, np.integer))
                    or denominator != int(coverage.loc[state, "n_cells"])
                    or not 0 <= detected <= denominator):
                raise ValueError("Component detection counts do not match the measured population denominator")
            # Sparse mean accumulation can put exactly 34/340 just above 0.1.
            # Compare the declared decimal threshold by integer cross-products.
            threshold = Fraction(str(EXPRESSION_THRESHOLD))
            passed = detected * threshold.denominator > denominator * threshold.numerator
            detail["expression_threshold_pass"] = bool(passed)
            reason = "supported" if passed else "below_expression_threshold"
        detail["support_status"] = reason
        details.append(detail)
        if reason != "supported":
            reasons.append(reason)
    measured = all(row["mean_log1p_cp10k"] is not None for row in details)
    result = {"status": "supported" if not reasons else ";".join(sorted(set(reasons))),
              "n_required": len(components),
              "n_measured": sum(row["mean_log1p_cp10k"] is not None for row in details),
              "minimum_mean": min(row["mean_log1p_cp10k"] for row in details) if measured else np.nan,
              "minimum_fraction": min(row["fraction_expressing"] for row in details) if measured else np.nan,
              "details": json.dumps(details, separators=(",", ":"), sort_keys=True, allow_nan=False)}
    return result


def _native_cpdb(counts_path, metadata_path, database, output):
    from cellphonedb.src.core.methods import cpdb_analysis_method
    return cpdb_analysis_method.call(
        cpdb_file_path=str(database), meta_file_path=str(metadata_path), counts_file_path=str(counts_path),
        counts_data="ensembl", output_path=str(output), threshold=EXPRESSION_THRESHOLD,
        result_precision=6, separator="|", output_suffix="per_mouse", score_interactions=False,
        threads=1, debug=False,
    )


def _sample_candidates(model, raw, sample, coverage, expression, method_version, native_status):
    base = model["universe"]
    result = base.loc[base.index.repeat(len(SENDERS))].reset_index(drop=True).copy()
    result["cell_type_a"] = np.tile(SENDERS, len(base))
    result["cell_type_b"] = RECEIVER
    result["cell_type_pair"] = result["cell_type_a"] + "|" + RECEIVER
    for column in _SAMPLE_KEY:
        result[column] = getattr(sample, column)
    result["method"], result["method_version"] = "analysis", method_version
    result["database_version"], result["normalization"] = DATABASE_VERSION, NORMALIZATION
    result["direction_status"], result["direction_basis"] = "a_to_b", "cpdb_directionality"
    result["sender"], result["receiver"] = result["cell_type_a"], result["cell_type_b"]
    result["sender_partner"], result["receiver_partner"] = result["partner_a"], result["partner_b"]
    result["ligand_partner"], result["receptor_partner"] = result["partner_a"], result["partner_b"]
    result["donor_id"] = getattr(sample, "donor_id", sample.sample_id)
    result["pool_id"] = getattr(sample, "pool_id", None)
    result["population_pair_type"] = np.where(result.sender.eq(result.receiver), "same-population", "between-populations")
    result["directionality_source"] = "interaction_catalog"
    for side, role in (("a", "ligand"), ("b", "receptor")):
        for field in ("secreted", "transmembrane"):
            if f"{field}_{side}" in result:
                result[f"{role}_{field}"] = result[f"{field}_{side}"]
    result["pvalue"], result["significant_mean"], result["interaction_score"] = np.nan, np.nan, np.nan
    if raw.empty:
        result["cpdb_raw_mean"] = np.nan
        returned = np.zeros(len(result), dtype=bool)
    else:
        _unique(raw, _PAIR_KEY, "imported per-mouse CellPhoneDB interactions")
        lookup = raw.set_index(_PAIR_KEY)
        wanted = pd.MultiIndex.from_frame(result[_PAIR_KEY])
        returned = wanted.isin(lookup.index)
        matched = lookup.reindex(wanted).reset_index(drop=True)
        for column in set(_META) - {"id_cp_interaction"}:
            if not all(_same(a, b) for a, b in zip(result.loc[returned, column], matched.loc[returned, column])):
                raise ValueError(f"Native CellPhoneDB changed candidate molecular identity in {column}")
        for field in ("sender", "receiver", "sender_partner", "receiver_partner", "direction_status"):
            if field in matched and not result.loc[returned, field].eq(matched.loc[returned, field]).all():
                raise ValueError("Canonical import molecular/cellular roles differ from planned roles: " + field)
        result["cpdb_raw_mean"] = matched["mean"].to_numpy()
    result["cpdb_result_status"] = np.where(returned, "returned", "not_returned")
    result["native_run_status"] = native_status
    support = {}
    for state in STATES:
        ids = set(base["db_multidata_b"]) if state == RECEIVER else set(base["db_multidata_a"])
        for pid in ids:
            support[(state, pid)] = _partner_support(pid, state, coverage, model, expression)
    ligand, receptor = [], []
    for row in result.itertuples(index=False):
        ligand.append(support[(row.sender, row.db_multidata_a)])
        receptor.append(support[(RECEIVER, row.db_multidata_b)])
    for side, records in (("ligand", ligand), ("receptor", receptor)):
        for key, suffix in (("status", "subunit_status"), ("n_required", "n_required_subunits"),
                            ("n_measured", "n_measured_subunits"), ("minimum_mean", "min_subunit_mean"),
                            ("minimum_fraction", "min_expression_fraction"), ("details", "subunit_rna_json")):
            result[f"{side}_{suffix}"] = [record[key] for record in records]
    supported = result["ligand_subunit_status"].eq("supported") & result["receptor_subunit_status"].eq("supported")
    result["required_subunit_status"] = ["supported" if a["status"] == b["status"] == "supported"
        else f"ligand:{a['status']}|receptor:{b['status']}" for a, b in zip(ligand, receptor)]
    result["molecular_coverage_status"] = np.where(supported, "supported", "unsupported")
    result["mean_for_condition_summary"] = result["cpdb_raw_mean"].where(supported & returned)
    # The numerical quantity used as evidence has passed the predeclared RNA
    # coverage screen. The unfiltered native quantity remains separate above.
    result["mean"] = result["cpdb_raw_mean"]  # canonical upstream quantity, never overwritten by coverage
    result["estimate"] = result["mean_for_condition_summary"]
    result["interaction_eligible"] = result["estimate"].notna()
    result["mean_status"] = np.where(result["mean"].notna(), "reported", "unavailable")
    result["communication_evidence_status"] = "mouse_RNA_orthology_translated_human_interaction_prior"
    result["mean_support_rule"] = "both populations >=30 cells; every required mapped subunit fraction >0.10; native mean returned"
    for side, states in (("a", result["cell_type_a"]), ("b", result["cell_type_b"])):
        result[f"n_cells_{side}"] = states.map(coverage["n_cells"]).astype(int)
        result[f"population_status_{side}"] = states.map(coverage["measurement_status"])
        result[f"population_analysis_status_{side}"] = states.map(coverage["analysis_status"])
    for side, role in (("a", "sender"), ("b", "receiver")):
        result[f"{role}_n_cells"] = result[f"n_cells_{side}"]
        result[f"{role}_population_status"] = result[f"population_status_{side}"]
    absent = result["n_cells_a"].eq(0) | result["n_cells_b"].eq(0)
    insufficient = result["n_cells_a"].lt(MIN_CELLS) | result["n_cells_b"].lt(MIN_CELLS)
    result["coverage_status"] = np.select([absent, insufficient], ["population_absent", "insufficient_cells"], default="observed")
    x, y = result["ligand_min_subunit_mean"].to_numpy(), result["receptor_min_subunit_mean"].to_numpy()
    expected = (x > 0) * (y > 0) * (x + y) / 2
    comparable = np.isfinite(x) & np.isfinite(y) & result["cpdb_raw_mean"].notna().to_numpy()
    result["direct_component_mean"] = expected
    errors = np.abs(result["cpdb_raw_mean"].to_numpy()[comparable] - expected[comparable])
    if not np.allclose(result["cpdb_raw_mean"].to_numpy()[comparable], expected[comparable], rtol=1e-5, atol=1e-5):
        raise ValueError(f"Native means disagree with directly measured subunits for {sample.sample_id}; max residual {errors.max()}")
    audit = {"sample_id": sample.sample_id, "n_candidates": len(result), "n_native_returned": int(returned.sum()),
             "n_supported": int(result["mean_for_condition_summary"].notna().sum()),
             "n_native_direct_mean_checks": int(comparable.sum()),
             "max_native_direct_mean_abs_residual": float(errors.max()) if len(errors) else None,
             "native_mean_check_rtol": 1e-5, "native_mean_check_atol": 1e-5,
             "identity_conflicts": 0, "duplicate_candidate_keys": 0}
    _unique(result, _SAMPLE_KEY + _PAIR_KEY, "planned candidate sample rows")
    return result, audit


def _condition_contrasts(candidates, roster):
    """Equal-mouse unpaired summaries conditional on explicit molecular support."""
    contrast = roster[["source_id", "contrast_id", "group0", "group1"]].drop_duplicates()
    if len(contrast) != 1:
        raise ValueError("This application summarizes one explicitly declared contrast")
    definition = contrast.iloc[0].to_dict()
    groups = [definition["group0"], definition["group1"]]
    planned = roster.groupby("condition")["sample_id"].nunique()
    _unique(candidates, _SAMPLE_KEY + ["id_cp_interaction", "sender", "receiver"], "contrast sample inputs")
    rows = []
    for key, block in candidates.groupby(["id_cp_interaction", "sender", "receiver"], sort=True):
        values = []
        for condition in groups:
            subset = block[block["condition"].eq(condition)].sort_values("sample_id")
            x = subset["mean_for_condition_summary"].dropna().to_numpy(float)
            if not np.isfinite(x).all():
                raise ValueError("Supported per-mouse mean contains a nonfinite value")
            values.append(x)
        control, late = values
        n0, n1 = len(control), len(late)
        record = {**definition, "id_cp_interaction": key[0], "sender": key[1], "receiver": key[2],
            "interacting_pair": block["interacting_pair"].iloc[0], "n_control": n0, "n_late": n1,
            "n_planned_control": int(planned[groups[0]]), "n_planned_late": int(planned[groups[1]]),
            "control_mean": np.nan, "late_mean": np.nan, "difference": np.nan,
            "ci_low": np.nan, "ci_high": np.nan, "loo_same_sign_fraction": np.nan,
            "loo_min_difference": np.nan, "loo_max_difference": np.nan,
            "status": "insufficient_biological_coverage", "bootstrap_draws": BOOTSTRAP_DRAWS,
            "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_unit": "independent_mouse",
            "summary_quantity": "coverage_screened_native_partner_expression_mean",
            "condition_pvalue_computed": False,
            "eligible_control_samples": ";".join(block.loc[block.condition.eq(groups[0]) & block.mean_for_condition_summary.notna(), "sample_id"].sort_values()),
            "eligible_late_samples": ";".join(block.loc[block.condition.eq(groups[1]) & block.mean_for_condition_summary.notna(), "sample_id"].sort_values()),
            **{k: block[k].iloc[0] for k in ("ligand_partner", "receptor_partner", "direction_status", "direction_basis", "population_pair_type") if k in block},
            "interpretation": "descriptive candidate expression difference conditional on subunit support; no causal signaling inference"}
        if n0 >= 3 and n1 >= 3:
            # Identical fixed draws for candidates with identical retained sample
            # sizes, with a stable sample ordering. No cell-number weighting.
            rng = np.random.default_rng(BOOTSTRAP_SEED)
            boot0 = control[rng.integers(0, n0, size=(BOOTSTRAP_DRAWS, n0))].mean(axis=1)
            boot1 = late[rng.integers(0, n1, size=(BOOTSTRAP_DRAWS, n1))].mean(axis=1)
            difference = float(late.mean() - control.mean())
            interval = np.quantile(boot1 - boot0, [0.025, 0.975])
            leave_one_out = np.r_[late.mean() - (control.sum() - control) / (n0 - 1),
                                   (late.sum() - late) / (n1 - 1) - control.mean()]
            same_sign = float(np.mean(np.sign(leave_one_out) == np.sign(difference))) if difference != 0 else np.nan
            record.update(control_mean=float(control.mean()), late_mean=float(late.mean()), difference=difference,
                          ci_low=float(interval[0]), ci_high=float(interval[1]), loo_same_sign_fraction=same_sign,
                          loo_min_difference=float(leave_one_out.min()), loo_max_difference=float(leave_one_out.max()),
                          status="descriptive")
        rows.append(record)
    return pd.DataFrame(rows)


def _reuse_native(source, destination, native, sample, expected, prepared_sha):
    """Verify frozen native inputs and provenance before copying native outputs.

    Downstream support/import tables are deliberately recomputed. An explicitly
    requested reuse never falls back to a fresh upstream run on a mismatch.
    """
    import anndata as ad
    source = Path(source).resolve()
    manifest = json.loads((source / "checksums.json").read_text())
    verified = {}

    def checked(relative, expected_sha=None):
        path = source / relative
        sha = expected_sha or manifest.get(str(relative))
        if not sha or _sha256(path) != sha:
            raise ValueError(f"Native reuse hash mismatch: {relative}")
        verified[str(relative)] = sha
        return path

    summary = json.loads(checked(Path("analysis_summary.json")).read_text())
    if summary["input_sha256"] != prepared_sha:
        raise ValueError("Native reuse prepared input differs")
    prefix = Path("cellphonedb") / sample.sample_id
    prior = json.loads(checked(prefix / "import_provenance.json").read_text())
    identities = {"source_id": sample.source_id, "sample_id": sample.sample_id,
                  "condition": sample.condition, "donor_id": getattr(sample, "donor_id", sample.sample_id)}
    for name, value in {**expected, **identities}.items():
        if prior.get(name) != value:
            raise ValueError(f"Native reuse provenance differs: {name}")
    original = checked(prefix / "native_input.h5ad", prior["native_input_sha256"])
    stored = ad.read_h5ad(original)
    pd.testing.assert_frame_equal(stored.obs.astype(object), native.obs.astype(object), check_dtype=False)
    pd.testing.assert_frame_equal(stored.var.astype(object), native.var.astype(object), check_dtype=False)
    if stored.shape != native.shape or (stored.X != native.X).nnz or stored.uns != native.uns:
        raise ValueError("Native reuse matrix, feature order or normalization differs")
    metadata = checked(prefix / "native_metadata.tsv")
    pd.testing.assert_frame_equal(pd.read_csv(metadata, sep="\t"),
                                 native.obs[["cell_type"]].reset_index().astype(object), check_dtype=False)
    paths = [original, metadata, checked(prefix / "input_cell_identity_map.tsv.gz"),
             checked(prefix / "native_means.tsv")]
    paths += [checked(p.relative_to(source)) for p in sorted((source / prefix / "raw").glob("*")) if p.is_file()]
    # CPDB 5.0.1 returns float32 means in memory, while TSV reads default to
    # float64. Restore only a dtype whose values match the archived raw imports
    # exactly; no estimates or downstream support are reused or substituted.
    wide = pd.read_csv(source / prefix / "native_means.tsv", sep="\t")
    imported = pd.read_csv(checked(prefix / "imported_interactions.csv.gz"), low_memory=False)
    present = imported[imported.id_cp_interaction.isin(wide.id_cp_interaction)]
    pair_columns = [c for c in wide if "|" in c]
    lookup = wide.set_index('id_cp_interaction')[pair_columns]
    values = np.array([lookup.loc[r.id_cp_interaction, r.cell_type_pair] for r in present.itertuples()])
    expected_means = present['mean'].to_numpy(float)
    replay_dtype = 'float64'
    if not np.array_equal(values, expected_means, equal_nan=True):
        if not np.array_equal(values.astype(np.float32).astype(float), expected_means, equal_nan=True):
            raise ValueError('Native reuse raw scores differ from archived imported values')
        wide[pair_columns] = wide[pair_columns].astype(np.float32)
        replay_dtype = 'float32'
    for path in paths:
        target = destination / path.relative_to(source / prefix)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
    _write_json(destination / "native_reuse_receipt.json", {
        "status": "verified_native_reuse", "source_run": str(source),
        "source_checksums_sha256": _sha256(source / "checksums.json"),
        "prepared_sha256": prepared_sha, "identities": identities,
        "verified_native_parameters": expected, "verified_files": verified,
        "native_score_replay_dtype": replay_dtype, "archived_raw_score_values_equal": True,
        "matrix_and_cell_feature_order_equal": True, "upstream_reexecuted": False,
        "downstream_support_recomputed": True})
    return wide, prior["native_run_status"]


def run_cellphonedb(adata, roster, coverage, data_dir: Path, output: Path, *, reuse_from=None):
    """Run native simple analysis per mouse and return candidates and contrasts.

    Candidate rows cover all nine planned mice and four sender compartments for
    every directional protein-protein database interaction. Missing orthology,
    components, populations, and native results stay unavailable. Raw means and
    every required component's measured RNA evidence are retained separately.
    CellSign receptor-to-TF relationships are database priors only; no TF activity
    is supplied to CellPhoneDB or inferred by this stage.
    """
    import anndata as ad
    import scgeo as sg

    started = time.perf_counter()
    data_dir, output = Path(data_dir).resolve(), Path(output).resolve()
    repository = Path(__file__).resolve().parents[1]
    if output == repository or repository in output.parents:
        raise ValueError("CellPhoneDB run artifacts must be written outside the Git repository")
    output.mkdir(parents=True, exist_ok=True)
    run_root = output / "cellphonedb"
    run_root.mkdir(parents=True, exist_ok=True)
    roster, coverage = roster.copy(deep=True), coverage.copy(deep=True)
    normalization_audit = _validate_design(adata, roster, coverage)
    database = _database_path(data_dir)
    orthology_path = data_dir / "orthology/strict_mouse_human.csv"
    orthology = pd.read_csv(orthology_path)
    model = _database_model(database, orthology, adata.var_names)
    model["feature_map"].to_csv(run_root / "protein_orthology_mapping_audit.csv", index=False)
    model["input_map"].to_csv(run_root / "native_input_feature_map.csv", index=False)
    model["universe"].to_csv(run_root / "directional_protein_interaction_universe.csv", index=False)
    method_version = importlib.metadata.version("cellphonedb")
    input_map = model["input_map"]
    feature_positions = adata.var_names.get_indexer(input_map["mouse_ensembl_id"])
    if (feature_positions < 0).any():
        raise ValueError("Native input feature map contains an unmeasured mouse gene")
    summaries, run_audits = [], []
    database_sha, orthology_sha = _sha256(database), _sha256(orthology_path)
    prepared_sha = _sha256(data_dir / "prepared.h5ad") if reuse_from is not None else None
    for sample in roster.sort_values("sample_id").itertuples(index=False):
        sample_start = time.perf_counter()
        sample_out = run_root / sample.sample_id
        sample_out.mkdir(parents=True, exist_ok=True)
        sample_mask = adata.obs["sample_id"].eq(sample.sample_id).to_numpy()
        cov = coverage[coverage["sample_id"].eq(sample.sample_id)].set_index("state")
        eligible_states = [state for state in STATES if cov.loc[state, "analysis_status"] == "eligible"]
        chosen = sample_mask & adata.obs["state"].isin(eligible_states).to_numpy()
        native_status = "not_run_no_eligible_populations"
        imported = None
        raw = pd.DataFrame()
        if chosen.any() and len(input_map):
            safe_ids = pd.Index([f"cell_{i:08d}" for i in range(int(chosen.sum()))], name="Cell")
            native_obs = pd.DataFrame({"cell_type": adata.obs.loc[chosen, "state"].astype(str).to_numpy(),
                                      "original_cell_id": adata.obs_names[chosen].astype(str)}, index=safe_ids)
            native_var = input_map.set_index("human_ensembl_id")[["mouse_ensembl_id", "mouse_symbol", "human_symbol"]].copy()
            native_var.index.name = "human_ensembl_id"
            native = ad.AnnData(X=sparse.csr_matrix(adata.X[chosen][:, feature_positions]), obs=native_obs, var=native_var)
            native.uns["normalization_provenance"] = NORMALIZATION
            counts_path, metadata_path = sample_out / "native_input.h5ad", sample_out / "native_metadata.tsv"
            if reuse_from is not None:
                wide, native_status = _reuse_native(reuse_from, sample_out, native, sample, {
                    "database_sha256": database_sha, "orthology_sha256": orthology_sha,
                    "method": "analysis", "method_version": method_version, "database_version": DATABASE_VERSION,
                    "normalization": NORMALIZATION, "expression_threshold": EXPRESSION_THRESHOLD,
                    "counts_data": "ensembl", "result_precision": 6, "score_interactions": False,
                    "permutations_performed": False}, prepared_sha)
            else:
                native.write_h5ad(counts_path, compression="gzip", compression_opts=1)
                native_obs[["cell_type"]].reset_index().to_csv(metadata_path, sep="\t", index=False)
                native_obs.reset_index().to_csv(sample_out / "input_cell_identity_map.tsv.gz", sep="\t", index=False)
                native_result = _native_cpdb(counts_path, metadata_path, database, sample_out / "raw")
                wide = native_result.get("means_result", native_result.get("means"))
                if wide is None:
                    native_status = "completed_no_interactions"
                    wide = pd.DataFrame(columns=_META + [f"{a}|{b}" for a in eligible_states for b in eligible_states])
                else:
                    native_status = "completed"
                wide.to_csv(sample_out / "native_means.tsv", sep="\t", index=False)
            imported = sg.get.cellphonedb_results(
                wide[wide.id_cp_interaction.isin(model["universe"].id_cp_interaction)],
                interaction_catalog=model["universe"],
                source_id=sample.source_id, sample_id=sample.sample_id, condition=sample.condition,
                donor_id=getattr(sample, "donor_id", sample.sample_id),
                method="analysis", method_version=method_version, database_version=DATABASE_VERSION,
                normalization=NORMALIZATION, expression_threshold=EXPRESSION_THRESHOLD,
                population_coverage=cov.reset_index().rename(columns={"state": "cell_type"})[
                    ["source_id", "sample_id", "condition", "cell_type", "n_cells", "measurement_status"]],
                provenance={"database_sha256": database_sha, "database_release_url": DATABASE_RELEASE_URL,
                            "orthology_sha256": orthology_sha,
                            "native_input_sha256": _sha256(counts_path), "counts_data": "ensembl",
                            "species_translation": "strict_bijective_mouse_to_human_orthology",
                            "input_feature_policy": "participating unique database proteins with unambiguous genes and strict orthology",
                            "result_precision": 6, "score_interactions": False,
                            "permutations_performed": False, "native_run_status": native_status})
            raw = imported["interactions"].copy(deep=True)
            raw.attrs = {}
            raw.to_csv(sample_out / "imported_interactions.csv.gz", index=False)
            _write_json(sample_out / "import_provenance.json", imported["provenance"])
            del native
        elif not len(input_map):
            native_status = "not_run_no_unambiguous_mapped_features"
        expression = _population_expression(adata, sample_mask, input_map, cov)
        expression_records = [{"source_id": sample.source_id, "sample_id": sample.sample_id,
            "condition": sample.condition, "state": state,
            **model["component_map"][pid], **values} for (state, pid), values in expression.items()]
        pd.DataFrame(expression_records).to_csv(sample_out / "direct_subunit_RNA.csv.gz", index=False)
        candidate, audit = _sample_candidates(model, raw, sample, cov, expression, method_version, native_status)
        audit.update(native_run_status=native_status, eligible_states=eligible_states,
                     native_input_cells=int(chosen.sum()), native_input_genes=len(input_map),
                     runtime_seconds=time.perf_counter() - sample_start)
        _write_json(sample_out / "mean_comparability_audit.json", audit)
        summaries.append(candidate)
        run_audits.append(audit)
        print(json.dumps({"stage": "cellphonedb", **audit}), flush=True)
    candidates = pd.concat(summaries, ignore_index=True)
    expected_rows = len(roster) * len(SENDERS) * len(model["universe"])
    if len(candidates) != expected_rows:
        raise ValueError("A planned sample/population/interaction row was lost")
    _unique(candidates, _SAMPLE_KEY + _PAIR_KEY, "complete candidate sample universe")
    contrasts = _condition_contrasts(candidates, roster)
    candidates.to_csv(output / "communication_candidate_samples.csv.gz", index=False)
    contrasts.to_csv(output / "communication_condition_contrasts.csv", index=False)
    mapping_counts = {str(key): int(value) for key, value in model["feature_map"]["mapping_status"].value_counts().items()}
    provenance = {"stage": "per_mouse_cellphonedb", "status": "completed", "source_id": SOURCE,
        "created_at_utc": datetime.now(timezone.utc).isoformat(), "method": "analysis", "method_version": method_version,
        "native_execution": "hash_and_matrix_verified_reuse" if reuse_from is not None else "new_native_runs",
        "database_version": DATABASE_VERSION, "database_sha256": database_sha,
        "database_release_url": DATABASE_RELEASE_URL, "orthology_sha256": orthology_sha,
        "normalization": NORMALIZATION, "normalization_verified_before_feature_restriction": normalization_audit,
        "minimum_population_cells": MIN_CELLS, "expression_fraction_threshold": EXPRESSION_THRESHOLD,
        "expression_fraction_operator": ">", "candidate_sender_states": list(SENDERS), "receiver_state": RECEIVER,
        "expression_threshold_comparison": "integer detected counts / population denominator; exact decimal threshold cross-products",
        "candidate_universe_definition": "every database directionality Ligand-Receptor and is_ppi=True interaction",
        "candidate_interactions": len(model["universe"]), "candidate_sample_rows": len(candidates),
        "all_planned_sample_rows_retained": True, "mapping_status_counts": mapping_counts,
        "n_native_input_genes": len(input_map), "condition_summary_unit": "independent_mouse_equal_weight",
        "n_bootstrap_draws": BOOTSTRAP_DRAWS, "bootstrap_seed": BOOTSTRAP_SEED,
        "minimum_supported_mice_per_condition": 3, "condition_pvalues_computed": False,
        "permutation_specificity_pvalues_computed": False, "interaction_scores_computed": False,
        "receiver_tf_priors": "CellPhoneDB database relationships only; TF activity not measured by this stage",
        "missingness_policy": "missing orthology/components/populations/native results remain NA; raw means retained separately",
        "subunit_evidence_source": "measured mouse RNA with strict orthology and complete database components; no deconvoluted estimates",
        "mean_comparability_audit": run_audits,
        "limitations": ["observational candidate associations, not measured signaling or causal effects",
            "human interaction and receptor-to-TF priors translated with strict mouse orthology",
            "summary estimates condition on population and required-subunit coverage; sample sets can differ between candidates",
            "late condition pools months 4 and 5; controls lack individually matched age/time metadata",
            "marker-inferred compartment labels and shared RNA-derived programs are not independent validation"],
        "runtime_seconds": time.perf_counter() - started}
    _write_json(run_root / "run_provenance.json", provenance)
    return candidates, contrasts
