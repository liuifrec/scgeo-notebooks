"""Bounded public RNA application; see the pre-analysis SPECIFICATION.md.

No private data discovery, downloads on import, or server-environment changes.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import runpy
import shutil
import subprocess
import urllib.request
import zipfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "notebooks/applications/regulatory_communication/gse96583"
DATASET = "GSE96583"
RECEIVERS = ["CD14+ Monocytes", "CD4 T cells"]
SEED, N_BOOT, MIN_CELLS, MIN_PAIRS = 37, 2000, 20, 6
RNA_SHA = "e6a5adac64dcdeb36eaba27db49b63e0c64bb0ed4a64c6705971506b41c39830"
REGULATORY_SOURCE = "DoRothEA human signed regulons; confidence A/B; frozen RDA SHA256 in inputs.json"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def json_write(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False, default=str) + "\n")


def save_table(out, name, frame):
    frame = frame.copy()
    if "dataset_id" in frame:
        frame["source_id"] = frame.dataset_id
    if "contrast" in frame:
        frame["contrast_id"] = frame.contrast
    path = out / "tables" / (name + ".csv.gz")
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, compression={"method": "gzip", "mtime": 0})
    return path


def download_inputs(data):
    """Explicit public downloads only; verify frozen hashes before extraction."""
    manifest = json.loads((SOURCE / "inputs/inputs.json").read_text())
    data.mkdir(parents=True, exist_ok=True)
    for key, filename in (("rna", "kang_2018.h5ad"), ("cellphonedb_database", "cellphonedb-data-v5.0.0.zip")):
        target = data / filename
        if not target.exists():
            temporary = target.with_suffix(target.suffix + ".part")
            urllib.request.urlretrieve(manifest[key]["url"], temporary)
            if digest(temporary) != manifest[key]["sha256"]:
                raise ValueError(f"Checksum mismatch for downloaded {key}")
            temporary.replace(target)
        if digest(target) != manifest[key]["sha256"]:
            raise ValueError(f"Existing {key} differs from frozen checksum; not overwritten")
    with zipfile.ZipFile(data / "cellphonedb-data-v5.0.0.zip") as z:
        for relative in ("cellphonedb-data-5.0.0/cellphonedb.zip",
                         "cellphonedb-data-5.0.0/data/transcription_factor_input.csv"):
            target = data / "cpdb_v5" / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            content = z.read(relative)
            if target.exists() and target.read_bytes() != content:
                raise ValueError(f"Database extraction differs: {target}")
            if not target.exists():
                target.write_bytes(content)


def verify_environment(out, source_root, expected_commit):
    verifier = runpy.run_path(str(source_root / "scripts/deployment_preflight.py"))["environment_report"]
    report = verifier(expected_commit=expected_commit, source_root=source_root)
    report["application"] = {"source_commit": subprocess.check_output(
        ["git", "-C", str(ROOT), "rev-parse", "HEAD"], text=True).strip(),
        "script_sha256": digest(Path(__file__)), "cellphonedb_version": importlib.metadata.version("cellphonedb")}
    json_write(out / "environment.json", report)
    if not report["ok"] or report["application"]["cellphonedb_version"] != "5.0.1":
        raise RuntimeError("Environment verification failed; inspect environment.json")
    return {"ok": report["ok"], "scgeo": report["scgeo"], "application": report["application"]}


def finalize(out):
    """Verify numerical and export invariants and write a portable run manifest."""
    manifests = sorted((out / "figures").glob("*.json"))
    checked = 0
    for path in manifests:
        manifest = json.loads(path.read_text())
        for kind in ("figures", "tables"):
            for entry in manifest[kind].values():
                if digest(path.parent / entry["file"]) != entry["sha256"]:
                    raise ValueError(f"PlotResult hash mismatch: {entry['file']}")
                checked += 1
    geometry = pd.read_csv(out / "tables/geometry.csv.gz")
    programs = pd.read_csv(out / "tables/program_summary.csv.gz")
    explanation = pd.read_csv(out / "tables/explanation_summary.csv.gz")
    if len(geometry) != 2 or not geometry.n_pairs.eq(8).all():
        raise ValueError("Incomplete selected receiver geometry")
    if len(programs) != 4 or not programs.n_pairs.eq(8).all():
        raise ValueError("Incomplete selected regulatory evidence")
    np.testing.assert_allclose(explanation.contribution_sum, explanation.delta_norm, rtol=1e-6)
    integration = json.loads((out / "integration_validation.json").read_text())
    if integration["sample_strata"] != 16 or len(manifests) != 5:
        raise ValueError("Incomplete application output")
    files = {str(p.relative_to(out)): {"sha256": digest(p), "bytes": p.stat().st_size}
             for p in sorted(out.rglob("*")) if p.is_file() and p.name not in {
                 "validation_report.json", "application.executed.ipynb"}}
    report = {"schema_version": 1, "ok": True, "dataset": DATASET,
        "input_audit": json.loads((out / "input_audit.json").read_text()),
        "analysis": json.loads((out / "analysis_validation.json").read_text()),
        "integration": integration, "figure_panels": len(manifests),
        "figure_files": sum(len(json.loads(p.read_text())["figures"]) for p in manifests),
        "verified_plotresult_files": checked,
        "environment": json.loads((out / "environment.json").read_text()),
        "files": files,
        "limits": ["Sequencing pool is confounded with condition.",
                   "RNA-derived geometry and prior interpretation are dependent evidence.",
                   "CellPhoneDB compatibility and CellSign priors do not establish signaling.",
                   "No private data or frozen manuscript outputs were read or modified."],
    }
    json_write(out / "validation_report.json", report)
    return {k: report[k] for k in ("ok", "figure_panels", "figure_files", "verified_plotresult_files")}


def database_tables(data):
    db = data / "cpdb_v5/cellphonedb-data-5.0.0/cellphonedb.zip"
    with zipfile.ZipFile(db) as z:
        tables = {name: pd.read_csv(z.open(name + ".csv")) for name in (
            "gene_table", "protein_table", "multidata_table", "interaction_table",
            "complex_composition_table")}
    m = tables["multidata_table"].set_index("id_multidata")
    genes = tables["gene_table"].merge(tables["protein_table"], left_on="protein_id",
                                       right_on="id_protein", validate="many_to_one")
    genes = genes[["protein_multidata_id", "hgnc_symbol"]].drop_duplicates()
    if genes.protein_multidata_id.duplicated().any():
        raise ValueError("Ambiguous database protein-to-gene mapping")
    lookup = genes.set_index("protein_multidata_id").hgnc_symbol.to_dict()
    comp = tables["complex_composition_table"]
    def partner(mid):
        return ("complex:" if m.loc[mid, "is_complex"] else "simple:") + m.loc[mid, "name"]
    catalog = tables["interaction_table"].copy()
    # Freeze a documented subset: measured protein ligand/receptor evidence.
    catalog = catalog[catalog.is_ppi & catalog.directionality.eq("Ligand-Receptor")].copy()
    for side, number in (("a", 1), ("b", 2)):
        ids = catalog[f"multidata_{number}_id"]
        catalog[f"partner_{side}"] = ids.map(partner)
        catalog[f"receptor_{side}"] = ids.map(m.receptor)
        catalog[f"secreted_{side}"] = ids.map(m.secreted)
        catalog[f"transmembrane_{side}"] = ids.map(m.transmembrane)
    # Explicit interaction-level direction overrides general receptor flags.
    # These are database-directed candidates, not measured signaling.
    members = []
    for mid in sorted(set(catalog.multidata_1_id) | set(catalog.multidata_2_id)):
        if m.loc[mid, "is_complex"]:
            sub = comp[comp.complex_multidata_id.eq(mid)]
            if len(sub) == 0 or not sub.total_protein.eq(len(sub)).all():
                raise ValueError("Incomplete complex membership in database")
            ids = sub.protein_multidata_id
        else:
            ids = [mid]
        for pid in ids:
            members.append({"partner": partner(mid), "gene": lookup[pid], "protein_id": int(pid)})
    members = pd.DataFrame(members)
    return db, catalog, members


def prepare(data, out):
    raw = data / "kang_2018.h5ad"
    if digest(raw) != RNA_SHA:
        raise ValueError("RNA checksum differs from the frozen input")
    a = ad.read_h5ad(raw)
    if not a.obs_names.is_unique or not a.var_names.is_unique:
        raise ValueError("Nonunique public input identities")
    counts = a.X.tocsr().astype(np.float64)
    if (counts.data < 0).any() or not np.equal(counts.data, np.floor(counts.data)).all():
        raise ValueError("Expected measured nonnegative integer RNA counts")
    totals = np.asarray(counts.sum(axis=1)).ravel()
    np.testing.assert_array_equal(totals, a.obs.nCount_RNA.to_numpy())
    if (totals <= 0).any() or a.obs[["replicate", "label", "cell_type"]].isna().any().any():
        raise ValueError("Missing metadata or empty cells")
    a.obs["original_barcode"] = a.obs_names
    a.obs["donor_id"] = DATASET + "::" + a.obs.replicate.astype(str)
    a.obs["sample_id"] = a.obs.donor_id + "::" + a.obs.label.astype(str)
    a.obs["state_id"] = DATASET + "::" + a.obs.cell_type.astype(str)
    a.obs["pool_id"] = DATASET + "::condition_pool::" + a.obs.label.astype(str)
    a.obs_names = a.obs.sample_id + "::" + a.obs.original_barcode
    if not a.obs_names.is_unique:
        raise ValueError("Qualified cell keys collide")
    a.X = sparse.diags(1e4 / totals).dot(counts).tocsr()
    a.X.data = np.log1p(a.X.data)
    # Discard untraceable supplied display coordinates from the analysis copy.
    a.obsm.clear()
    states = sorted(a.obs.cell_type.unique())
    donors = sorted(a.obs.donor_id.unique())
    if len(donors) != 8 or set(a.obs.label) != {"ctrl", "stim"}:
        raise ValueError("Public sample roster differs from frozen specification")
    db, catalog, members = database_tables(data)
    save_table(out, "interaction_catalog", catalog)
    save_table(out, "required_components", members)
    prior = pd.read_csv(SOURCE / "inputs/dorothea_stat1_nfkb1.tsv", sep="\t")
    prior["measured"] = prior.target.isin(a.var_names)
    prior["representation_input"] = "log1p(CP10k); selection membership recorded after PCA"
    save_table(out, "regulatory_prior", prior)
    genes = sorted(members.gene.unique())
    measured_genes = [g for g in genes if g in a.var_names]
    rows, expr = [], []
    for donor in donors:
        for condition in ("ctrl", "stim"):
            sample = donor + "::" + condition
            mask = a.obs.sample_id.eq(sample).to_numpy()
            if mask.sum() == 0:
                raise ValueError("Incomplete paired donor design")
            for state in states:
                selected = mask & a.obs.cell_type.eq(state).to_numpy()
                n = int(selected.sum())
                rows.append({"sample_id": sample, "donor_id": donor, "condition": condition,
                                 "dataset_id": DATASET, "pool_id": DATASET+"::condition_pool::"+condition,
                                 "cell_type": state, "state_id": DATASET+"::"+state, "n_cells": n,
                                 "fraction": n / int(mask.sum())})
                if n:
                    x = a[selected, measured_genes].X
                    means = np.asarray(x.mean(axis=0)).ravel()
                    fractions = np.asarray((x > 0).sum(axis=0)).ravel() / n
                    expr.append(pd.DataFrame({"sample_id": sample, "cell_type": state,
                                "gene": measured_genes, "mean_expression": means,
                                "fraction_expressing": fractions}))
    populations = pd.DataFrame(rows)
    if populations[populations.cell_type.isin(RECEIVERS)].n_cells.min() < MIN_CELLS:
        raise ValueError("Frozen receiver coverage no longer satisfied")
    save_table(out, "populations", populations)
    save_table(out, "component_expression", pd.concat(expr, ignore_index=True))
    tf_path = data / "cpdb_v5/cellphonedb-data-5.0.0/data/transcription_factor_input.csv"
    bridges = pd.read_csv(tf_path)
    save_table(out, "cellsign_all_priors", bridges)
    save_table(out, "cellsign_prior", bridges[bridges.TF_symbol.isin(["STAT1", "NFKB1"])])
    a.write_h5ad(out / "normalized.h5ad", compression="gzip")
    json_write(out / "input_audit.json", {
        "dataset": DATASET, "cells": a.n_obs, "genes": a.n_vars,
        "donors": donors, "receivers": RECEIVERS, "states": states,
        "rna_sha256": digest(raw), "database_sha256": digest(db),
        "prior_sha256": digest(SOURCE / "inputs/dorothea_stat1_nfkb1.tsv"),
        "raw_counts_verified": True, "normalization": "log1p(CP10k)",
        "sample_design": "eight donor-paired aliquots treated separately before condition-wise sequencing pools",
        "independent_biological_donors": 8,
        "sequencing_pool_confounded_with_condition": True,
        "source": json.loads((SOURCE / "inputs/inputs.json").read_text()),
    })
    print("Prepared", a.shape, "RNA; 16 donor-condition strata; 128 population slots", flush=True)


def run_cpdb(data, out, limit=None, reuse_from=None):
    from cellphonedb.src.core.methods import cpdb_analysis_method
    if importlib.metadata.version("cellphonedb") != "5.0.1":
        raise ValueError("Frozen application requires CellPhoneDB 5.0.1")
    a = ad.read_h5ad(out / "normalized.h5ad")
    db, _, _ = database_tables(data)
    samples = sorted(a.obs.sample_id.unique())
    if reuse_from is not None:
        return reuse_native_runs(a, db, Path(reuse_from), out, samples[:limit])
    for sample in samples[:limit]:
        folder = out / "cellphonedb" / sample.replace("::", "_")
        folder.mkdir(parents=True, exist_ok=True)
        subset = a[a.obs.sample_id.eq(sample)].copy()
        subset.write_h5ad(folder / "counts.h5ad", compression="gzip")
        pd.DataFrame({"Cell": subset.obs_names, "cell_type": subset.obs.cell_type.to_numpy()}).to_csv(
            folder / "metadata.tsv", sep="\t", index=False)
        result = cpdb_analysis_method.call(
            cpdb_file_path=str(db), meta_file_path=str(folder / "metadata.tsv"),
            counts_file_path=str(folder / "counts.h5ad"), counts_data="hgnc_symbol",
            output_path=str(folder), threshold=0.1, result_precision=6,
            output_suffix="frozen", score_interactions=False, threads=1)
        for key, value in result.items():
            if isinstance(value, pd.DataFrame):
                value.to_csv(folder / (key + ".tsv"), sep="\t", index=False)
        json_write(folder / "run.json", {"sample_id": sample, "method": "method1",
            "cellphonedb_version": "5.0.1", "database_version": "5.0.0",
            "database_sha256": digest(db), "counts_sha256": digest(folder / "counts.h5ad"),
            "means_sha256": digest(folder / "means_result.tsv"), "threshold": 0.1,
            "result_precision": 6, "score_interactions": False,
            "normalization": "log1p(CP10k)", "pvalues": "not computed"})
        print("CellPhoneDB completed", sample, flush=True)


def reuse_native_runs(a, db, previous, out, samples):
    """Reuse only hash-bound upstream runs with identical inputs and parameters."""
    old = json.loads((previous / "validation_report.json").read_text())
    receipts = []
    for sample in samples:
        relative = Path("cellphonedb") / sample.replace("::", "_")
        folder = previous / relative
        run = json.loads((folder / "run.json").read_text())
        required = {"sample_id": sample, "method": "method1", "cellphonedb_version": "5.0.1",
            "database_version": "5.0.0", "database_sha256": digest(db), "threshold": .1,
            "result_precision": 6, "score_interactions": False, "normalization": "log1p(CP10k)"}
        if any(run.get(k) != v for k, v in required.items()):
            raise ValueError("Native run parameters differ: " + sample)
        subset = a[a.obs.sample_id.eq(sample)]
        previous_input = ad.read_h5ad(folder / "counts.h5ad")
        if not subset.obs_names.equals(previous_input.obs_names) or not subset.var_names.equals(previous_input.var_names):
            raise ValueError("Native input identity/order changed")
        difference = subset.X - previous_input.X
        if difference.nnz and np.max(np.abs(difference.data)) != 0:
            raise ValueError("Native expression input changed")
        for name in ("sample_id", "donor_id", "label", "cell_type", "pool_id"):
            if not subset.obs[name].astype(str).equals(previous_input.obs[name].astype(str)):
                raise ValueError("Native input context changed: " + name)
        verified = {}
        for filename, receipt in old["files"].items():
            path = Path(filename)
            if path.parent != relative:
                continue
            if digest(previous / path) != receipt["sha256"]:
                raise ValueError("Historical native artifact hash changed: " + filename)
            target = out / path
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(previous / path, target)
            verified[filename] = receipt["sha256"]
        if not all(str(relative / f) in verified for f in ("counts.h5ad", "metadata.tsv", "means_result.tsv", "run.json")):
            raise ValueError("Incomplete upstream hash receipt")
        receipts.append({"sample_id": sample, "parameters": required, "files": verified,
                         "input_values_and_identity_exact": True})
    json_write(out / "native_reuse_receipt.json", {"historical_run": str(previous),
        "historical_manifest_sha256": digest(previous / "validation_report.json"), "runs": receipts})
    return receipts


def paired_summary(frame, value, *, min_pairs=MIN_PAIRS):
    """Conditional paired donor summary; missing measurements never become zero."""
    if not frame.condition.isin(["ctrl", "stim"]).all() or frame.donor_id.isna().any():
        raise ValueError("Invalid paired biological donor/condition identity")
    for key in ("source_id", "id_cp_interaction", "sender", "receiver", "state_id", "program"):
        if key in frame and frame[key].nunique(dropna=False) != 1:
            raise ValueError("Mixed paired summary identity: " + key)
    if "sample_id" in frame:
        identities = frame[["sample_id", "donor_id", "condition"]].drop_duplicates()
        if identities.sample_id.duplicated().any():
            raise ValueError("A sample_id cannot mix donors or conditions")
    if np.isinf(pd.to_numeric(frame[value], errors="raise")).any():
        raise ValueError("Nonfinite paired measurement")
    if frame.duplicated(["donor_id", "condition"]).any():
        raise ValueError("Nonunique donor-condition summary")
    wide = frame.pivot(index="donor_id", columns="condition", values=value).reindex(columns=["ctrl", "stim"])
    valid = wide.dropna()
    delta = valid.stim.to_numpy() - valid.ctrl.to_numpy()
    reasons = {donor: [condition + ":" + (
        str(frame.loc[frame.donor_id.eq(donor) & frame.condition.eq(condition), "status"].iloc[0])
        if "status" in frame and (frame.donor_id.eq(donor) & frame.condition.eq(condition)).any()
        else "measurement_unavailable") for condition in ("ctrl", "stim") if pd.isna(wide.loc[donor, condition])]
        for donor in wide.index if wide.loc[donor].isna().any()}
    result = {"eligible_donor_ids": ";".join(valid.index), "excluded_donor_reasons": json.dumps(reasons, sort_keys=True),
              "interval_estimator": "application.paired_summary; equal biological donor weights; joint resampling of paired differences",
              "bootstrap_draws": N_BOOT, "bootstrap_seed": SEED, "n_pairs": len(valid), "n_roster_donors": len(wide),
              "excluded_donors": ";".join(wide.index[wide.isna().any(axis=1)]),
              "status": "available" if len(valid) >= min_pairs else "insufficient_pairs",
              "mean_ctrl": np.nan, "mean_stim": np.nan, "paired_delta": np.nan,
              "ci_low": np.nan, "ci_high": np.nan, "positive_pairs": int((delta > 0).sum()),
              "negative_pairs": int((delta < 0).sum()), "zero_pairs": int((delta == 0).sum())}
    if len(valid) >= min_pairs:
        draws = np.random.default_rng(SEED).integers(0, len(valid), (N_BOOT, len(valid)))
        low, high = np.quantile(delta[draws].mean(axis=1), [.025, .975])
        result.update(mean_ctrl=valid.ctrl.mean(), mean_stim=valid.stim.mean(),
                      paired_delta=delta.mean(), ci_low=low, ci_high=high)
    return result


def paired_geometry_summary(centers, *, min_pairs=MIN_PAIRS):
    """Norm of mean paired vectors; jointly resample eligible donor IDs."""
    if centers.duplicated(["sample", "condition", "coordinate"]).any():
        raise ValueError("Nonunique donor-condition-coordinate")
    if not centers.condition.isin(["ctrl", "stim"]).all():
        raise ValueError("Unexpected paired condition")
    wide = centers.pivot(index=["sample", "condition"], columns="coordinate", values="value")
    donors = sorted(centers['sample'].unique())
    ctrl = wide.reindex(pd.MultiIndex.from_product([donors, ["ctrl"]], names=wide.index.names)).to_numpy(float)
    stim = wide.reindex(pd.MultiIndex.from_product([donors, ["stim"]], names=wide.index.names)).to_numpy(float)
    valid = np.isfinite(ctrl).all(axis=1) & np.isfinite(stim).all(axis=1)
    ids = np.asarray(donors)[valid]
    result = {"n_pairs": int(valid.sum()), "eligible_donor_ids": ";".join(ids),
        "excluded_donors": ";".join(np.asarray(donors)[~valid]),
        "excluded_donor_reason": "missing or nonfinite coordinate in at least one paired condition",
        "status": "available" if valid.sum() >= min_pairs else "insufficient_pairs",
        "geometric_effect": np.nan, "geometry_ci_low": np.nan, "geometry_ci_high": np.nan,
        "interval_estimator": "application.paired_geometry_summary; norm of mean paired vectors; equal donor weights",
        "bootstrap_draws": N_BOOT, "bootstrap_seed": SEED}
    if valid.sum() >= min_pairs:
        difference = stim[valid] - ctrl[valid]
        draws = np.random.default_rng(SEED).integers(0, len(ids), (N_BOOT, len(ids)))
        low, high = np.quantile(np.linalg.norm(difference[draws].mean(axis=1), axis=1), [.025, .975])
        result.update(geometric_effect=float(np.linalg.norm(difference.mean(axis=0))),
                      geometry_ci_low=float(low), geometry_ci_high=float(high))
    return result


def analyze(data, out):
    from sklearn.decomposition import PCA

    import scgeo as sg
    a = ad.read_h5ad(out / "normalized.h5ad")
    prior = pd.read_csv(out / "tables/regulatory_prior.csv.gz")
    mean = np.asarray(a.X.mean(axis=0)).ravel()
    variance = np.asarray(a.X.power(2).mean(axis=0)).ravel() - mean**2
    order = np.argsort(-variance, kind="stable")
    selected = order[:2000]
    models = {}
    targets = set(prior.target)
    for name, indices, dims in (
        ("X_pca50", selected, 50),
        ("X_pca_no_prior", np.array([i for i in order if a.var_names[i] not in targets])[:2000], 30),
    ):
        x = a.X[:, indices].toarray()
        pca = PCA(n_components=dims, svd_solver="randomized", random_state=SEED)
        pca.fit(x)
        # transform, not randomized fit_transform: exact affine accounting.
        a.obsm[name] = pca.transform(x)
        models[name] = {"indices": indices, "loadings": pca.components_.T,
                        "mean": pca.mean_, "variance_ratio": pca.explained_variance_ratio_}
        print("Fitted", name, flush=True)
    a.obsm["X_pca30"] = a.obsm["X_pca50"][:, :30].copy()
    loadings = np.zeros((a.n_vars, 30))
    loadings[selected] = models["X_pca50"]["loadings"][:, :30]
    a.varm["PCs"] = loadings
    a.var["selected_primary"] = np.isin(np.arange(a.n_vars), selected)
    prior["in_primary_representation"] = prior.target.isin(a.var_names[selected])
    save_table(out, "regulatory_prior", prior)
    save_table(out, "feature_order", pd.DataFrame({"gene": a.var_names,
        "variance_log1p_cp10k": variance, "selected_primary": a.var.selected_primary.to_numpy()}))
    np.savez_compressed(out / "representation_mapping.npz", feature_names=a.var_names.to_numpy(dtype=str),
        primary_loadings=loadings, primary_mean=models["X_pca50"]["mean"],
        primary_indices=selected, sensitivity_indices=models["X_pca_no_prior"]["indices"],
        sensitivity_loadings=models["X_pca_no_prior"]["loadings"],
        sensitivity_mean=models["X_pca_no_prior"]["mean"])
    b = a[a.obs.cell_type.isin(RECEIVERS)].copy()
    sg.tl.robust_shift(b, rep="X_pca30", condition_key="label", group0="ctrl", group1="stim",
                      by="state_id", sample_key="donor_id", center="mean", n_boot=0, seed=SEED)
    centers = sg.get.sample_centers(b)
    save_table(out, "sample_centers", centers)
    geometry = []
    for state, frame in centers.groupby("state"):
        estimate = paired_geometry_summary(frame)
        raw = b.uns["scgeo"]["robust_shift"]["by"][state]
        if estimate["status"] == "available" and not estimate["excluded_donors"]:
            np.testing.assert_allclose(estimate["geometric_effect"], raw["delta_norm"], rtol=1e-5, atol=1e-6)
        geometry.append({"dataset_id": DATASET, "state_id": state, "contrast": "stim-ctrl", **estimate,
            "normalized_effect": raw["normalized_delta_norm"],
            "n_cells_ctrl": raw["n_cells0"], "n_cells_stim": raw["n_cells1"],
            "minimum_sample_cells": int(frame.cell_count.min()), "representation": "X_pca30",
            "interval_scope": "paired biological donor bootstrap; fixed representation; shared condition pools"})
    geometry = pd.DataFrame(geometry)
    save_table(out, "geometry", geometry)
    reps = ["X_pca30", "X_pca50", "X_pca_no_prior"]
    stable = sg.tl.representation_stability(b, reps=reps, node_key="state_id", condition_key="label",
        group0="ctrl", group1="stim", sample_key="donor_id", center="mean", n_boot=0, seed=SEED)
    local = sg.tl.local_geometry_stability(b, reps=reps, node_key="state_id", sample_key="donor_id",
        k_values=(15,), n_boot=0, max_exact_cells=500, seed=SEED)
    for prefix, bundle in (("representation", stable), ("local_geometry", local)):
        for key, value in bundle.items():
            if isinstance(value, pd.DataFrame):
                save_table(out, prefix + "_" + key, value)
    report = sg.get.state_report(b, node_key="state_id", local_k=15, strict=True,
                                comparison_label="IFN-beta vs control; paired donor descriptive response")
    save_table(out, "state_report", report)
    regulons = {tf: dict(zip(g.target, g.mor)) for tf, g in prior[prior.measured].groupby("tf")}
    explanation = sg.tl.explain_shift(b, states=[DATASET+"::"+s for s in RECEIVERS],
        regulons=regulons, regulator_source=REGULATORY_SOURCE, representation_key="representation_stability",
        min_cells=MIN_CELLS, min_samples=MIN_PAIRS, n_boot=N_BOOT, paired=True, seed=SEED)
    for key, value in explanation.items():
        if isinstance(value, pd.DataFrame):
            save_table(out, "explanation_" + key, value)
    scores = []
    for state in RECEIVERS:
        for sample in sorted(a.obs.sample_id.unique()):
            mask = a.obs.sample_id.eq(sample) & a.obs.cell_type.eq(state)
            xmean = np.asarray(a[mask].X.mean(axis=0)).ravel()
            obs = a.obs.loc[mask].iloc[0]
            for tf, mapping in regulons.items():
                indices = a.var_names.get_indexer(list(mapping))
                weights = np.array(list(mapping.values()), dtype=float)
                weights /= np.abs(weights).sum()
                scores.append({"dataset_id": DATASET, "state_id": DATASET+"::"+state,
                    "sample_id": sample, "donor_id": obs.donor_id, "condition": obs.label, "pool_id": obs.pool_id,
                    "program": tf, "signed_target_expression": float(xmean[indices] @ weights),
                    "n_cells": int(mask.sum()), "measured_targets": len(mapping)})
    scores = pd.DataFrame(scores)
    summaries = []
    for (state, tf), frame in scores.groupby(["state_id", "program"]):
        summary = paired_summary(frame, "signed_target_expression")
        stored = explanation["regulators"].query("state == @state and regulator == @tf").iloc[0]
        np.testing.assert_allclose(summary["paired_delta"], stored.signed_target_delta, atol=1e-9)
        summaries.append(dict(dataset_id=DATASET, state_id=state, program=tf, contrast="stim-ctrl",
            **summary, total_prior_targets=int(prior.tf.eq(tf).sum()),
            measured_targets=int((prior.tf.eq(tf) & prior.measured).sum()),
            geometric_contribution=stored.target_contribution_sum,
            regulatory_source=REGULATORY_SOURCE, evidence_status="measured_RNA_with_supplied_signed_prior"))
    programs = pd.DataFrame(summaries)
    save_table(out, "program_samples", scores)
    save_table(out, "program_summary", programs)
    populations = pd.read_csv(out / "tables/populations.csv.gz")
    composition = pd.DataFrame([dict(state_id=state, **paired_summary(f, "fraction", min_pairs=8))
                               for state, f in populations.groupby("state_id")])
    save_table(out, "composition", composition)
    # Keep only traceable fitted coordinates, not the unverified original UMAP.
    a.write_h5ad(out / "representations.h5ad", compression="gzip")
    make_analysis_figures(b, out, geometry, centers, scores, programs, populations)
    json_write(out / "analysis_validation.json", {
        "mapping": explanation.get("mapping", explanation.get("params", {})),
        "max_reconstruction_error": float(explanation["summary"].reconstruction_error.max()),
        "n_boot": N_BOOT, "seed": SEED, "paired": True,
        "representation_comparison": "scalar sensitivity only; no cross-coordinate vector comparisons",
        "geometry_scope": RECEIVERS, "core_statistical_methods_modified": False,
        "biological_claim_scope": "paired donor response; shared condition sequencing pools; exploratory",
    })
    print(geometry.to_string(index=False), flush=True)
    print(programs[["state_id", "program", "paired_delta", "ci_low", "ci_high", "n_pairs"]].to_string(index=False), flush=True)


def make_analysis_figures(b, out, geometry, centers, scores, programs, populations):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    import scgeo as sg
    figdir = out / "figures"
    figdir.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "svg.fonttype": "none", "pdf.fonttype": 42})
    metadata = {"dataset": DATASET, "contrast": "IFN-beta minus control",
                "sample_design": "eight paired donor strata; shared condition pools",
                "inference": "descriptive conditional donor bootstrap; no treatment significance claim"}
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    plotted = centers[centers.coordinate.isin([0, 1])].pivot(index=["state", "sample", "condition"],
                columns="coordinate", values="value").reset_index().rename(columns={0: "PC1", 1: "PC2"})
    for ax, state in zip(axes, RECEIVERS):
        sub = plotted[plotted.state.eq(DATASET+"::"+state)]
        for donor, frame in sub.groupby("sample"):
            frame = frame.set_index("condition").loc[["ctrl", "stim"]]
            ax.plot(frame.PC1, frame.PC2, color=".65", lw=.8)
        for condition, color in (("ctrl", "#4477aa"), ("stim", "#cc6677")):
            v = sub[sub.condition.eq(condition)]
            ax.scatter(v.PC1, v.PC2, color=color, label=condition, s=35)
        ax.set(title=state, xlabel="PC1 (fixed RNA PCA)", ylabel="PC2 (fixed RNA PCA)")
        ax.legend(frameon=False)
    fig.suptitle("Donor state centers: two-coordinate view of a 30-PC effect")
    sg.pl.PlotResult(fig, dict(zip(RECEIVERS, axes)), {"centers": plotted, "effects_30pc": geometry}, metadata).save(
        figdir / "state_geometry", formats=("png", "svg", "pdf"))
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.5), layout="constrained")
    for i, state in enumerate(RECEIVERS):
        for j, tf in enumerate(["STAT1", "NFKB1"]):
            ax = axes[i, j]
            f = scores[scores.state_id.eq(DATASET+"::"+state) & scores.program.eq(tf)]
            w = f.pivot(index="donor_id", columns="condition", values="signed_target_expression")
            for _, row in w.iterrows():
                ax.plot([0, 1], row[["ctrl", "stim"]], "o-", lw=1, ms=4, alpha=.7)
            ax.set(xticks=[0, 1], xticklabels=["Control", "IFN-beta"], title=state+" / "+tf,
                   ylabel="Signed mean target log1p(CP10k)")
    fig.suptitle("Supplied-prior target expression; not inferred TF activity")
    sg.pl.PlotResult(fig, {str(i): ax for i, ax in enumerate(axes.flat)},
        {"samples": scores, "summaries": programs}, metadata).save(figdir / "regulatory_programs", formats=("png", "svg", "pdf"))
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
    matrix = populations.pivot(index="sample_id", columns="cell_type", values="fraction")
    matrix.plot.bar(stacked=True, ax=ax, width=.85, colormap="tab20")
    ax.set(ylabel="Observed cell fraction", xlabel="Donor / condition", ylim=(0, 1),
           xticklabels=[s.replace(DATASET+"::patient_", "").replace("::", " / ") for s in matrix.index])
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.set_title("Composition is separate from within-population expression")
    sg.pl.PlotResult(fig, {"composition": ax}, populations, metadata).save(figdir / "composition", formats=("png", "svg", "pdf"))
    plt.close(fig)
    # Exercise the established explanatory renderer with its own source export.
    result = sg.pl.shift_curves(b, var_names=["ISG15", "IFIT1"], state=DATASET+"::CD14+ Monocytes",
        panels=("curve",), uncertainty="sample_range", return_result=True, show=False,
        palette={"ctrl": "#4477aa", "stim": "#cc6677"},
        figsize=(8, 7.5),
        title="Monocyte RNA on the fitted response axis\nGeometric coordinate, not time")
    result.save(figdir / "native_shift_curves", formats=("png", "svg", "pdf"), metadata=metadata)
    plt.close(result.fig)


def integrate(data, out):
    import scgeo as sg
    _, catalog, members = database_tables(data)
    populations = pd.read_csv(out / "tables/populations.csv.gz")
    expression = pd.read_csv(out / "tables/component_expression.csv.gz")
    receiver_ids = [DATASET+"::"+s for s in RECEIVERS]
    states = sorted(populations.cell_type.unique())
    pairs = pd.DataFrame([(s, r) for s in states for r in states if s in RECEIVERS or r in RECEIVERS],
                         columns=["cell_type_a", "cell_type_b"])
    summaries, components, metadata = [], [], []
    for sample, pop in populations.groupby("sample_id", sort=True):
        obs = pop.iloc[0]
        folder = out / "cellphonedb" / sample.replace("::", "_")
        raw_means = pd.read_csv(folder / "means_result.tsv", sep="\t")
        means = raw_means[raw_means.id_cp_interaction.isin(catalog.id_cp_interaction)]
        context = {"dataset_id": DATASET, "sample_id": sample, "condition": obs.condition,
                       "biological_unit": obs.donor_id, "donor_id": obs.donor_id, "pool_id": obs.pool_id}
        provenance = {"method": "method1", "method_version": "5.0.1", "database_version": "5.0.0",
            "normalization": "log1p(CP10k)", "measurement_type": "measured_rna",
            "score_definition": "CellPhoneDB mean of partner expression means; complex uses minimum subunit mean; zero when either partner mean is zero",
            "raw_means_sha256": digest(folder / "means_result.tsv"),
            "database_sha256": json.loads((folder / "run.json").read_text())["database_sha256"]}
        result = sg.get.cellphonedb(means, catalog=catalog, components=members,
            populations=pop, expression=expression[expression.sample_id.eq(sample)],
            context=context, provenance=provenance, pairs=pairs, min_cells=MIN_CELLS, expression_threshold=.1)
        frame = result["interactions"]
        save_table(out, "imported_"+sample.replace("::", "_"), frame)
        chosen = frame[frame.receiver_state_id.isin(receiver_ids)].copy()
        chosen["donor_id"] = obs.donor_id
        summaries.append(chosen)
        components.append(result["components"])
        metadata.append(result["metadata"])
        print("Imported", sample, len(chosen), "directed receiver rows", flush=True)
    scores = pd.concat(summaries, ignore_index=True)
    save_table(out, "communication_samples", scores)
    save_table(out, "component_support", pd.concat(components, ignore_index=True))
    json_write(out / "communication_provenance.json", metadata)
    keys = ["id_cp_interaction", "sender_state_id", "receiver_state_id"]
    if scores.duplicated(keys + ["sample_id"]).any():
        raise ValueError("Communication join keys are not unique")
    comp_lookup = members.groupby("partner").gene.apply(lambda g: "+".join(sorted(g))).to_dict()
    rows = []
    for key, frame in scores.groupby(keys, sort=True):
        record = dict(zip(keys, key))
        f = frame.iloc[0]
        sender_side, receiver_side = ("a", "b") if f.direction == "a_to_b" else ("b", "a")
        ligand, receptor = f["partner_"+sender_side], f["partner_"+receiver_side]
        record.update(paired_summary(frame, "estimate"))
        record.update(dataset_id=DATASET, source_id=DATASET, contrast="stim-ctrl", contrast_id="stim-ctrl",
            sender=f.sender, receiver=f.receiver, ligand_partner=ligand, receptor_partner=receptor,
            population_pair_type=f.population_pair_type, direction_status=f.direction_status,
            partner_a=f.partner_a, partner_b=f.partner_b, cell_type_a=f.cell_type_a, cell_type_b=f.cell_type_b,
            ligand=ligand, receptor=receptor,
            ligand_subunits=comp_lookup[ligand], receptor_subunits=comp_lookup[receptor],
            database_source=f.source, database_classification=f.classification,
            sender_partner_secreted=bool(f["secreted_"+sender_side]),
            sender_partner_transmembrane=bool(f["transmembrane_"+sender_side]),
            direction_basis=f.direction_basis,
            interaction_label=comp_lookup[ligand]+" → "+comp_lookup[receptor],
            required_receiver_subunits=int(f["required_subunits_"+receiver_side]),
            minimum_measured_receiver_subunits=int(frame["measured_subunits_"+receiver_side].min()),
            minimum_supported_receiver_subunits=int(frame["supported_subunits_"+receiver_side].min()),
            minimum_sender_cells=int(frame["n_cells_"+sender_side].min()),
            minimum_receiver_cells=int(frame["n_cells_"+receiver_side].min()),
            sample_support_statuses=" | ".join(sorted(frame.status.unique())),
            communication_evidence="measured_RNA_compatibility_with_curated_interaction_prior",
            condition_inference="paired descriptive donor summary; shared condition pools",
            method="CellPhoneDB 5.0.1 method1", database="5.0.0",
            pvalue_meaning="not computed", normalization="log1p(CP10k)")
        rows.append(record)
    communication = pd.DataFrame(rows)
    communication["display_rank"] = np.nan
    for state, frame in communication[communication.status.eq("available")].groupby("receiver_state_id"):
        ordered = frame.sort_values(["n_pairs", "mean_stim", "id_cp_interaction", "sender_state_id"],
                                    ascending=[False, False, True, True])
        communication.loc[ordered.index, "display_rank"] = np.arange(1, len(ordered)+1)
    save_table(out, "communication_summary", communication)
    geometry = pd.read_csv(out / "tables/geometry.csv.gz")
    programs = pd.read_csv(out / "tables/program_summary.csv.gz")
    # Expand only the two explicit programs, then demand one summary per exact key.
    integrated = communication.merge(pd.DataFrame({"program": sorted(programs.program.unique())}), how="cross")
    integrated = integrated.merge(programs.rename(columns={"state_id": "receiver_state_id", "paired_delta": "program_delta",
        "ci_low": "program_ci_low", "ci_high": "program_ci_high", "status": "program_status",
        "n_pairs": "program_n_pairs"}), on=["source_id", "receiver_state_id", "contrast_id", "program"],
        how="left", validate="many_to_one", suffixes=("", "_program"), indicator=True)
    if not integrated._merge.eq("both").all():
        raise ValueError("Unmatched receiver regulatory evidence")
    integrated = integrated.drop(columns="_merge").merge(geometry.rename(columns={"state_id": "receiver_state_id"}),
        on=["source_id", "receiver_state_id", "contrast_id"], how="left", validate="many_to_one",
        suffixes=("", "_geometry"), indicator=True)
    if not integrated._merge.eq("both").all():
        raise ValueError("Unmatched receiver geometry evidence")
    integrated = integrated.drop(columns="_merge")
    bridges = pd.read_csv(out / "tables/cellsign_prior.csv.gz")
    bridges["receptor"] = bridges.partner_receptor.map(lambda s: ("complex:" if "complex:"+s in comp_lookup else "simple:")+s)
    bridges = bridges.rename(columns={"TF_symbol": "program"})
    # CellSign v5 stores receptor-to-TF priors, not ligand-specific links;
    # id_cp_interaction is unfilled in this source. Do not manufacture it.
    bridge_keys = ["receptor", "program"]
    bridge_summary = bridges.groupby(bridge_keys, dropna=False).agg(
        cellsign_source=("Source", lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
        cellsign_xrefs=("Xrefs_or_figures", lambda s: ";".join(sorted(set(s.dropna().astype(str)))))).reset_index()
    integrated = integrated.merge(bridge_summary, on=bridge_keys, how="left", validate="many_to_one", indicator=True)
    integrated["receptor_tf_prior_match"] = integrated._merge.eq("both")
    integrated["integration_status"] = np.where(integrated.receptor_tf_prior_match,
        "CellSign_receptor_TF_prior_plus_receiver_cooccurrence", "receiver_cooccurrence_only")
    integrated["causal_evidence"] = "not established"
    integrated = integrated.drop(columns="_merge")
    all_priors = pd.read_csv(out / "tables/cellsign_all_priors.csv.gz")
    known_receptors = set(all_priors.partner_receptor.dropna())
    has_any_prior = integrated.receptor.str.replace(r"^(simple|complex):", "", regex=True).isin(known_receptors)
    integrated["bridge_eligible"] = integrated.receptor_tf_prior_match & integrated.status.eq("available") & integrated.program_status.eq("available")
    integrated["bridge_status"] = np.select([
        ~has_any_prior, ~integrated.receptor_tf_prior_match, ~integrated.status.eq("available"),
        ~integrated.program_status.eq("available")],
        ["missing_receptor_prior", "no_selected_TF_match", "inadequate_component_or_population_pair_coverage", "receiver_program_unavailable"],
        default="eligible_database_prior_with_receiver_cooccurrence")
    save_table(out, "cellsign_bridge_audit", integrated[["source_id", "contrast_id", "id_cp_interaction", "sender", "receiver",
        "ligand_partner", "receptor_partner", "program", "n_pairs", "eligible_donor_ids", "receptor_tf_prior_match", "bridge_eligible", "bridge_status"]])
    save_table(out, "integrated_evidence", integrated)
    negative = communication[communication.ligand_subunits.str.split("+").apply(lambda v: "IFNB1" in v)]
    save_table(out, "exogenous_ifnb1_check", negative)
    # Explicit molecular check includes IFNB1 even if upstream removed its interaction.
    ifnb = pd.concat(components, ignore_index=True)
    save_table(out, "ifnb1_component_support", ifnb[ifnb.gene.isin(["IFNB1", "IFNAR1", "IFNAR2"])])
    selected = communication[communication.display_rank.le(4)].copy()
    save_table(out, "displayed_communication", selected)
    make_communication_figure(out, selected)
    summary = {"sample_strata": len(metadata), "donors": 8, "condition_pools": 2,
        "catalog_interactions": len(catalog),
        "unresolved_catalog_directions": int(scores.drop_duplicates("id_cp_interaction").direction_status.eq("unresolved").sum()),
        "candidate_contrasts": len(communication),
        "coverage_eligible_contrasts": int(communication.status.eq("available").sum()),
        "insufficient_pair_contrasts": int(communication.status.eq("insufficient_pairs").sum()),
        "integrated_evidence_rows": len(integrated),
        "eligible_cellsign_prior_rows": int(integrated.bridge_eligible.sum()),
        "cellsign_bridge_status_counts": {str(k): int(v) for k, v in integrated.bridge_status.value_counts().items()},
        "ifnb1_contrasts": len(negative), "ifnb1_eligible_contrasts": int(negative.status.eq("available").sum()),
        "inference": "exploratory donor-paired expression compatibility; sequencing-pool confounding; no causal inference",
        "public_only": True, "join_checks": "passed; no unmatched geometry or program keys"}
    json_write(out / "integration_validation.json", summary)
    print(json.dumps(summary, indent=2), flush=True)


def make_communication_figure(out, selected):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    import scgeo as sg
    fig, axes = plt.subplots(1, 2, figsize=(16, 5.2), layout="constrained")
    for ax, state in zip(axes, RECEIVERS):
        frame = selected[selected.receiver_state_id.eq(DATASET+"::"+state)].sort_values("display_rank")
        y = np.arange(len(frame))
        ax.hlines(y, frame.mean_ctrl, frame.mean_stim, color=".6")
        ax.scatter(frame.mean_ctrl, y, label="Control", color="#4477aa", s=40)
        ax.scatter(frame.mean_stim, y, label="IFN-beta", color="#cc6677", s=40)
        labels = ["Sender: "+r.sender+" → receiver: "+r.receiver+"\nLigand → receptor: "+r.interaction_label+f"  ({r.n_pairs}/8 pairs)" for r in frame.itertuples()]
        ax.set(yticks=y, yticklabels=labels, xlabel="Mean CellPhoneDB expression score", title="Receiver: "+state)
        ax.invert_yaxis()
        ax.legend(frameon=False, loc="best")
    fig.suptitle("Candidate compatibility, ranked by coverage then stimulated mean; no signaling claim")
    sg.pl.PlotResult(fig, dict(zip(RECEIVERS, axes)), selected, {
        "dataset": DATASET, "ranking": "complete-pair count, stimulated mean, stable IDs",
        "method": "CellPhoneDB 5.0.1 method1; database5.0.0; log1p(CP10k)",
        "uncertainty_table": "communication_summary.csv.gz; paired descriptive bootstrap",
        "limits": "Shared condition pools; RNA compatibility does not establish signaling."}).save(
        out / "figures/candidate_communication", formats=("png", "svg", "pdf"))
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["download", "prepare", "cellphonedb", "analyze", "integrate", "finalize"])
    p.add_argument("--data-dir", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--limit", type=int)
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.stage == "download":
        download_inputs(args.data_dir)
    elif args.stage == "prepare":
        prepare(args.data_dir, args.output_dir)
    elif args.stage == "cellphonedb":
        run_cpdb(args.data_dir, args.output_dir, args.limit)
    elif args.stage == "analyze":
        analyze(args.data_dir, args.output_dir)
    elif args.stage == "integrate":
        integrate(args.data_dir, args.output_dir)
    else:
        print(finalize(args.output_dir))


if __name__ == "__main__":
    main()
