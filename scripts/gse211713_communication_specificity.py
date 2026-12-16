"""Post-hoc receiver specificity diagnostics for the nine-mouse application.

This sensitivity keeps the original annotations and fitted representation.  It
does not identify or remove ambient RNA, establish cell purity, or replace the
registered primary analysis.  The additional cross-lineage genes were selected
after inspecting the primary receiver's molecular accounting.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
MARKER_PATH = ROOT / "configs/gse211713_annotation_markers_v1.json"
SCOPE = "posthoc_specificity_sensitivity"
# These are transcript-origin diagnostics, not a rule for relabeling cells.
# Cd74 can be expressed outside immune cells and is not a purity marker.
OBSERVED_CROSS_LINEAGE_GENES = ("Scgb1a1", "Sftpc", "Igkc", "Lyz2", "Cd74")


def _dense(matrix):
    return matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)


def run_receiver_specificity(adata, output):
    """Write bounded diagnostics and return their JSON-serializable audit.

    Parameters
    ----------
    adata
        The validated prepared nine-mouse AnnData, including raw ``counts``,
        full-library normalized ``X``, original annotations, and ``X_pca30``.
        This object is not modified.
    output
        Existing application result directory, or a new directory. All written
        filenames start with ``receiver_specificity_``.

    The high-confidence geometry uses the same PCA30 coordinates, mean sample
    centers, 30-cell minimum, five control/four late mice, and 500 conditional
    mouse-bootstrap draws as the primary geometry. Program differences use the
    existing equal-mouse helper (2,000 draws). No communication analysis or
    reannotation is repeated.
    """
    # Function-local imports allow the primary driver to call this diagnostic.
    import scgeo as sg
    from gse211713_communication_analysis import (
        SOURCE, CONTRAST, GROUPS, RECEIVER, MIN_CELLS, SEED,
        analysis_specification, json_write, sample_difference,
    )

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    config = json.loads(MARKER_PATH.read_text())
    spec = analysis_specification()
    required_obs = {
        "source_id", "sample_id", "condition", "state", "annotation_confidence",
        "annotation_state", "annotation_cluster", "major_cluster_margin",
        "detected_major_marker_fraction", "total_counts", "detected_genes",
    }
    if not required_obs.issubset(adata.obs):
        raise ValueError(f"Missing specificity annotations: {sorted(required_obs - set(adata.obs))}")
    if "counts" not in adata.layers or "X_pca30" not in adata.obsm:
        raise ValueError("Specificity diagnostics require original counts and fitted X_pca30")
    if "gene_symbol" not in adata.var or not adata.obs_names.is_unique:
        raise ValueError("Unique cell identities and measured feature symbols are required")
    if adata.obs[["source_id", "sample_id", "condition"]].isna().any().any():
        raise ValueError("Incomplete source/sample/condition identities")
    expected = {
        r["geo_accession"]: GROUPS[0] if r["dose_gy"] == 0 else GROUPS[1]
        for r in spec["samples"]
    }
    roster = adata.obs[["source_id", "sample_id", "condition"]].drop_duplicates()
    if (len(roster) != 9 or roster.sample_id.duplicated().any()
            or not roster.source_id.eq(SOURCE).all()
            or dict(zip(roster.sample_id.astype(str), roster.condition.astype(str))) != expected):
        raise ValueError("Specificity sensitivity requires the original nine-mouse design")
    roster = roster.sort_values("sample_id").reset_index(drop=True)
    receiver_mask = adata.obs.state.eq(RECEIVER).to_numpy()
    obs = adata.obs.loc[receiver_mask].copy()
    if obs.empty:
        raise ValueError("The registered receiver compartment is absent")
    unknown = set(obs.annotation_confidence.astype(str)) - {"high", "moderate", "low", "ambiguous"}
    if unknown:
        raise ValueError(f"Unknown original annotation confidence labels: {sorted(unknown)}")

    lineages = {k: list(v["genes"]) for k, v in config["major_modules"].items()}
    programs = {
        "stromal_matrix_markers": lineages[RECEIVER],
        "myofibroblast_markers": list(config["refined_modules"]["myofibroblast"]["genes"]),
    }
    gene_sources = {}
    for label, genes in lineages.items():
        for gene in genes:
            gene_sources.setdefault(gene, []).append(f"annotation_major:{label}")
    for label, genes in programs.items():
        for gene in genes:
            gene_sources.setdefault(gene, []).append(f"supplied_program:{label}")
    for gene in OBSERVED_CROSS_LINEAGE_GENES:
        gene_sources.setdefault(gene, []).append("posthoc_primary_geometry_contribution_diagnostic")
    feature_rows, positions, measured_genes = [], [], []
    for gene in sorted(gene_sources):
        found = np.flatnonzero(adata.var.gene_symbol.eq(gene).to_numpy())
        status = "measured_unique" if len(found) == 1 else "absent" if not len(found) else "ambiguous_symbol"
        feature_rows.append({
            "analysis_type": SCOPE, "gene_symbol": gene,
            "feature_id": str(adata.var_names[found[0]]) if len(found) == 1 else None,
            "feature_status": status, "marker_sources": ";".join(gene_sources[gene]),
            "selected_after_primary_result": gene in OBSERVED_CROSS_LINEAGE_GENES,
        })
        if len(found) == 1:
            positions.append(int(found[0]))
            measured_genes.append(gene)
    feature_table = pd.DataFrame(feature_rows)
    gene_index = {gene: i for i, gene in enumerate(measured_genes)}
    # Only a small diagnostic panel is made dense, not the full transcriptome.
    x = _dense(adata[receiver_mask, positions].X).astype(float, copy=False)
    counts = _dense(adata[receiver_mask, positions].layers["counts"])
    if not np.isfinite(x).all() or not np.isfinite(counts).all() or (counts < 0).any():
        raise ValueError("Invalid measured RNA in the receiver diagnostic panel")
    detected = counts > 0
    if not np.array_equal(x > 0, detected):
        raise ValueError("Normalized RNA and retained raw detection disagree")
    strata = ["all", "high", "low"]
    strata += sorted(set(obs.annotation_confidence.astype(str)) - {"high", "low"})
    metadata = {
        "analysis_type": SCOPE, "source_id": SOURCE, "contrast_id": CONTRAST,
        "state": RECEIVER, "primary_labels_changed": False,
    }
    coverage_rows, marker_rows, lineage_rows, refined_rows, program_rows = [], [], [], [], []
    score_columns = [f"major_score_{name.replace('/', '_')}" for name in lineages if name != "proliferating"]
    stromal_score = "major_score_fibroblast_stromal"
    other_score_columns = [c for c in score_columns if c != stromal_score]
    have_scores = set(score_columns).issubset(obs.columns)
    refined_labels = sorted(set(obs.annotation_state.astype(str)))
    for sample in roster.itertuples():
        sample_mask = obs.sample_id.eq(sample.sample_id).to_numpy()
        for confidence in strata:
            keep = sample_mask.copy()
            if confidence != "all":
                keep &= obs.annotation_confidence.eq(confidence).to_numpy()
            n = int(keep.sum())
            local = obs.loc[keep]
            base = {**metadata, "sample_id": str(sample.sample_id),
                    "condition": str(sample.condition), "confidence_subset": confidence, "n_cells": n}
            count_status = "eligible" if n >= MIN_CELLS else "insufficient_cells" if n else "absent"
            coverage_rows.append({
                **base, "cell_count_status": count_status,
                "fraction_of_original_receiver": n / int(sample_mask.sum()) if sample_mask.any() else np.nan,
                "median_total_counts": float(local.total_counts.median()) if n else np.nan,
                "median_detected_genes": float(local.detected_genes.median()) if n else np.nan,
                "median_detected_stromal_marker_fraction": float(local.detected_major_marker_fraction.median()) if n else np.nan,
                "fraction_other_annotation_module_score_higher": float(
                    (local[other_score_columns].max(axis=1) > local[stromal_score]).mean()
                ) if n and have_scores else np.nan,
            })
            for feature in feature_rows:
                gene = feature["gene_symbol"]
                j = gene_index.get(gene)
                measured = n > 0 and j is not None
                marker_rows.append({
                    **base, **feature,
                    "mean_log1p_cp10k": float(x[keep, j].mean()) if measured else np.nan,
                    "fraction_detected_raw": float(detected[keep, j].mean()) if measured else np.nan,
                    "summary_status": "measured" if measured else "absent_population" if not n else feature["feature_status"],
                })
            for lineage, members in lineages.items():
                indices = [gene_index[g] for g in members if g in gene_index]
                score = f"major_score_{lineage.replace('/', '_')}"
                lineage_rows.append({
                    **base, "marker_module": lineage, "n_requested_markers": len(members),
                    "n_uniquely_measured_markers": len(indices),
                    "mean_measured_marker_log1p_cp10k": float(x[keep][:, indices].mean()) if n and indices else np.nan,
                    "mean_measured_marker_detection_fraction": float(detected[keep][:, indices].mean()) if n and indices else np.nan,
                    "fraction_any_marker_detected_raw": float(detected[keep][:, indices].any(axis=1).mean()) if n and indices else np.nan,
                    "mean_original_annotation_robust_z_score": float(local[score].mean()) if n and score in local else np.nan,
                    "evidence_status": "shared_annotation_RNA_not_independent_cell_identity_validation",
                })
            for label in refined_labels:
                count = int(local.annotation_state.eq(label).sum())
                refined_rows.append({**base, "annotation_state": label, "n_refined_cells": count,
                                     "within_subset_fraction": count / n if n else np.nan})
            if confidence == "high":
                for program, members in programs.items():
                    indices = [gene_index[g] for g in members if g in gene_index]
                    complete = len(indices) == len(members)
                    available = n >= MIN_CELLS and complete
                    program_rows.append({
                        **base, "program": program, "n_requested_members": len(members),
                        "n_measured_members": len(indices),
                        "value": float(x[keep][:, indices].mean()) if available else np.nan,
                        "status": "measured" if available else "incomplete_program" if not complete else count_status,
                        "evidence_status": "supplied_program_measured_RNA_shared_annotation",
                    })
    coverage = pd.DataFrame(coverage_rows)
    markers = pd.DataFrame(marker_rows)
    high_programs = pd.DataFrame(program_rows)
    high_coverage = coverage[coverage.confidence_subset.eq("high")]
    eligible = high_coverage[high_coverage.cell_count_status.eq("eligible")]
    n_by_condition = {group: int(eligible.condition.eq(group).sum()) for group in GROUPS}
    planned = {group: int(roster.condition.eq(group).sum()) for group in GROUPS}
    complete_roster = n_by_condition == planned
    geometry = {
        **metadata, "confidence_subset": "high", "representation": "X_pca30", "center": "mean",
        "representation_refitted": False, "group0": GROUPS[0], "group1": GROUPS[1],
        "n_control": n_by_condition[GROUPS[0]], "n_late": n_by_condition[GROUPS[1]],
        "n_planned_control": planned[GROUPS[0]], "n_planned_late": planned[GROUPS[1]],
        "bootstrap_draws": 500, "bootstrap_seed": SEED, "bootstrap_unit": "independent_mouse",
        "interval_scope": "mouse_bootstrap_conditional_on_original_fitted_representation_and_selected_cells",
        "status": "descriptive" if complete_roster else "insufficient_original_nine_mouse_coverage",
        "ambient_confounding_resolved": False,
    }
    center_table = pd.DataFrame()
    if complete_roster:
        high_mask = receiver_mask & adata.obs.annotation_confidence.eq("high").to_numpy()
        # Geometry requires only the original coordinates and sample identities.
        work = ad.AnnData(obs=adata.obs.loc[high_mask].copy())
        work.obsm["X_pca30"] = np.asarray(adata.obsm["X_pca30"])[high_mask].copy()
        sg.tl.robust_shift(work, rep="X_pca30", condition_key="condition",
                           group0=GROUPS[0], group1=GROUPS[1], sample_key="sample_id",
                           by="state", center="mean", n_boot=500, seed=SEED,
                           store_key="receiver_specificity_sensitivity")
        bundle = work.uns["scgeo"]["receiver_specificity_sensitivity"]
        point = bundle["by"][RECEIVER]
        geometry.update(
            delta_norm=point["delta_norm"], normalized_delta_norm=point["normalized_delta_norm"],
            ci_low=point["bootstrap_magnitude_ci95"][0], ci_high=point["bootstrap_magnitude_ci95"][1],
            n_cells_control=point["n_cells0"], n_cells_late=point["n_cells1"],
        )
        center_table = sg.get.sample_centers(bundle)
        center_table["analysis_type"] = SCOPE
        center_table["source_id"] = SOURCE
        center_table["confidence_subset"] = "high"
    program_contrasts = []
    for program, table in high_programs.groupby("program", observed=True):
        result = sample_difference(table, "value", n_boot=2000)
        if not complete_roster:
            # Do not silently substitute a different set of mice for this audit.
            result.update(status="insufficient_original_nine_mouse_coverage",
                          difference=np.nan, ci_low=np.nan, ci_high=np.nan, loo_same_sign_fraction=np.nan)
        program_contrasts.append({
            **metadata, "confidence_subset": "high", "program": program,
            "group0": GROUPS[0], "group1": GROUPS[1], **result,
            "bootstrap_draws": 2000, "bootstrap_seed": SEED,
            "control_mean": float(table.loc[table.condition.eq(GROUPS[0]), "value"].mean()),
            "late_mean": float(table.loc[table.condition.eq(GROUPS[1]), "value"].mean()),
            "evidence_status": "supplied_program_measured_RNA_shared_annotation",
        })
    tables = {
        "coverage": coverage,
        "markers": markers,
        "lineages": pd.DataFrame(lineage_rows),
        "refined_composition": pd.DataFrame(refined_rows),
        "high_confidence_geometry": pd.DataFrame([geometry]),
        "high_confidence_sample_programs": high_programs,
        "high_confidence_program_contrasts": pd.DataFrame(program_contrasts),
    }
    if not center_table.empty:
        tables["high_confidence_sample_centers"] = center_table
    for name, table in tables.items():
        table.to_csv(output / f"receiver_specificity_{name}.csv", index=False)
    diagnostic_means = (markers[markers.gene_symbol.isin(OBSERVED_CROSS_LINEAGE_GENES)]
                        .groupby(["confidence_subset", "condition", "gene_symbol"], observed=True)
                        .agg(mean_log1p_cp10k=("mean_log1p_cp10k", "mean"),
                             fraction_detected_raw=("fraction_detected_raw", "mean"),
                             n_mice=("mean_log1p_cp10k", "count"))
                        .reset_index())
    cluster_counts = obs.groupby(["annotation_cluster", "annotation_confidence"], observed=True).size()
    audit = {
        "analysis_type": SCOPE, "status": "completed", "source_id": SOURCE, "contrast_id": CONTRAST,
        "receiver": RECEIVER, "primary_selection_changed": False,
        "representation_refitted": False, "normalization_recomputed": False,
        "ambient_confounding_resolved": False,
        "selection": "original receiver state and original annotation_confidence == high",
        "marker_config": str(MARKER_PATH.relative_to(ROOT)),
        "marker_config_sha256": hashlib.sha256(MARKER_PATH.read_bytes()).hexdigest(),
        "observed_cross_lineage_genes": list(OBSERVED_CROSS_LINEAGE_GENES),
        "diagnostic_gene_selection": "posthoc: conspicuous non-stromal-associated transcripts in primary receiver contribution table",
        "annotation_confidence_definition": {
            "cluster_major_margin_minimum": config["assignment_rules"]["high_confidence_margin"],
            "fraction_original_stromal_markers_detected_minimum": config["assignment_rules"]["minimum_detected_marker_fraction_for_moderate"],
            "negative_lineage_exclusion_applied": False,
            "definition_scope": "original cluster-level margin plus cell-level marker detection; not a cell-purity probability",
        },
        "planned_sample_counts": planned, "high_confidence_eligible_sample_counts": n_by_condition,
        "original_receiver_cells": int(len(obs)),
        "high_confidence_cells": int(obs.annotation_confidence.eq("high").sum()),
        "low_confidence_cells": int(obs.annotation_confidence.eq("low").sum()),
        "cluster_confidence_counts": [
            {"annotation_cluster": str(cluster), "annotation_confidence": str(confidence), "n_cells": int(count)}
            for (cluster, confidence), count in cluster_counts.items()
        ],
        "high_confidence_geometry": geometry,
        "high_confidence_program_contrasts": program_contrasts,
        "cross_lineage_equal_mouse_summaries": diagnostic_means.to_dict(orient="records"),
        "diagnostic_features": feature_table.to_dict(orient="records"),
        "output_tables": [f"receiver_specificity_{name}.csv" for name in tables],
        "limitations": [
            "posthoc sensitivity motivated by the primary result, not an independently registered confirmation",
            "confidence uses the same measured RNA and cluster annotation as the primary selection",
            "high confidence does not exclude ambient RNA, residual doublets, coarse labels, or within-state composition",
            "cross-lineage transcript detection is not proof of contamination; Cd74 can be expressed by nonimmune cells",
            "filtered expression matrices alone do not recover empty-droplet information or resolve ambient contamination",
            "unchanged PCA was fitted to all retained cells and can retain cross-lineage contributions after subset selection",
            "program bootstrap intervals are descriptive and conditional; no causal signaling or TF activity is established",
        ],
    }
    json_write(output / "receiver_specificity_audit.json", audit)
    return audit
