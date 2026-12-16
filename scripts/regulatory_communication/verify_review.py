"""Verify executed public artifacts and optionally collect a compact review copy."""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import nbformat
import numpy as np
import pandas as pd
from application import ROOT, digest, json_write


def verify(out, review=None):
    report = json.loads((out / "validation_report.json").read_text())
    if not report["ok"] or not report["environment"]["ok"]:
        raise ValueError("Application validation did not pass")
    for name, entry in report["files"].items():
        if digest(out / name) != entry["sha256"]:
            raise ValueError(f"Run manifest mismatch: {name}")
    source = nbformat.read(ROOT / "notebooks/applications/regulatory_communication/gse96583/application.ipynb", as_version=4)
    executed = nbformat.read(out / "application.executed.ipynb", as_version=4)
    source_code = [c for c in source.cells if c.cell_type == "code"]
    executed_code = [c for c in executed.cells if c.cell_type == "code"]
    if any(c.outputs or c.execution_count is not None for c in source_code):
        raise ValueError("Source notebook must remain output-free")
    if [c.source for c in source_code] != [c.source for c in executed_code]:
        raise ValueError("Executed notebook differs from the source")
    if [c.execution_count for c in executed_code] != list(range(1, len(executed_code)+1)):
        raise ValueError("Incomplete notebook execution")
    if any(o.output_type == "error" for c in executed_code for o in c.outputs):
        raise ValueError("Notebook contains errors")
    if digest(Path(__file__).with_name("application.py")) != report["environment"]["application"]["script_sha256"]:
        raise ValueError("Analysis script differs from the executed source hash")
    tables = out / "tables"
    scores = pd.read_csv(tables / "communication_samples.csv.gz")
    components = pd.read_csv(tables / "component_support.csv.gz")
    expected = components.groupby(["sample_id", "cell_type", "partner"]).agg(
        value=("mean_expression", "min"), n=("gene", "size"),
        measured=("measurement_available", "sum")).reset_index()
    expected.loc[expected.n.ne(expected.measured), "value"] = np.nan
    for side in ("a", "b"):
        renamed = expected.rename(columns={"cell_type": "cell_type_"+side,
            "partner": "partner_"+side, "value": "expected_"+side})
        keys = ["sample_id", "cell_type_"+side, "partner_"+side]
        scores = scores.merge(renamed[keys+["expected_"+side]], on=keys, validate="many_to_one")
    predicted = np.where((scores.expected_a > 0) & (scores.expected_b > 0),
                         (scores.expected_a + scores.expected_b)/2, 0.)
    known = scores[["cpdb_mean", "expected_a", "expected_b"]].notna().all(axis=1)
    np.testing.assert_allclose(scores.loc[known, "cpdb_mean"], predicted[known], atol=2e-6, rtol=1e-6)
    extra = {"ok": True, "verified_run_files": len(report["files"]),
        "executed_code_cells": len(executed_code),
        "executed_notebook_sha256": digest(out / "application.executed.ipynb"),
        "source_notebook_sha256": digest(ROOT / "notebooks/applications/regulatory_communication/gse96583/application.ipynb"),
        "code_cell_correspondence": True, "successful_sequential_execution": True,
        "checked_cpdb_scores": int(known.sum()),
        "max_score_error": float(np.max(np.abs(scores.loc[known, "cpdb_mean"] - predicted[known]))),
        "upstream_scores_replaced": False,
        "score_definition": "minimum required subunit mean per complex, then partner mean; zero when either partner mean is zero",
        "verification_script_sha256": digest(Path(__file__)),
    }
    json_write(out / "review_validation.json", extra)
    if review is not None:
        review.mkdir(parents=True, exist_ok=True)
        names = ["geometry", "sample_centers", "state_report", "populations", "composition",
                 "program_summary", "program_samples", "regulatory_prior", "required_components",
                 "interaction_catalog", "cellsign_prior", "explanation_summary", "explanation_regulators",
                 "representation_per_rep_state", "representation_consensus_state",
                 "local_geometry_state_pair_summary", "local_geometry_pair_summary",
                 "local_geometry_representation_summary", "communication_summary", "integrated_evidence",
                 "displayed_communication", "exogenous_ifnb1_check", "ifnb1_component_support",
                 "cellsign_bridge_audit", "cellsign_all_priors"]
        (review / "tables").mkdir(exist_ok=True)
        for name in names:
            path = tables / (name + ".csv.gz")
            if not path.exists():
                raise ValueError(f"Expected review table missing: {path.name}")
            shutil.copy2(path, review / "tables" / path.name)
        shutil.copytree(out / "figures", review / "figures", dirs_exist_ok=True)
        for name in ("validation_report", "review_validation", "input_audit", "analysis_validation",
                     "integration_validation", "communication_provenance", "environment"):
            shutil.copy2(out / (name+".json"), review / (name+".json"))
        shutil.copy2(out / "application.executed.ipynb", review / "application.executed.ipynb")
        shutil.copy2(ROOT / "notebooks/applications/regulatory_communication/gse96583/application.ipynb", review / "source.ipynb")
        shutil.copy2(out / "native_reuse_receipt.json", review / "native_reuse_receipt.json") if (out / "native_reuse_receipt.json").exists() else None
        if (out / "execution_receipt.json").exists():
            shutil.copy2(out / "execution_receipt.json", review / "execution_receipt.json")
        inventory = {str(p.relative_to(review)): {"sha256": digest(p), "bytes": p.stat().st_size}
                     for p in sorted(review.rglob("*")) if p.is_file() and p.name != "review_manifest.json"}
        json_write(review / "review_manifest.json", {"kind": "compact subset of executed public application",
            "full_output": str(out), "files": inventory, "validation": extra})
    return extra


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--review-dir", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.output_dir, args.review_dir), indent=2))
