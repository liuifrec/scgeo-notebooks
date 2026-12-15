"""Contrast summaries join by explicit scientific identity without new inference."""
from copy import deepcopy
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from gse211713_communication_analysis import attach_contrast_summaries


@pytest.fixture
def tables():
    definition = dict(source_id="GSE211713", contrast_id="control_vs_late_17Gy",
                      group0="control", group1="late_17Gy")
    rows = []
    for sample, condition in (("mouse_A", "control"), ("mouse_B", "late_17Gy")):
        for interaction in ("CPI-complete", "CPI-missing"):
            for program in ("matrix", "contractile"):
                rows.append({**definition, "sample_id": sample, "condition": condition,
                    "id_cp_interaction": interaction, "sender": "myeloid", "receiver": "fibroblast/stromal",
                    "program": program, "mean": 0.0 if interaction == "CPI-complete" else np.nan,
                    "cpdb_raw_mean": 0.2 if interaction == "CPI-complete" else np.nan,
                    "geometry_ci_low": 4.0, "program_value": 0.5})
    evidence = pd.DataFrame(rows)
    evidence.attrs = {"audit": {"rows_before": len(evidence), "checks": ["source_qualified"]},
                      "inference": "cooccurrence only; no additional statistical test"}
    communications = pd.DataFrame([
        {**definition, "id_cp_interaction": "CPI-complete", "sender": "myeloid", "receiver": "fibroblast/stromal",
         "n_control": 5, "n_late": 4, "difference": 1.0, "ci_low": -0.2, "ci_high": 2.0,
         "loo_same_sign_fraction": 1.0, "status": "descriptive", "condition_pvalue_computed": False},
        {**definition, "id_cp_interaction": "CPI-missing", "sender": "myeloid", "receiver": "fibroblast/stromal",
         "n_control": 1, "n_late": 2, "difference": np.nan, "ci_low": np.nan, "ci_high": np.nan,
         "loo_same_sign_fraction": np.nan, "status": "insufficient_biological_coverage", "condition_pvalue_computed": False},
    ])
    programs = pd.DataFrame([
        {**definition, "state": "fibroblast/stromal", "program": "matrix", "difference": 0.1,
         "ci_low": -0.3, "ci_high": 0.4, "status": "descriptive"},
        {**definition, "state": "fibroblast/stromal", "program": "contractile", "difference": -0.2,
         "ci_low": -0.6, "ci_high": 0.3, "status": "descriptive"},
    ])
    return evidence, communications, programs


def test_summary_join_preserves_samples_missingness_order_and_attributes(tables):
    evidence, communications, programs = tables
    before = evidence.copy(deep=True)
    original_attrs = deepcopy(evidence.attrs)
    out = attach_contrast_summaries(evidence, communications.iloc[::-1], programs.iloc[::-1])
    assert len(out) == len(evidence)
    pd.testing.assert_frame_equal(out[evidence.columns], before)
    known = out.id_cp_interaction.eq("CPI-complete")
    assert out.loc[known, "mean"].eq(0).all()
    assert out.loc[known, "communication_contrast_difference"].eq(1).all()
    assert out.loc[known, "communication_contrast_ci_low"].eq(-0.2).all()
    assert out.loc[~known, "communication_contrast_difference"].isna().all()
    assert out.loc[~known, "communication_contrast_status"].eq("insufficient_biological_coverage").all()
    assert out.loc[out.program.eq("matrix"), "program_contrast_difference"].eq(0.1).all()
    assert out.loc[out.program.eq("contractile"), "program_contrast_difference"].eq(-0.2).all()
    assert out["geometry_ci_low"].eq(4.0).all()
    assert not out["communication_contrast_condition_pvalue_computed"].any()
    assert out.attrs["inference"] == original_attrs["inference"]
    assert out.attrs["audit"]["condition_summaries"]["output_rows_unchanged"] is True
    out.attrs["audit"]["checks"].append("changed copy")
    assert evidence.attrs == original_attrs


@pytest.mark.parametrize("which", ["communication", "program"])
@pytest.mark.parametrize("corruption", ["swapped_groups", "cross_source", "missing_row", "duplicate_row", "missing_key"])
def test_summary_join_rejects_invalid_scientific_identity(tables, which, corruption):
    evidence, communications, programs = tables
    table = communications.copy() if which == "communication" else programs.copy()
    if corruption == "swapped_groups":
        table["group0"], table["group1"] = "late_17Gy", "control"
        expected = "group definitions"
    elif corruption == "cross_source":
        table["source_id"] = "another_study"
        expected = "group definitions"
    elif corruption == "missing_row":
        table = table.iloc[:1]
        expected = "lost coverage"
    elif corruption == "duplicate_row":
        table = pd.concat([table, table.iloc[:1]], ignore_index=True)
        expected = "unique, complete"
    else:
        table.loc[0, "source_id"] = None
        expected = "unique, complete"
    if which == "communication":
        communications = table
    else:
        programs = table
    with pytest.raises(ValueError, match=expected):
        attach_contrast_summaries(evidence, communications, programs)


def test_summary_join_never_overwrites_existing_uncertainty(tables):
    evidence, communications, programs = tables
    evidence["communication_contrast_ci_low"] = 999.0
    with pytest.raises(ValueError, match="already exist"):
        attach_contrast_summaries(evidence, communications, programs)
