"""Small paired fixtures exercise coverage, not evidence of a biological effect."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location("regcomm", Path(__file__).resolve().parents[1] /
    "scripts/regulatory_communication/application.py")
app = importlib.util.module_from_spec(spec)
spec.loader.exec_module(app)


def fixture():
    # Donor offsets are large; only paired contrasts remove them exactly.
    return pd.DataFrame([
        {"donor_id": f"study::d{i}", "condition": c, "value": i * 100. + (c == "stim"),
         "n_cells": 20 + 9*i + 3*(c == "stim")}
        for i in range(8) for c in ["ctrl", "stim"]
    ])


def test_paired_donor_summary_uses_pairs_and_not_cell_weights():
    f = fixture()
    result = app.paired_summary(f, "value")
    assert result["n_pairs"] == 8 and result["paired_delta"] == 1
    assert result["ci_low"] == 1 and result["ci_high"] == 1
    assert result["positive_pairs"] == 8
    pd.testing.assert_frame_equal(f, fixture())


def test_missing_state_or_subunit_never_becomes_zero():
    f = fixture()
    f.loc[f.donor_id.isin(["study::d0", "study::d1", "study::d2"]) & f.condition.eq("stim"), "value"] = np.nan
    result = app.paired_summary(f, "value")
    assert result["status"] == "insufficient_pairs" and result["n_pairs"] == 5
    assert np.isnan(result["paired_delta"]) and "study::d0" in result["excluded_donors"]
    assert result["positive_pairs"] == 5  # available-pair counts remain descriptive


def test_available_pair_estimate_states_selection():
    f = fixture()
    f = f[~(f.donor_id.eq("study::d0") & f.condition.eq("stim"))]
    result = app.paired_summary(f, "value")
    assert result["n_pairs"] == 7 and result["n_roster_donors"] == 8
    assert result["excluded_donors"] == "study::d0" and result["paired_delta"] == 1


def test_duplicate_sample_join_is_rejected():
    f = fixture()
    with pytest.raises(ValueError, match="Nonunique"):
        app.paired_summary(pd.concat([f, f.iloc[:1]]), "value")


def test_threshold_is_configuration_not_species_assumption():
    f = fixture()[fixture().donor_id.isin(["study::d0", "study::d1"])]
    assert app.paired_summary(f, "value")["status"] == "insufficient_pairs"
    result = app.paired_summary(f, "value", min_pairs=2)
    assert result["n_pairs"] == 2 and result["paired_delta"] == 1


def test_geometry_pairs_jointly_resample_biological_donors():
    frame = pd.DataFrame([dict(sample=f"d{i}", condition=c, coordinate=j,
        value=i*1000 + j*20 + (c=="stim")*(j+1))
        for i in range(8) for c in ("ctrl", "stim") for j in range(2)])
    result = app.paired_geometry_summary(frame.sample(frac=1, random_state=2))
    assert result["n_pairs"] == 8
    assert result["geometric_effect"] == pytest.approx(np.sqrt(5))
    assert result["geometry_ci_low"] == pytest.approx(np.sqrt(5))
    assert result["geometry_ci_high"] == pytest.approx(np.sqrt(5))
    partial = frame[~(frame['sample'].isin(['d0', 'd1', 'd2']) & frame.condition.eq('stim'))]
    result = app.paired_geometry_summary(partial)
    assert result['status'] == 'insufficient_pairs' and result['n_pairs'] == 5
    assert result['excluded_donors'] == 'd0;d1;d2'
    assert np.isnan(result['geometric_effect'])


def test_paired_communication_rejects_mixed_ordered_pairs_and_aliquots():
    f = fixture()
    f['sender'], f['receiver'] = 'S', 'R'
    f.loc[0, 'sender'], f.loc[0, 'receiver'] = 'R', 'S'
    with pytest.raises(ValueError, match='Mixed'):
        app.paired_summary(f, 'value')
    f = fixture()
    f['sample_id'] = f.donor_id  # invalid: same ID for two condition-specific aliquots
    with pytest.raises(ValueError, match='sample_id'):
        app.paired_summary(f, 'value')
