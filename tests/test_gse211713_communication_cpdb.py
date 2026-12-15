"""Small synthetic contracts for the public application; no biological claims."""
import json
from pathlib import Path
import sys
import zipfile

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import gse211713_communication_cpdb as application


@pytest.fixture
def toy_database(tmp_path, monkeypatch):
    data_dir = tmp_path / "inputs"
    db_dir = data_dir / "cellphonedb_database_v5.0.0"
    db_dir.mkdir(parents=True)
    proteins = pd.DataFrame({"id_protein": range(4), "protein_name": ["L_P", "R1_P", "R2_P", "A_P"],
                              "protein_multidata_id": range(4)})
    genes = pd.DataFrame({"id_gene": range(5), "ensembl": ["hL", "hR1", "hR2", "hA1", "hA2"],
                         "gene_name": ["L", "R1", "R2", "A1", "A2"],
                         "hgnc_symbol": ["L", "R1", "R2", "A1", "A2"],
                         "protein_name": ["L_P", "R1_P", "R2_P", "A_P", "A_P"],
                         "protein_id": [0, 1, 2, 3, 3]})
    md = pd.DataFrame({"id_multidata": [0, 1, 2, 3, 4], "name": ["PL", "PR1", "PR2", "PA", "Rcomplex"],
                       "is_complex": [False, False, False, False, True],
                       "receptor": [False, True, True, False, True],
                       "secreted": [True, False, False, True, False], "integrin": [False] * 5})
    interactions = pd.DataFrame({"id_interaction": range(4),
        "id_cp_interaction": ["CPI-main", "CPI-ambiguous", "CPI-undirected", "CPI-nonprotein"],
        "multidata_1_id": [0, 3, 0, 0], "multidata_2_id": [4, 1, 1, 1],
        "annotation_strategy": ["curated"] * 4, "source": ["synthetic_fixture"] * 4,
        "directionality": ["Ligand-Receptor", "Ligand-Receptor", "Adhesion-Adhesion", "Ligand-Receptor"],
        "classification": ["fixture"] * 4, "is_ppi": [True, True, True, False]})
    components = pd.DataFrame({"id_complex_composition": [0, 1], "complex_multidata_id": [4, 4],
                               "protein_multidata_id": [1, 2], "total_protein": [2, 2]})
    tables = {"protein_table": proteins, "gene_table": genes, "multidata_table": md,
              "interaction_table": interactions, "complex_composition_table": components,
              "complex_table": pd.DataFrame({"id_complex": [0], "complex_multidata_id": [4]}),
              "receptor_to_transcription_factor": pd.DataFrame({"Receptor": ["Rcomplex", "R1"], "TF": ["TF_A", "TF_B"]})}
    database = db_dir / "cellphonedb.zip"
    with zipfile.ZipFile(database, "w") as archive:
        for name, table in tables.items():
            archive.writestr(name + ".csv", table.to_csv(index=False))
    monkeypatch.setattr(application, "DATABASE_SHA256", application._sha256(database))
    orthology = pd.DataFrame({"mouse_ensembl_id": ["mL", "mR1", "mR2", "mA1", "mA2"],
                              "mouse_symbol": ["l", "r1", "r2", "a1", "a2"],
                              "human_ensembl_id": ["hL", "hR1", "hR2", "hA1", "hA2"],
                              "human_symbol": ["L", "R1", "R2", "A1", "A2"],
                              "orthology_type": ["ortholog_one2one"] * 5,
                              "orthology_confidence": [1] * 5,
                              "status": ["retained_confident_one2one"] * 5})
    (data_dir / "orthology").mkdir()
    orthology.to_csv(data_dir / "orthology/strict_mouse_human.csv", index=False)
    return data_dir, database, orthology


@pytest.fixture
def toy_data():
    roster, observations, matrix, coverage = [], [], [], []
    for i in range(9):
        sample = f"sample_{i}"
        condition = "control" if i < 5 else "late_17Gy"
        roster.append(dict(source_id=application.SOURCE, sample_id=sample, donor_id=sample,
                           condition=condition, contrast_id="control_vs_late", group0="control", group1="late_17Gy"))
        for state in application.STATES:
            n = 0 if i == 8 and state == "lymphoid" else (2 if i == 0 and state == "endothelial" else 32)
            coverage.append(dict(source_id=application.SOURCE, sample_id=sample, condition=condition,
                state=state, n_cells=n, measurement_status="observed" if n else "absent",
                analysis_status="absent" if n == 0 else ("eligible" if n >= 30 else "insufficient_cells")))
            for j in range(n):
                observations.append(dict(source_id=application.SOURCE, sample_id=sample, condition=condition, state=state))
                matrix.append([2 + i, 2, 3, 0, 0, 100])
    counts = sparse.csr_matrix(np.asarray(matrix, dtype=float))
    totals = np.asarray(counts.sum(axis=1)).ravel()
    x = (sparse.diags(10000 / totals) @ counts).tocsr()
    np.log1p(x.data, out=x.data)
    obs = pd.DataFrame(observations, index=[f"source:cell_{i}" for i in range(len(observations))])
    data = ad.AnnData(x, obs=obs, var=pd.DataFrame(index=["mL", "mR1", "mR2", "mA1", "mA2", "unmapped_background"]))
    data.layers["counts"] = counts
    return data, pd.DataFrame(roster), pd.DataFrame(coverage)


def test_database_universe_and_ambiguous_gene_mapping(toy_database):
    _, database, orthology = toy_database
    model = application._database_model(database, orthology, orthology["mouse_ensembl_id"])
    assert set(model["universe"]["id_cp_interaction"]) == {"CPI-main", "CPI-ambiguous"}
    assert model["partner_components"][4] == [1, 2]
    assert model["component_map"][3]["mapping_status"] == "ambiguous_protein_to_gene"
    assert set(model["input_map"]["mouse_ensembl_id"]) == {"mL", "mR1", "mR2"}
    main = model["universe"].set_index("id_cp_interaction").loc["CPI-main"]
    assert main["receiver_tf_prior"] == "TF_A"
    assert main["receiver_tf_prior_evidence_status"] == "database_prior_only"
    assert main["receiver_tf_activity_measured"] == False


def test_subunit_support_requires_every_component_and_strict_fraction(toy_database):
    _, database, orthology = toy_database
    model = application._database_model(database, orthology, orthology["mouse_ensembl_id"])
    coverage = pd.DataFrame({"state": [application.RECEIVER], "n_cells": [100],
                             "analysis_status": ["eligible"]}).set_index("state")
    expression = {(application.RECEIVER, 1): {"mean_log1p_cp10k": 2.0, "fraction_expressing": 0.9,
                                            "n_detected": 90, "n_population": 100},
                  (application.RECEIVER, 2): {"mean_log1p_cp10k": 0.3, "fraction_expressing": 0.10,
                                            "n_detected": 10, "n_population": 100}}
    result = application._partner_support(4, application.RECEIVER, coverage, model, expression)
    assert result["status"] == "below_expression_threshold"
    assert result["minimum_mean"] == 0.3 and result["minimum_fraction"] == 0.10
    expression.pop((application.RECEIVER, 2))
    result = application._partner_support(4, application.RECEIVER, coverage, model, expression)
    assert result["status"] == "measured_expression_unavailable"
    assert result["n_measured"] == 1 and np.isnan(result["minimum_mean"])
    details = json.loads(result["details"])
    assert details[1]["mean_log1p_cp10k"] is None
    assert details[1]["fraction_expressing"] is None
    coverage.loc[application.RECEIVER, "analysis_status"] = "insufficient_cells"
    result = application._partner_support(4, application.RECEIVER, coverage, model, expression)
    assert result["status"] == "insufficient_cells" and result["n_measured"] == 0


@pytest.mark.parametrize("detected,expected", [(34, "below_expression_threshold"), (35, "supported")])
def test_strict_ten_percent_uses_integer_detection_counts(toy_database, detected, expected):
    _, database, orthology = toy_database
    genes = ["mL", "mR1", "mR2"]
    model = application._database_model(database, orthology, genes)
    counts = np.zeros((340, 3), dtype=np.int32)
    counts[:, :2] = 1
    counts[:detected, 2] = 1
    a = ad.AnnData(sparse.csr_matrix(np.log1p(counts)),
        obs=pd.DataFrame({"state": [application.RECEIVER] * 340}, index=[f"cell_{i}" for i in range(340)]),
        var=pd.DataFrame(index=genes))
    a.layers["counts"] = sparse.csr_matrix(counts)
    coverage = pd.DataFrame({"state": application.STATES, "n_cells": [0, 0, 0, 0, 340],
        "analysis_status": ["absent"] * 4 + ["eligible"]}).set_index("state")
    expression = application._population_expression(a, np.ones(340, dtype=bool), model["input_map"], coverage)
    support = application._partner_support(4, application.RECEIVER, coverage, model, expression)
    assert support["status"] == expected
    detail = json.loads(support["details"])[1]
    assert detail["n_detected"] == detected and detail["n_population"] == 340
    assert detail["fraction_expressing"] == detected / 340
    assert detail["expression_threshold_pass"] is (detected == 35)


def test_orthology_unavailability_never_becomes_a_zero_gene(toy_database):
    _, database, orthology = toy_database
    model = application._database_model(database, orthology.iloc[[0, 1, 3, 4]], orthology["mouse_ensembl_id"])
    assert model["component_map"][2]["mapping_status"] == "strict_orthology_unavailable"
    assert model["component_map"][2]["mouse_ensembl_id"] is None
    with pytest.raises(ValueError, match="confident one-to-one"):
        invalid = orthology.copy()
        invalid.loc[0, "orthology_type"] = "ortholog_one2many"
        application._database_model(database, invalid, orthology["mouse_ensembl_id"])


def test_condition_summaries_use_equal_mice_and_keep_missing_values(toy_data):
    _, roster, _ = toy_data
    candidate = roster[["source_id", "sample_id", "condition"]].copy()
    candidate["id_cp_interaction"], candidate["interacting_pair"] = "CPI-test", "L_R"
    candidate["sender"], candidate["receiver"] = "myeloid", application.RECEIVER
    candidate["mean_for_condition_summary"] = [1, 2, 3, 4, 5, 3, 5, 7, 9]
    candidate["n_cells_a"] = [100000, 30, 30, 30, 30, 30, 30, 30, 100000]
    result = application._condition_contrasts(candidate, roster)
    row = result.iloc[0]
    assert row["difference"] == 3.0 and row["n_control"] == 5 and row["n_late"] == 4
    assert row["loo_same_sign_fraction"] == 1.0 and row["status"] == "descriptive"
    assert row["condition_pvalue_computed"] == False
    pd.testing.assert_frame_equal(result, application._condition_contrasts(candidate.iloc[::-1], roster))
    candidate.loc[:2, "mean_for_condition_summary"] = np.nan
    row = application._condition_contrasts(candidate, roster).iloc[0]
    assert row["n_control"] == 2 and row["n_late"] == 4
    assert row["status"] == "insufficient_biological_coverage"
    assert np.isnan(row["difference"]) and np.isnan(row["ci_low"])


def _native_fixture(adata, *, wrong_mean=False):
    def run(counts_path, metadata_path, database, output):
        native = ad.read_h5ad(counts_path)
        original = native.obs["original_cell_id"].tolist()
        mouse_genes = native.var["mouse_ensembl_id"].tolist()
        np.testing.assert_allclose(native.X.toarray(), adata[original, mouse_genes].X.toarray())
        assert set(native.var_names) == {"hL", "hR1", "hR2"}
        meta = pd.read_csv(metadata_path, sep="\t")
        assert meta.Cell.tolist() == native.obs_names.tolist()
        row = dict(id_cp_interaction="CPI-main", interacting_pair="L_Rcomplex",
                   partner_a="simple:PL", partner_b="complex:Rcomplex", gene_a="L", gene_b=np.nan,
                   secreted=True, receptor_a=False, receptor_b=True, annotation_strategy="curated",
                   is_integrin=False, directionality="Ligand-Receptor", classification="fixture")
        states = sorted(set(native.obs.cell_type))
        means = {state: np.asarray(native.X[native.obs.cell_type.eq(state).to_numpy()].mean(axis=0)).ravel()
                 for state in states}
        columns = {gene: i for i, gene in enumerate(native.var_names)}
        for a in states:
            for b in states:
                value = (means[a][columns["hL"]] + min(means[b][columns["hR1"]], means[b][columns["hR2"]])) / 2
                row[f"{a}|{b}"] = 99.0 if wrong_mean else round(float(value), 6)
        return {"means_result": pd.DataFrame([row])}
    return run


def test_end_to_end_planned_rows_raw_evidence_and_no_renormalization(toy_database, toy_data, tmp_path, monkeypatch):
    data_dir, _, _ = toy_database
    adata, roster, coverage = toy_data
    monkeypatch.setattr(application, "_native_cpdb", _native_fixture(adata))
    monkeypatch.setattr(application.importlib.metadata, "version", lambda name: "5.0.1")
    output = tmp_path / "results"
    candidates, contrasts = application.run_cellphonedb(adata, roster, coverage, data_dir, output)
    assert len(candidates) == 9 * 4 * 2
    assert candidates.groupby(["id_cp_interaction", "sender"]).size().eq(9).all()
    unsupported = candidates[candidates.id_cp_interaction.eq("CPI-ambiguous")]
    assert unsupported.mean_for_condition_summary.isna().all()
    assert unsupported.cpdb_raw_mean.isna().all()
    absent = candidates[candidates.sample_id.eq("sample_8") & candidates.sender.eq("lymphoid")]
    assert absent.n_cells_a.eq(0).all() and absent["mean"].isna().all()
    insufficient = candidates[candidates.sample_id.eq("sample_0") & candidates.sender.eq("endothelial")]
    assert insufficient.n_cells_a.eq(2).all() and insufficient.mean_for_condition_summary.isna().all()
    main = contrasts[contrasts.id_cp_interaction.eq("CPI-main")]
    assert main.status.eq("descriptive").all()
    assert main.set_index("sender").loc["endothelial", "n_control"] == 4
    assert main.set_index("sender").loc["lymphoid", "n_late"] == 3
    audit = json.loads((output / "cellphonedb/run_provenance.json").read_text())
    assert audit["all_planned_sample_rows_retained"] is True
    assert audit["condition_pvalues_computed"] is False
    assert len(audit["mean_comparability_audit"]) == 9
    assert (output / "cellphonedb/sample_0/imported_interactions.csv.gz").is_file()
    assert (output / "cellphonedb/sample_0/direct_subunit_RNA.csv.gz").is_file()


def test_native_mean_comparability_mismatch_is_a_hard_failure(toy_database, toy_data, tmp_path, monkeypatch):
    data_dir, _, _ = toy_database
    adata, roster, coverage = toy_data
    monkeypatch.setattr(application, "_native_cpdb", _native_fixture(adata, wrong_mean=True))
    monkeypatch.setattr(application.importlib.metadata, "version", lambda name: "5.0.1")
    with pytest.raises(ValueError, match="disagree with directly measured subunits"):
        application.run_cellphonedb(adata, roster, coverage, data_dir, tmp_path / "incorrect")


def test_verified_native_reuse_recomputes_support_and_rejects_changes(toy_database, toy_data, tmp_path, monkeypatch):
    data_dir, _, _ = toy_database
    adata, roster, coverage = toy_data
    adata.write_h5ad(data_dir / "prepared.h5ad")
    monkeypatch.setattr(application, "_native_cpdb", _native_fixture(adata))
    monkeypatch.setattr(application.importlib.metadata, "version", lambda name: "5.0.1")
    original = tmp_path / "original"
    before, _ = application.run_cellphonedb(adata, roster, coverage, data_dir, original)
    application._write_json(original / "analysis_summary.json", {
        "input_sha256": application._sha256(data_dir / "prepared.h5ad")})
    checks = {str(p.relative_to(original)): application._sha256(p)
              for p in original.rglob("*") if p.is_file() and p.suffix != ".h5ad"}
    application._write_json(original / "checksums.json", checks)
    monkeypatch.setattr(application, "_native_cpdb", lambda *a: pytest.fail("Upstream was rerun"))
    replay = tmp_path / "replay"
    after, _ = application.run_cellphonedb(adata, roster, coverage, data_dir, replay, reuse_from=original)
    pd.testing.assert_frame_equal(before, after, check_exact=False, atol=1e-12)
    receipts = list(replay.glob("cellphonedb/*/native_reuse_receipt.json"))
    assert len(receipts) == 9
    assert all(json.loads(p.read_text())["matrix_and_cell_feature_order_equal"] for p in receipts)
    source_sample = original / "cellphonedb/sample_0"
    native = ad.read_h5ad(source_sample / "native_input.h5ad")
    sample = next(roster.itertuples(index=False))
    prepared_sha = application._sha256(data_dir / "prepared.h5ad")
    with pytest.raises(ValueError, match="prepared input differs"):
        application._reuse_native(original, tmp_path / "bad", native, sample, {}, "wrong")
    with pytest.raises(ValueError, match="condition"):
        application._reuse_native(original, tmp_path / "bad", native, sample._replace(condition="late_17Gy"), {}, prepared_sha)
    with pytest.raises(ValueError, match="expression_threshold"):
        application._reuse_native(original, tmp_path / "bad", native, sample, {"expression_threshold": 0.2}, prepared_sha)
    native.X.data[0] += 1
    with pytest.raises(ValueError, match="matrix"):
        application._reuse_native(original, tmp_path / "bad", native, sample, {}, prepared_sha)
    with (source_sample / "native_means.tsv").open("a") as handle:
        handle.write("\n")
    native = ad.read_h5ad(source_sample / "native_input.h5ad")
    with pytest.raises(ValueError, match="hash mismatch"):
        application._reuse_native(original, tmp_path / "bad", native, sample, {}, prepared_sha)


def test_design_rejects_duplicate_donors_and_wrong_normalization(toy_data):
    adata, roster, coverage = toy_data
    invalid = roster.copy()
    invalid.loc[1, "donor_id"] = invalid.loc[0, "donor_id"]
    with pytest.raises(ValueError, match="independent mouse donor identity"):
        application._validate_design(adata, invalid, coverage)
    adata.X.data *= 2
    with pytest.raises(ValueError, match="all-gene log1p"):
        application._validate_design(adata, roster, coverage)


def test_existing_pinned_database_requires_no_download(toy_database, monkeypatch):
    data_dir, database, _ = toy_database
    def forbidden(*args):
        raise AssertionError("An existing verified database must not trigger a network request")
    monkeypatch.setattr(application, "_download_database", forbidden)
    assert application._database_path(data_dir) == database


def test_existing_wrong_database_is_never_overwritten(toy_database, monkeypatch):
    data_dir, database, _ = toy_database
    database.write_bytes(b"different database")
    def forbidden(*args):
        raise AssertionError("An existing wrong database must fail before a download")
    monkeypatch.setattr(application, "_download_database", forbidden)
    with pytest.raises(ValueError, match="Existing.*not overwritten"):
        application._database_path(data_dir)
    assert database.read_bytes() == b"different database"


def test_missing_database_uses_version_pinned_downloader(toy_database, tmp_path, monkeypatch):
    _, source, _ = toy_database
    expected = source.read_bytes()
    calls = []
    def download(target, version):
        calls.append(version)
        (Path(target) / "cellphonedb.zip").write_bytes(expected)
    monkeypatch.setattr(application, "_download_database", download)
    actual = application._database_path(tmp_path / "fresh")
    assert calls == ["v5.0.0"]
    assert actual.read_bytes() == expected
    assert not list(actual.parent.glob(".cpdb_download_*"))


def test_bad_download_never_becomes_the_installed_database(toy_database, tmp_path, monkeypatch):
    def download(target, version):
        (Path(target) / "cellphonedb.zip").write_bytes(b"unverified bytes")
    monkeypatch.setattr(application, "_download_database", download)
    destination = tmp_path / "fresh"
    with pytest.raises(ValueError, match="Downloaded.*pinned"):
        application._database_path(destination)
    assert not (destination / "cellphonedb_database_v5.0.0/cellphonedb.zip").exists()
