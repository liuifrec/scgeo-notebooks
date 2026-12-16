"""Sample unit, unavailable-estimate and affine-accounting checks."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
import pytest
import anndata as ad
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import gse211713_communication_analysis as app


def test_missing_is_not_zero_or_extra_replication():
    frame = pd.DataFrame({'sample_id': list('abcdefg'),
                          'condition': ['control'] * 3 + ['late_17Gy'] * 4,
                          'value': [0., 0., 0., 2., 2., 2., np.nan]})
    result = app.sample_difference(frame, 'value')
    assert result['n_late'] == 3
    assert result['difference'] == result['ci_low'] == result['ci_high'] == 2
    assert result['loo_same_sign_fraction'] == 1
    with pytest.raises(ValueError, match='One estimate'):
        app.sample_difference(pd.concat([frame, frame.iloc[:1]]), 'value')
    frame.loc[3, 'value'] = np.nan
    assert app.sample_difference(frame, 'value')['status'] == 'insufficient_samples'


def test_unpaired_difference_rejects_the_same_mouse_in_two_conditions():
    frame = pd.DataFrame({'sample_id': ['a', 'b', 'c', 'a', 'e', 'f'],
                          'condition': ['control'] * 3 + ['late_17Gy'] * 3,
                          'value': [0., 0., 0., 2., 2., 2.]})
    with pytest.raises(ValueError, match='cannot occur in both unpaired conditions'):
        app.sample_difference(frame, 'value')


def test_roster_binds_each_accession_to_the_prespecified_condition(tmp_path):
    samples = [r['geo_accession'] for r in app.analysis_specification()['samples']]
    conditions = ['control'] * 5 + ['late_17Gy'] * 4
    # The group sizes remain five/four, so a size-only design check is insufficient.
    conditions[0], conditions[5] = conditions[5], conditions[0]
    obs = pd.DataFrame({'source_id': app.SOURCE, 'sample_id': samples,
                        'condition': conditions, 'state': app.RECEIVER,
                        'annotation_state': 'myofibroblast'}, index=samples)
    a = ad.AnnData(sparse.csr_matrix(np.ones((9, 1))), obs=obs)
    with pytest.raises(ValueError, match='accession-to-condition mapping'):
        app.roster_and_coverage(a, tmp_path)
    assert not (tmp_path / 'sample_contrasts.csv').exists()


def _prepared_receipt(tmp_path):
    # Byte identity validation is independent of the H5AD parser/biological data.
    prepared = tmp_path / 'prepared.h5ad'
    prepared.write_bytes(b'explicit synthetic prepared-file identity fixture')
    (tmp_path / 'analysis_specification.json').write_text(json.dumps(app.analysis_specification()))
    report = {'stage': 'prepared', 'status': 'passed',
              'config_sha256': app.digest(app.CONFIG_PATH), 'prepared_sha256': app.digest(prepared)}
    (tmp_path / 'preparation_report.json').write_text(json.dumps(report))
    return report


def test_prepared_file_receipt_matches_current_design(tmp_path):
    report = _prepared_receipt(tmp_path)
    receipt = app.validate_prepared_input(tmp_path)
    assert receipt['prepared_sha256'] == report['prepared_sha256']
    assert receipt['config_sha256'] == report['config_sha256']
    assert receipt['analysis_specification_sha256'] == app.digest(tmp_path / 'analysis_specification.json')


@pytest.mark.parametrize('mismatch', ['prepared_bytes', 'snapshot', 'config_hash', 'failed_preparation', 'missing_report'])
def test_prepared_input_provenance_mismatch_fails_before_analysis(tmp_path, mismatch):
    report = _prepared_receipt(tmp_path)
    if mismatch == 'prepared_bytes':
        (tmp_path / 'prepared.h5ad').write_bytes(b'changed input')
    elif mismatch == 'snapshot':
        spec = app.analysis_specification()
        spec['representation']['hvg_count'] += 1
        (tmp_path / 'analysis_specification.json').write_text(json.dumps(spec))
    elif mismatch == 'config_hash':
        report['config_sha256'] = '0' * 64
        (tmp_path / 'preparation_report.json').write_text(json.dumps(report))
    elif mismatch == 'failed_preparation':
        report['status'] = 'failed'
        (tmp_path / 'preparation_report.json').write_text(json.dumps(report))
    else:
        (tmp_path / 'preparation_report.json').unlink()
    with pytest.raises((ValueError, FileNotFoundError)):
        app.validate_prepared_input(tmp_path)


def test_geometry_uses_mouse_centers_and_verified_mapping(tmp_path):
    symbols = ['Col1a1', 'Col1a2', 'Col3a1', 'Dcn', 'Lum', 'Pdgfra', 'Tcf21',
               'Hhip', 'Cdh11', 'Pdgfrb', 'Acta2', 'Tagln'] + [f'other{i}' for i in range(20)]
    ids = [f'g{i}' for i in range(32)]
    samples = [f'GSM{x}' for x in list(range(6499593, 6499598)) + list(range(6499609, 6499613))]
    # Unequal cell counts ensure cells are not accidentally used as mouse weights.
    counts = np.arange(31, 40)
    conditions = ['control'] * 5 + ['late_17Gy'] * 4
    rng = np.random.default_rng(31)
    x = rng.uniform(.1, 1., (counts.sum(), 32))
    obs = pd.DataFrame({'source_id': app.SOURCE, 'sample_id': np.repeat(samples, counts),
                        'condition': np.repeat(conditions, counts), 'state': app.RECEIVER,
                        'annotation_state': 'myofibroblast'})
    obs.index = [f'{s}::{i}' for i, s in enumerate(obs.sample_id)]
    x[obs.condition.eq('late_17Gy'), :12] += .5
    a = ad.AnnData(sparse.csr_matrix(x), obs=obs, var=pd.DataFrame({'gene_symbol': symbols}, index=ids))
    loadings = np.linalg.qr(rng.normal(size=(32, 30)))[0]
    a.varm['PCs'] = loadings
    a.obsm['X_pca30'] = x @ loadings
    roster, coverage = app.roster_and_coverage(a, tmp_path)
    effects, programs = app.geometry_and_programs(a, roster, coverage, tmp_path)
    effect = effects[effects.state.eq(app.RECEIVER)].iloc[0]
    centers = np.array([a.obsm['X_pca30'][a.obs.sample_id.eq(s)].mean(0) for s in samples])
    expected = np.linalg.norm(centers[5:].mean(0) - centers[:5].mean(0))
    assert effect.delta_norm == pytest.approx(expected, rel=1e-6)
    audit = pd.read_csv(tmp_path / 'molecular_accounting_summary.csv').iloc[0]
    assert audit.contribution_sum == pytest.approx(expected, rel=1e-6)
    assert (programs[programs.state.eq('myeloid')].value.isna()).all()
    assert coverage[coverage.state.eq('myeloid')].n_cells.eq(0).all()
