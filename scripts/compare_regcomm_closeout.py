"""Audit the bounded correction separately from historical mouse sensitivity.

Reads aggregate evidence only. Does not rerun preprocessing, fit a model, rank
new candidates or replace any historical receipt. Keys retain ordered roles.
"""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd

PAIR = ['source_id', 'contrast_id', 'id_cp_interaction', 'sender', 'receiver']
SAMPLE_PAIR = ['source_id', 'sample_id', 'condition', 'id_cp_interaction', 'sender', 'receiver']


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compare(historical, previous, corrected, output):
    output.mkdir(parents=True, exist_ok=True)
    inputs = {}

    def read(root, name):
        path = root / name
        if not path.exists():
            path = path.with_name(path.name + '.gz')
        inputs[str(path)] = digest(path)
        return pd.read_csv(path)

    def aligned(a, b, keys):
        for table in (a, b):
            if table[keys].isna().any().any() or table.duplicated(keys).any():
                raise ValueError('Missing/duplicate comparison identities')
        joined = a.merge(b, on=keys, how='outer', validate='one_to_one', suffixes=('_historical', '_new'), indicator=True)
        if not joined['_merge'].eq('both').all():
            raise ValueError('Different comparison universe')
        return joined.drop(columns='_merge')

    population = aligned(read(historical, 'population_coverage.csv'), read(corrected, 'population_coverage.csv'),
                         ['source_id', 'sample_id', 'condition', 'state'])
    population['n_cells_change'] = population.n_cells_new - population.n_cells_historical
    population.to_csv(output / 'mouse_population_comparison.csv', index=False)
    totals = population.groupby('state')[['n_cells_historical', 'n_cells_new', 'n_cells_change']].sum()
    totals.to_csv(output / 'mouse_population_totals.csv')
    geometry = aligned(read(historical, 'state_effects.csv'), read(corrected, 'state_effects.csv'),
                       ['source_id', 'contrast_id', 'state', 'representation'])
    geometry['norm_percent_change'] = 100 * (geometry.delta_norm_new / geometry.delta_norm_historical - 1)
    geometry.to_csv(output / 'mouse_geometry_comparison.csv', index=False)
    programs = aligned(read(historical, 'program_contrasts.csv'), read(corrected, 'program_contrasts.csv'),
                       ['source_id', 'contrast_id', 'state', 'program'])
    programs.to_csv(output / 'mouse_program_comparison.csv', index=False)
    aligned(read(historical, 'sample_programs.csv'), read(corrected, 'sample_programs.csv'),
            ['source_id', 'sample_id', 'condition', 'state', 'program']).to_csv(
                output / 'mouse_sample_program_comparison.csv', index=False)
    old, new = [read(p, 'communication_condition_contrasts.csv') for p in (historical, corrected)]
    contrasts = aligned(old, new, PAIR)
    contrasts['eligible_historical'] = contrasts.status_historical.eq('descriptive')
    contrasts['eligible_new'] = contrasts.status_new.eq('descriptive')
    shared = contrasts.eligible_historical & contrasts.eligible_new
    contrasts['sign_changed_when_jointly_eligible'] = shared & (
        np.sign(contrasts.difference_historical) != np.sign(contrasts.difference_new))
    contrasts.to_csv(output / 'mouse_contrast_comparison.csv.gz', index=False)
    displayed_old, displayed_new = [read(p, 'displayed_candidates.csv') for p in (historical, corrected)]
    display = displayed_old[PAIR + ['interacting_pair']].merge(displayed_new[PAIR + ['interacting_pair']],
        on=PAIR, how='outer', indicator=True, suffixes=('_historical', '_new'))
    display.to_csv(output / 'mouse_displayed_comparison.csv', index=False)

    before, after = [read(p, 'communication_candidate_samples.csv.gz') for p in (previous, corrected)]
    boundary = aligned(before, after, SAMPLE_PAIR)
    pd.testing.assert_series_equal(boundary.cpdb_raw_mean_historical, boundary.cpdb_raw_mean_new,
                                   check_names=False, check_exact=True)
    changed = boundary.interaction_eligible_historical.ne(boundary.interaction_eligible_new)
    boundary.loc[changed].to_csv(output / 'mouse_threshold_changed_sample.csv', index=False)
    assert changed.sum() == 1, 'Unexpected support changes'
    row = boundary.loc[changed].iloc[0]
    assert (row.sample_id, row.id_cp_interaction, row.sender, row.receiver) == (
        'GSM6499610', 'CPI-SS05ABE6795', 'epithelial', 'fibroblast/stromal')
    component = [c for c in json.loads(row.ligand_subunit_rna_json_new) if c['mouse_symbol'] == 'Efnb2'][0]
    assert (component['n_detected'], component['n_population'], component['expression_threshold_pass']) == (34, 340, False)
    assert int(before.interaction_eligible.sum()) == 1407 and int(after.interaction_eligible.sum()) == 1406
    prior_contrasts = read(previous, 'communication_condition_contrasts.csv')
    # The unsupported contrast loses its one available late estimate. Its
    # individual measurement survives, but it has no eligible condition effect.
    for field in ['difference', 'ci_low', 'ci_high', 'status']:
        pd.testing.assert_series_equal(prior_contrasts.set_index(PAIR)[field].sort_index(),
                                       new.set_index(PAIR)[field].sort_index())
    for name in ['population_coverage.csv', 'state_effects.csv', 'program_contrasts.csv', 'sample_programs.csv']:
        pd.testing.assert_frame_equal(read(previous, name), read(corrected, name), check_exact=True)
    prior_display = read(previous, 'displayed_candidates.csv')
    pd.testing.assert_frame_equal(prior_display, displayed_new[prior_display.columns], check_exact=True)
    complete_old = old.n_control.eq(5) & old.n_late.eq(4)
    complete_new = new.n_control.eq(5) & new.n_late.eq(4)
    assert new.status.eq('descriptive').sum() == 117 and complete_new.sum() == 82
    historical_summary = json.loads((historical / 'analysis_summary.json').read_text())
    corrected_summary = json.loads((corrected / 'analysis_summary.json').read_text())
    report = {
        'status': 'passed', 'comparison': 'independent reproduction, not exact historical preprocessing',
        'historical_input': historical_summary['input_sha256'], 'new_input': corrected_summary['input_sha256'],
        'historical_cells': historical_summary['n_cells'], 'new_cells': corrected_summary['n_cells'],
        'earliest_observed_divergence': 'after doublet filtering, before annotation and geometry',
        'historical_preprocessing_cause': 'unresolved; original per-cell records unavailable',
        'late_epithelial_cells': population.loc[population.state.eq('epithelial') & population.condition.eq('late_17Gy'),
                                               ['n_cells_historical', 'n_cells_new']].sum().to_dict(),
        'eligible_contrasts': [int(old.status.eq('descriptive').sum()), int(new.status.eq('descriptive').sum())],
        'complete_contrasts': [int(complete_old.sum()), int(complete_new.sum())],
        'historically_complete_still_complete': int((contrasts.n_control_historical.eq(5) & contrasts.n_late_historical.eq(4)
                                                   & contrasts.n_control_new.eq(5) & contrasts.n_late_new.eq(4)).sum()),
        'high_confidence_stromal_cells': [json.loads((p / 'receiver_specificity_audit.json').read_text())['high_confidence_cells']
                                          for p in (historical, corrected)],
        'same_contrast_keys': len(contrasts), 'jointly_eligible': int(shared.sum()),
        'lost_eligibility': int((contrasts.eligible_historical & ~contrasts.eligible_new).sum()),
        'gained_eligibility': int((~contrasts.eligible_historical & contrasts.eligible_new).sum()),
        'effect_sign_changes': int(contrasts.sign_changed_when_jointly_eligible.sum()),
        'jointly_eligible_effect_correlation': float(contrasts.loc[shared, ['difference_historical', 'difference_new']].corr().iloc[0, 1]),
        'displayed_overlap': int(display['_merge'].eq('both').sum()),
        'boundary_correction': {'supported_rows': [1407, 1406], 'changed_rows': 1,
                               'all_raw_means_equal': True, 'all_effects_intervals_and_displayed_eight_equal': True,
                               'detected_count': 34, 'population_denominator': 340},
        'interpretation': ['Population changes cannot establish individual cell annotation transitions.',
                          'Norms summarized within each fitted representation; coordinate vectors are not directly compared.',
                          'Signed/defined program expression is not measured TF activity or independent validation.',
                          'Receiver-specificity sensitivity remains post hoc; ambient RNA is unresolved.'],
        'inputs_sha256': inputs}
    (output / 'mouse_sensitivity.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'inputs_sha256'}, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('historical', 'previous', 'corrected', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args()
    compare(a.historical, a.previous, a.corrected, a.output)
