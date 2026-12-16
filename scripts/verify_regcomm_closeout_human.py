"""Read-only numerical equivalence and real-aliquot categorical join audit."""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import pandas as pd
import scgeo as sg


def verify(previous, current, output):
    output.mkdir(parents=True, exist_ok=True)
    compared = []
    for source in sorted((previous / 'tables').glob('*.csv.gz')):
        new = current / 'tables' / source.name
        pd.testing.assert_frame_equal(pd.read_csv(source, low_memory=False), pd.read_csv(new, low_memory=False), check_exact=True)
        compared.append(source.name)
    plotted = []
    for source in sorted((previous / 'figures').glob('*.csv')):
        pd.testing.assert_frame_equal(pd.read_csv(source, low_memory=False),
                                      pd.read_csv(current / 'figures' / source.name, low_memory=False), check_exact=True)
        plotted.append(source.name)
    def read(name):
        return pd.read_csv(current / 'tables' / (name + '.csv.gz'), low_memory=False)
    summary, integrated, bridge = [read(n) for n in ['communication_summary', 'integrated_evidence', 'cellsign_bridge_audit']]
    assert len(summary) == 23600 and summary.status.eq('available').sum() == 50
    assert len(integrated) == 47200 and bridge.bridge_eligible.sum() == 0
    assert summary.loc[summary.status.eq('available'), 'n_pairs'].value_counts().to_dict() == {6: 26, 8: 18, 7: 6}
    samples = read('communication_samples').merge(read('displayed_communication')[[
        'id_cp_interaction', 'sender_state_id', 'receiver_state_id']],
        on=['id_cp_interaction', 'sender_state_id', 'receiver_state_id'], validate='many_to_one')
    assert len(samples) == 128
    populations = read('populations')
    state_names = populations[['state_id', 'cell_type']].drop_duplicates().set_index('state_id').cell_type
    assert state_names.index.is_unique
    roster = populations[['source_id', 'sample_id', 'donor_id', 'condition', 'pool_id']].drop_duplicates().assign(
        contrast_id=summary.contrast_id.iloc[0], group0='ctrl', group1='stim')
    geometry = read('geometry')
    effects = geometry[['source_id', 'contrast_id', 'representation', 'geometric_effect', 'geometry_ci_low', 'geometry_ci_high']].copy()
    effects['state'] = geometry.state_id.map(state_names)
    effects['evidence_source'], effects['evidence_status'] = 'paired receiver RNA geometry', 'measured_RNA_geometry'
    scores = read('program_samples')
    programs = scores[['source_id', 'sample_id', 'condition', 'program', 'signed_target_expression']].rename(columns={'signed_target_expression': 'value'})
    programs['state'] = scores.state_id.map(state_names)
    programs['evidence_source'], programs['evidence_status'] = 'supplied signed DoRothEA targets', 'measured_target_expression_not_TF_activity'
    links = samples[['source_id', 'receiver', 'id_cp_interaction']].drop_duplicates().assign(contrast_id=summary.contrast_id.iloc[0])
    links = links.merge(pd.DataFrame({'program': ['STAT1', 'NFKB1']}), how='cross').assign(
        link_source='explicit_receiver_cooccurrence', link_evidence_status='cooccurrence_without_eligible_bridge')
    kwargs = dict(interactions=samples, sample_contrasts=roster, state_effects=effects, programs=programs, links=links)
    original = deepcopy(kwargs)
    ordinary = sg.get.communication_evidence(**kwargs)
    categorical = deepcopy(kwargs)
    for frame in categorical.values():
        for column in frame:
            if pd.api.types.is_object_dtype(frame[column].dtype) or pd.api.types.is_string_dtype(frame[column].dtype):
                frame[column] = pd.Categorical(frame[column], categories=list(frame[column].dropna().unique()) + ['unused_' + column])
    categoricals_before = deepcopy(categorical)
    converted = sg.get.communication_evidence(**categorical)
    pd.testing.assert_frame_equal(ordinary.astype(object), converted.astype(object))
    assert len(ordinary) == 256 and ordinary.program_join_status.eq('joined').all()
    for name in kwargs:
        pd.testing.assert_frame_equal(original[name], kwargs[name])
        pd.testing.assert_frame_equal(categoricals_before[name], categorical[name])
    ordinary.to_csv(output / 'human_displayed_aliquot_evidence.csv.gz', index=False)
    report = {'status': 'passed', 'scgeo_file': sg.__file__, 'contrasts': 23600,
        'eligible_contrasts': 50, 'integrated_rows': 47200, 'eligible_cellsign_bridges': 0,
        'all_scientific_tables_exactly_equal': compared, 'plotted_source_tables_exactly_equal': plotted,
        'displayed_aliquot_rows': 128, 'sample_level_join_rows': 256,
        'categorical_object_equivalence': True, 'caller_tables_unchanged': True,
        'summary_weights_unchanged': True,
        'audit_script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (output / 'human_equivalence.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for n in ['previous', 'current', 'output']:
        p.add_argument('--' + n, required=True, type=Path)
    a = p.parse_args()
    verify(a.previous, a.current, a.output)
