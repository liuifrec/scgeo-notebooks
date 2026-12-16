"""Collect final local reconciliation receipts; never modify analysis outputs."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import shutil
import pandas as pd


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def collect(workspace, destination):
    root, out = Path(workspace).resolve(), Path(destination).resolve()
    out.mkdir(parents=True, exist_ok=True)
    audit = root / 'audit'

    def load(path):
        return json.loads(Path(path).read_text())

    def table(folder, name):
        path = folder / (name + '.csv')
        return pd.read_csv(path if path.exists() else folder / (name + '.csv.gz'))

    tests = {}
    for key, log in [('core_python311', 'final_core_tests_python311.log'),
                     ('core_python312', 'final_core_tests_python312.log'),
                     ('applications_python312', 'final_application_tests.log')]:
        content = (audit / log).read_text()
        match = re.search(r'(\d+) passed(?:, (\d+) skipped)?[^\n]*$', content.strip())
        assert match, log
        tests[key] = {'passed': int(match[1]), 'skipped': int(match[2] or 0),
                      'log': 'logs/' + log, 'log_sha256': digest(audit / log)}
    checks = {}
    for name, log, marker in [
        ('api', 'final_api_checks.log', '107 public exports'),
        ('generated_docs', 'final_generated_docs.log', '8 generated API pages'),
        ('documentation', 'final_documentation_checks.log', 'PASS: scgeo-notebooks'),
        ('package_metadata', 'final_twine.log', 'PASSED'),
        ('installed_wheel', 'final_wheel_smoke.log', 'PASS:'),
        ('both_artifact_sets', 'final_artifact_validation.log', 'PASS: both new executions'),
    ]:
        assert marker in (audit / log).read_text(), log
        checks[name] = {'passed': True, 'log': 'logs/' + log,
                        'log_sha256': digest(audit / log)}
    logs = {entry['log'].split('/', 1)[1] for entry in [*tests.values(), *checks.values()]}
    logs.update(['final_core_build.log', 'final_synthetic_gallery.log',
                 'paired_validation_final_complete_sets.log', 'final_mouse_reproduction_audit.log'])
    (out / 'logs').mkdir(exist_ok=True)
    for name in sorted(logs):
        shutil.copy2(audit / name, out / 'logs' / name)

    kang = load(root / 'kang_run_final/integration_validation.json')
    mouse_old = root / 'notebooks/notebooks/applications/results/gse211713/communication'
    mouse_new = root / 'mouse_run_final'
    mouse = {}
    for label, folder in [('published_primary', mouse_old), ('independent_reproduction', mouse_new)]:
        summary = load(folder / 'analysis_summary.json')
        contrast, geometry = table(folder, 'communication_condition_contrasts'), table(folder, 'state_effects')
        mouse[label] = {
            'prepared_sha256': summary['input_sha256'], 'cells': summary['n_cells'],
            'candidate_contrasts': len(contrast),
            'coverage_eligible_contrasts': int(contrast.status.eq('descriptive').sum()),
            'complete_nine_mouse_contrasts': int((contrast.n_control.eq(5) & contrast.n_late.eq(4)).sum()),
            'stromal_geometry': geometry[geometry.state.eq('fibroblast/stromal')][
                ['delta_norm', 'ci_low', 'ci_high']].to_dict('records')[0],
        }
    synthetic = load(root / 'synthetic_gallery_final/benchmark_summary.json')
    assert all(synthetic['checks'].values())
    paired = load(audit / 'final/paired_estimator_validation.json')
    assert paired['ok'] and paired['all_complete_pair_id_sets_and_exclusion_rosters_verified']
    report = {
        'schema_version': 1, 'software_validation_passed': True,
        'merge_ready': False, 'remote_ci_for_local_commits': False,
        'package_identity': load(audit / 'final/package_identity.json'),
        'tests': tests, 'checks': checks,
        'synthetic_gallery': {'checks': synthetic['checks'],
                              'summary_sha256': digest(root / 'synthetic_gallery_final/benchmark_summary.json')},
        'directionality': load(audit / 'directionality_summary.json'),
        'GSE96583': {'corrected': kang, 'paired_verification': paired,
                     'unchanged_estimands_max_absolute_change': load(audit / 'final/kang_unchanged_estimands.json'),
                     'notebook': load(root / 'kang_run_final/review_validation.json')},
        'GSE211713': {**mouse, 'notebook': load(mouse_new / 'execution_receipt.json'),
                      'primary_join_replay': load(root / 'mouse_primary_replay_final/validation.json'),
                      'reproduction_discrepancy': load(audit / 'final/mouse_reproduction_discrepancy.json')},
        'boundaries': {'private_data_access': False, 'frozen_manuscript_changes': False,
                       'statistical_methods_changed': False, 'new_dataset': False,
                       'pushed': False, 'merged': False, 'released': False},
        'blockers': ['Original nine-mouse prepared matrix and per-cell doublet records are unavailable.',
                     'Independent reproduction retains 12 more cells; exact doublet-stage cause unresolved.',
                     'Publication approval and CI on the actual published candidates are still required.'],
        'collection_script_sha256': digest(__file__),
    }
    (out / 'validation.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'software_validation_passed': True, 'merge_ready': False, 'tests': tests}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace', required=True)
    parser.add_argument('--destination', required=True)
    args = parser.parse_args()
    collect(args.workspace, args.destination)
