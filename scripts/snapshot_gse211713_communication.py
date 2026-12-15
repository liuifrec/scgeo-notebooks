#!/usr/bin/env python3
"""Export completed aggregate evidence for review without per-cell matrices."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def validate_snapshot(destination, *, source_commit=None):
    import nbformat
    dest = Path(destination).resolve()
    manifest = json.loads((dest / 'snapshot_manifest.json').read_text())
    for record in manifest['files']:
        path = dest / record['path']
        if digest(path) != record['snapshot_sha256'] or path.stat().st_size != record['bytes']:
            raise ValueError(f'Snapshot file changed: {record["path"]}')
    receipt = json.loads((dest / 'execution_receipt.json').read_text())
    if receipt['status'] != 'passed':
        raise ValueError('Snapshot has no passed execution receipt')
    notebooks = [p for p in dest.glob('*.ipynb') if digest(p) == receipt['executed_notebook_sha256']]
    if len(notebooks) != 1:
        raise ValueError('Snapshot notebook and execution receipt differ')
    nb = nbformat.read(notebooks[0], as_version=4)
    nbformat.validate(nb)
    cells = [c for c in nb.cells if c.cell_type == 'code']
    if [c.execution_count for c in cells] != list(range(1, receipt['code_cells'] + 1)):
        raise ValueError('Notebook code cells did not all execute sequentially')
    if any(o.output_type == 'error' for c in cells for o in c.outputs):
        raise ValueError('Snapshot notebook contains an execution error')
    root = Path(__file__).resolve().parents[1]
    source_commit = source_commit or receipt.get('application_source_commit')
    for name, sha in receipt['source_file_sha256'].items():
        actual = (hashlib.sha256(subprocess.check_output(['git', '-C', str(root), 'show', f'{source_commit}:{name}'])).hexdigest()
                  if source_commit else digest(root / name))
        if actual != sha:
            raise ValueError(f'Application source differs from the recorded execution: {name}')
    print(f'Validated {len(manifest["files"])} aggregate files and {len(cells)} executed code cells')


def snapshot(data_dir, output_dir, destination):
    data, output, dest = map(lambda p: Path(p).resolve(), (data_dir, output_dir, destination))
    if output == dest or output in dest.parents or dest in output.parents:
        raise ValueError('Snapshot and analysis directories must be separate')
    receipt = json.loads((output / 'execution_receipt.json').read_text())
    if receipt.get('status') != 'passed':
        raise ValueError('Only a completed, successful execution can be exported')
    notebooks = [p for p in output.glob('*.ipynb') if digest(p) == receipt['executed_notebook_sha256']]
    if len(notebooks) != 1:
        raise ValueError('Exactly one notebook must match the completed execution receipt')
    checks = json.loads((output / 'checksums.json').read_text())
    for name, sha in checks.items():
        if digest(output / name) != sha:
            raise ValueError(f'Completed run output changed: {name}')
    dest.mkdir(parents=True, exist_ok=True)
    records = []

    def copy(source, relative, origin):
        source, relative = Path(source), Path(relative)
        compress = source.suffix in {'.csv', '.tsv'} and source.stat().st_size > 250_000
        if compress:
            relative = relative.with_name(relative.name + '.gz')
        target = dest / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if compress:
            with source.open('rb') as src, target.open('wb') as dst:
                with gzip.GzipFile(fileobj=dst, mode='wb', filename='', mtime=0) as zipped:
                    shutil.copyfileobj(src, zipped)
        else:
            shutil.copyfile(source, target)
        records.append({'path': str(relative), 'source': origin,
                        'source_sha256': digest(source), 'snapshot_sha256': digest(target),
                        'bytes': target.stat().st_size,
                        'operation': 'gzip_without_value_changes' if compress else 'byte_copy'})

    for source in sorted(output.iterdir()):
        if source.is_file() and source.suffix in {'.csv', '.gz', '.json', '.ipynb'}:
            name = 'complete_run_checksums.json' if source.name == 'checksums.json' else source.name
            copy(source, name, 'analysis/' + source.name)
    for source in sorted((output / 'figures').glob('*')):
        if source.suffix in {'.png', '.svg', '.pdf'}:
            copy(source, Path('figures') / source.name, 'analysis/figures/' + source.name)
    for name in ('run_provenance.json', 'protein_orthology_mapping_audit.csv',
                 'native_input_feature_map.csv', 'directional_protein_interaction_universe.csv'):
        copy(output / 'cellphonedb' / name, Path('cellphonedb') / name, 'analysis/cellphonedb/' + name)
    for directory in sorted((output / 'cellphonedb').glob('GSM*')):
        for name in ('import_provenance.json', 'mean_comparability_audit.json', 'native_reuse_receipt.json'):
            if name == 'native_reuse_receipt.json' and not (directory / name).exists():
                continue
            copy(directory / name, Path('cellphonedb') / directory.name / name,
                 f'analysis/cellphonedb/{directory.name}/{name}')
    for relative in (
        'analysis_specification.json', 'sample_manifest.csv', 'preparation_report.json',
        'annotation_confidence_counts.csv',
        'orthology/orthology_report.json', 'orthology/retrieval.json', 'orthology/query.xml',
        'orthology/orthology_audit.csv', 'orthology/strict_mouse_human.csv',
        'preparation/gene_universe_and_hvgs.csv', 'preparation/qc/qc_filter_rules.csv',
        'preparation/qc/qc_summary_by_mouse_pre_doublet.csv',
        'preparation/annotation/marker_definitions.csv',
        'preparation/annotation/cluster_marker_scores.csv',
        'preparation/annotation/state_marker_scores.csv',
    ):
        copy(data / relative, Path('preparation_provenance') / relative, 'preparation/' + relative)
    manifest = {'status': 'completed_aggregate_snapshot', 'files': records,
                'source_execution_notebook_sha256': receipt['executed_notebook_sha256'],
                'includes': 'all candidate sample rows, condition contrasts, integrated evidence, programs, geometry, figures and provenance',
                'omits': 'raw matrices, per-cell data, native per-cell CPDB inputs and recomputable native wide outputs',
                'compression': 'Large CSV/TSV files are losslessly gzip-compressed; no table rows are filtered'}
    (dest / 'snapshot_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps({'files': len(records), 'bytes': sum(r['bytes'] for r in records),
                      'destination': str(dest)}, indent=2))
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--destination', type=Path, required=True)
    parser.add_argument('--validate-only', action='store_true')
    args = parser.parse_args()
    if args.validate_only:
        validate_snapshot(args.destination)
    else:
        if args.data_dir is None or args.output_dir is None:
            parser.error('--data-dir and --output-dir are required to create a snapshot')
        snapshot(args.data_dir, args.output_dir, args.destination)
