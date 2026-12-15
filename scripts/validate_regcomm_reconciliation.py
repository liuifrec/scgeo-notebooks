"""Validate both versioned public artifact receipts without raw/per-cell data."""
from pathlib import Path
import hashlib
import json
import nbformat
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def notebook(source, executed):
    original, run = [nbformat.read(p, as_version=4) for p in (source, executed)]
    a, b = [[c for c in nb.cells if c.cell_type == 'code'] for nb in (original, run)]
    assert [c.source for c in a] == [c.source for c in b], 'Code-cell mismatch'
    assert [c.execution_count for c in b] == list(range(1, len(b)+1)), 'Incomplete execution'
    assert not any(o.output_type == 'error' for c in b for o in c.outputs)
    return len(b)


def validate():
    kang = ROOT/'notebooks/applications/regulatory_communication/gse96583/review_final'
    manifest = json.loads((kang/'review_manifest.json').read_text())
    for name, entry in manifest['files'].items():
        assert digest(kang/name) == entry['sha256'], name
    assert notebook(kang/'source.ipynb', kang/'application.executed.ipynb') == 6
    sys.path.insert(0, str(ROOT/'scripts'))
    from snapshot_gse211713_communication import validate_snapshot
    mouse = ROOT/'notebooks/applications/results/gse211713/communication_reconciliation_final'
    validate_snapshot(mouse, source_commit='f0aab763ee772e4d66b5db9b8a8bf8d1f52dc719')
    receipt = json.loads((mouse/'execution_receipt.json').read_text())
    executed = next(p for p in mouse.glob('*.ipynb') if digest(p)==receipt['executed_notebook_sha256'])
    assert notebook(ROOT/'notebooks/applications/regulatory_communication/01_gse211713_regulatory_communication.ipynb', executed)==6
    # Historical snapshot remains bound to its historical execution source.
    old = ROOT/'notebooks/applications/results/gse211713/communication'
    receipt = json.loads((old/'execution_receipt.json').read_text())
    for name, sha in receipt['source_file_sha256'].items():
        content = subprocess.check_output(['git','-C',str(ROOT),'show',f'48a05f4ec53ea2998c6d5501d448c88e710d93a8:{name}'])
        assert hashlib.sha256(content).hexdigest()==sha, name
    for record in json.loads((old/'snapshot_manifest.json').read_text())['files']:
        assert digest(old/record['path'])==record['snapshot_sha256'], record['path']
    closeout = ROOT/'notebooks/applications/regulatory_communication/gse96583/review_closeout_v3'
    manifest = json.loads((closeout/'review_manifest.json').read_text())
    for name, entry in manifest['files'].items():
        assert digest(closeout/name)==entry['sha256'], name
    assert notebook(closeout/'source.ipynb', closeout/'application.executed.ipynb')==6
    mouse_closeout = ROOT/'notebooks/applications/results/gse211713/communication_closeout_v3'
    validate_snapshot(mouse_closeout)
    receipt = json.loads((mouse_closeout/'execution_receipt.json').read_text())
    executed = next(p for p in mouse_closeout.glob('*.ipynb') if digest(p)==receipt['executed_notebook_sha256'])
    assert notebook(ROOT/'notebooks/applications/regulatory_communication/01_gse211713_regulatory_communication.ipynb', executed)==6
    print('PASS: both closeout executions, original reconciliation executions, code correspondence and historical mouse snapshot')


if __name__=='__main__':
    validate()
