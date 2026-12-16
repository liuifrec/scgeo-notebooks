"""A completed notebook manifest must not hash a mutable pending receipt."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch
import nbformat


def test_completed_manifest_and_execution_receipt_agree(tmp_path, monkeypatch):
    script = Path(__file__).resolve().parents[1] / 'scripts/regulatory_communication/execute.py'
    spec = importlib.util.spec_from_file_location('human_executor', script)
    executor = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(executor)
    notebook = nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell('''
import hashlib, json, os
from pathlib import Path
out = Path(os.environ['SCGEO_REGCOMM_OUTPUT'])
(out / 'synthetic_result.txt').write_text('a measured zero stays zero: 0')
files = {str(p.relative_to(out)): hashlib.sha256(p.read_bytes()).hexdigest()
         for p in out.rglob('*') if p.is_file()}
(out / 'validation_report.json').write_text(json.dumps({'files': files}))
''')])
    monkeypatch.setattr(executor.nbformat, 'read', lambda *a, **k: notebook)
    monkeypatch.setattr(sys, 'argv', [str(script), '--data-dir', str(tmp_path), '--output-dir', str(tmp_path / 'out'),
        '--scgeo-source', str(tmp_path), '--expected-commit', 'f' * 40, '--engine', 'inprocess'])
    with patch.dict(os.environ, {}):
        executor.main()
    out = tmp_path / 'out'
    receipt = json.loads((out / 'execution_receipt.json').read_text())
    assert receipt['status'] == 'passed' and receipt['code_cells'] == 1
    assert receipt['executed_notebook_sha256'] == hashlib.sha256((out / 'application.executed.ipynb').read_bytes()).hexdigest()
    for name, sha in json.loads((out / 'validation_report.json').read_text())['files'].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == sha
