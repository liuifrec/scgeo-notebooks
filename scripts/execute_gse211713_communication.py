#!/usr/bin/env python3
"""Execute the public application notebook and record outputs and provenance.

The default Jupyter engine uses a temporary kernel spec. The optional in-process
IPython engine runs the same cells when local kernel sockets are unavailable.
"""
from __future__ import annotations
import argparse
import os
import sys
import json
import tempfile
import io
import hashlib
from pathlib import Path
from datetime import datetime, timezone
from unittest.mock import patch
import traceback
import subprocess

import nbformat
from nbclient import NotebookClient
from jupyter_client.kernelspec import KernelSpecManager
from jupyter_client import KernelManager

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'notebooks/applications/regulatory_communication/01_gse211713_regulatory_communication.ipynb'


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


class CellStream(io.TextIOBase):
    """Retain print/display order in the explicit-display application cells."""
    def __init__(self, cell, name, flush_displays):
        self.cell, self.name, self.flush_displays = cell, name, flush_displays

    def write(self, value):
        self.flush_displays()
        if value:
            last = self.cell.outputs[-1] if self.cell.outputs else None
            if last is not None and last.output_type == 'stream' and last.name == self.name:
                last.text += value
            else:
                self.cell.outputs.append(nbformat.v4.new_output('stream', name=self.name, text=value))
        return len(value)

    def flush(self):
        self.flush_displays()


def execute_inprocess(nb, env):
    """Execute every code cell through IPython, retaining real rich outputs."""
    from IPython.core.interactiveshell import InteractiveShell
    from IPython.utils.capture import capture_output

    # capture_output resolves the active IPython singleton to intercept display().
    shell = InteractiveShell.instance()
    previous_cwd = Path.cwd()
    try:
        os.chdir(ROOT)
        with patch.dict(os.environ, env):
            count = 0
            for cell in nb.cells:
                if cell.cell_type != 'code':
                    continue
                count += 1
                cell.outputs = []
                cell.execution_count = count
                started = datetime.now(timezone.utc).isoformat()
                print(f'Executing code cell {count}', flush=True)
                with capture_output(stdout=True, stderr=True, display=True) as captured:
                    consumed = 0
                    def flush_displays():
                        nonlocal consumed
                        outputs = captured.outputs
                        for item in outputs[consumed:]:
                            cell.outputs.append(nbformat.v4.new_output(
                                'display_data', data=item.data, metadata=item.metadata or {}))
                        consumed = len(outputs)
                    sys.stdout = CellStream(cell, 'stdout', flush_displays)
                    sys.stderr = CellStream(cell, 'stderr', flush_displays)
                    result = shell.run_cell(cell.source, store_history=True)
                    flush_displays()
                cell.metadata['execution'] = {
                    'engine': 'ipython-inprocess', 'started': started,
                    'completed': datetime.now(timezone.utc).isoformat()}
                error = result.error_before_exec or result.error_in_exec
                if error is not None:
                    cell.outputs.append(nbformat.v4.new_output(
                        'error', ename=type(error).__name__, evalue=str(error),
                        traceback=traceback.format_exception(type(error), error, error.__traceback__)))
                    raise RuntimeError(f'Notebook code cell {count} failed') from error
                print(f'Completed code cell {count}', flush=True)
    finally:
        os.chdir(previous_cwd)


def execute_jupyter(nb, env, transport):
    with tempfile.TemporaryDirectory(prefix='scgeo-communication-kernel-') as tmp:
        directory = Path(tmp) / 'scgeo-communication'
        directory.mkdir()
        (directory / 'kernel.json').write_text(json.dumps({
            'argv': [sys.executable, '-m', 'ipykernel_launcher', '-f', '{connection_file}'],
            'display_name': 'scGeo communication application', 'language': 'python'}))
        manager = KernelManager(kernel_name='scgeo-communication', transport=transport,
                                ip=str(Path(tmp) / 'connection') if transport == 'ipc' else '127.0.0.1',
                                kernel_spec_manager=KernelSpecManager(kernel_dirs=[tmp]))
        client = NotebookClient(nb, km=manager, timeout=1800, resources={'metadata': {'path': str(ROOT)}})
        client.execute(env=env, cleanup_kc=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--executed-notebook', type=Path, required=True)
    parser.add_argument('--transport', choices=('tcp', 'ipc'), default='tcp')
    parser.add_argument('--engine', choices=('jupyter', 'inprocess'), default='jupyter')
    parser.add_argument('--reuse-cpdb-from', type=Path, help='Hash- and matrix-verified retained native run; downstream analysis is reexecuted')
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(SCGEO_COMMUNICATION_DATA_DIR=str(args.data_dir.resolve()),
               SCGEO_COMMUNICATION_OUTPUT_DIR=str(args.output_dir.resolve()),
               MPLBACKEND='Agg', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    if args.reuse_cpdb_from:
        env['SCGEO_COMMUNICATION_REUSE_CPDB_FROM'] = str(args.reuse_cpdb_from.resolve())
    else:
        env.pop('SCGEO_COMMUNICATION_REUSE_CPDB_FROM', None)
    nb = nbformat.read(SOURCE, as_version=4)
    source_hash = digest(SOURCE)
    execution_inputs = sorted(set(
        [SOURCE, Path(__file__), ROOT / 'environment/gse211713_communication_requirements.txt']
        + list((ROOT / 'scripts').glob('*gse211713*.py'))
        + list((ROOT / 'configs').glob('*gse211713*.json'))))
    source_hashes = {str(p.relative_to(ROOT)): digest(p) for p in execution_inputs}
    args.executed_notebook.parent.mkdir(parents=True, exist_ok=True)
    nb.metadata['execution'] = {'engine': args.engine, 'python': sys.version,
                                'kernel_transport': args.transport if args.engine == 'jupyter' else None}
    receipt = {'status': 'running', 'execution_engine': args.engine,
               'application_source_commit': subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip(),
               'kernel_transport': args.transport if args.engine == 'jupyter' else None,
               'started_at_utc': datetime.now(timezone.utc).isoformat(),
               'source_notebook_sha256': source_hash, 'source_file_sha256': source_hashes}
    receipt_path = output / 'execution_receipt.json'
    receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
    (output / 'checksums.json').unlink(missing_ok=True)
    try:
        if args.engine == 'inprocess':
            execute_inprocess(nb, env)
        else:
            execute_jupyter(nb, env, args.transport)
        changed = [name for name, sha in source_hashes.items() if digest(ROOT / name) != sha]
        if changed:
            raise RuntimeError(f'Execution source files changed during the run: {changed}')
    except BaseException as error:
        receipt.update(status='failed', error_type=type(error).__name__, error=str(error),
                       completed_at_utc=datetime.now(timezone.utc).isoformat())
        receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
        raise
    finally:
        nbformat.write(nb, args.executed_notebook)
    if any(o.get('output_type') == 'error' for c in nb.cells if c.cell_type == 'code' for o in c.get('outputs', [])):
        raise RuntimeError('Notebook contains an execution error')
    receipt.update(status='passed', executed_notebook_sha256=digest(args.executed_notebook),
                   completed_at_utc=datetime.now(timezone.utc).isoformat(),
                   code_cells=sum(c.cell_type == 'code' for c in nb.cells))
    receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
    checks = {str(f.relative_to(output)): digest(f) for f in sorted(output.rglob('*'))
              if f.is_file() and f.suffix != '.h5ad' and f.name != 'checksums.json'}
    (output / 'checksums.json').write_text(json.dumps(checks, indent=2) + '\n')
    print(f'Executed {receipt["code_cells"]} code cells: {args.executed_notebook}')


if __name__ == '__main__':
    main()
