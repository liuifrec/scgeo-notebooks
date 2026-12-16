"""Execute the source notebook in this interpreter's isolated kernel only."""
from __future__ import annotations

import argparse
import json
import os
import sys
import hashlib
import subprocess
from pathlib import Path

import nbformat
from jupyter_client import KernelManager
from jupyter_client.kernelspec import KernelSpecManager
from nbclient import NotebookClient


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--scgeo-source", required=True, type=Path)
    parser.add_argument("--expected-commit", required=True)
    parser.add_argument("--reuse-cpdb-from", type=Path)
    parser.add_argument("--engine", choices=("jupyter", "inprocess"), default="jupyter")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.environ.update(SCGEO_REGCOMM_DATA=str(args.data_dir.resolve()), SCGEO_REGCOMM_OUTPUT=str(out),
        SCGEO_SOURCE_ROOT=str(args.scgeo_source.resolve()), SCGEO_EXPECTED_COMMIT=args.expected_commit,
        MPLBACKEND="Agg", MPLCONFIGDIR=str(out / "mplconfig"),
        OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", JUPYTER_RUNTIME_DIR=str(out / "jupyter_runtime"))
    if args.reuse_cpdb_from is not None:
        os.environ["SCGEO_REGCOMM_REUSE"] = str(args.reuse_cpdb_from.resolve())
    kernels = out / "kernels"
    kernel = kernels / "regcomm"
    kernel.mkdir(parents=True, exist_ok=True)
    (kernel / "kernel.json").write_text(json.dumps({
        "argv": [sys.executable, "-m", "ipykernel_launcher", "-f", "{connection_file}"],
        "display_name": "ScGeo regulatory communication (isolated execution)", "language": "python"}))
    km = KernelManager(kernel_name="regcomm", kernel_spec_manager=KernelSpecManager(kernel_dirs=[str(kernels)]))
    notebook = root / "notebooks/applications/regulatory_communication/gse96583/application.ipynb"
    nb = nbformat.read(notebook, as_version=4)
    destination = out / "application.executed.ipynb"
    receipt = {"status": "running", "execution_engine": args.engine,
        "application_source_commit": subprocess.check_output(['git', '-C', str(root), 'rev-parse', 'HEAD'], text=True).strip(),
        "source_notebook_sha256": hashlib.sha256(notebook.read_bytes()).hexdigest(),
        "executor_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    receipt_path = out / "execution_receipt.json"
    # The notebook hashes its completed outputs. Keep the pending receipt in
    # memory so that later completion cannot invalidate that artifact manifest.
    try:
        if args.engine == "inprocess":
            # Reuse the tested cell executor; study estimators remain separate.
            sys.path.insert(0, str(root / 'scripts'))
            from execute_gse211713_communication import execute_inprocess
            execute_inprocess(nb, os.environ.copy())
        else:
            client = NotebookClient(nb, km=km, timeout=900, resources={"metadata": {"path": str(root)}})
            client.execute(cleanup_kc=True)
    except BaseException as error:
        receipt.update(status='failed', error_type=type(error).__name__, error=str(error))
        receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
        raise
    finally:
        nbformat.write(nb, destination)
    errors = [output for cell in nb.cells if cell.cell_type == "code" for output in cell.outputs if output.output_type == "error"]
    if errors:
        raise RuntimeError("Notebook contains execution errors")
    receipt.update(status='passed', code_cells=sum(c.cell_type == 'code' for c in nb.cells),
                   executed_notebook_sha256=hashlib.sha256(destination.read_bytes()).hexdigest())
    receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
    print(f"Executed {sum(c.cell_type == 'code' for c in nb.cells)} code cells: {destination}")


if __name__ == "__main__":
    main()
