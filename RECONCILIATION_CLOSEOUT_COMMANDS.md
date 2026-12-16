# Local transfer, installation and reproduction

These are local, unpublished revisions, not installable GitHub pins. Use the
delivered wheel and bundles. Do not install into an existing JupyterHub kernel,
upgrade a server environment, or overwrite a prior result directory.

## Transfer and isolated installation

The delivery contains `scgeo-closeout.bundle`, `notebooks-closeout.bundle`,
`scgeo-regcomm-closeout-review-20261215.zip` and `delivery_manifest.json`.
Both bundles contain complete reachable history for the follow-up branch, the
starting reconciliation branch and the original local implementation branch, and
can be cloned without fetching GitHub. The ZIP contains `dist/` with the wheel
and sdist. Its internal manifest checks review-file sizes and SHA-256 values;
the delivery manifest checks the ZIP and both bundles.

```bash
export SCGEO_REVIEW=/path/to/new/scgeo-closeout-review
export SCGEO_DELIVERY=/path/to/delivery
mkdir -p "$SCGEO_REVIEW"
git clone --branch closeout/regulatory-communication-20261215 "$SCGEO_DELIVERY/scgeo-closeout.bundle" "$SCGEO_REVIEW/scgeo"
git clone --branch closeout/regulatory-communication-20261215 "$SCGEO_DELIVERY/notebooks-closeout.bundle" "$SCGEO_REVIEW/notebooks"
git -C "$SCGEO_REVIEW/scgeo" rev-parse HEAD
git -C "$SCGEO_REVIEW/notebooks" rev-parse HEAD
```

Core must be `f2e33b6f399cb724b92c037a794bec272b80e0b6`; the final application
review head is recorded in `delivery_manifest.json`. Execution-source commits
are preserved separately in each notebook receipt.

Create two new environments to reproduce the validated dependency sets:

```bash
python3.11 -m venv "$SCGEO_REVIEW/env_kang"
python3.12 -m venv "$SCGEO_REVIEW/env_mouse"
"$SCGEO_REVIEW/env_kang/bin/python" -m pip install -r "$SCGEO_REVIEW/notebooks/environment/regcomm_reconciled_py311.txt"
"$SCGEO_REVIEW/env_mouse/bin/python" -m pip install -r "$SCGEO_REVIEW/notebooks/environment/regcomm_reconciled_py312.txt"
export SCGEO_WHEEL=/path/to/unpacked-review/dist/scgeo-0.2.1-py3-none-any.whl
printf '%s  %s\n' 4f664c5cb57f5074e22269f3f2778cb9ed5be99e76130b6f552fb4d361c0c920 "$SCGEO_WHEEL" | sha256sum -c -
"$SCGEO_REVIEW/env_kang/bin/python" -m pip install --no-deps "$SCGEO_WHEEL"
"$SCGEO_REVIEW/env_mouse/bin/python" -m pip install --no-deps "$SCGEO_WHEEL"
"$SCGEO_REVIEW/env_kang/bin/python" -m pip check
"$SCGEO_REVIEW/env_mouse/bin/python" -m pip check
cd "$SCGEO_REVIEW"
env_mouse/bin/python scgeo/scripts/deployment_preflight.py --expected-commit f2e33b6f399cb724b92c037a794bec272b80e0b6 --source-root scgeo --output preflight-py312.json
env_kang/bin/python scgeo/scripts/deployment_preflight.py --expected-commit f2e33b6f399cb724b92c037a794bec272b80e0b6 --source-root scgeo --output preflight-py311.json
```

The preflight checks actual `scgeo.__file__`, distribution version, clean source
commit and installed package bytes. `scgeo==0.2.1` alone does not identify this
unreleased build. No editable install or package copy may shadow the wheel.

For a separate JupyterHub kernel, first ensure the proposed name is unused;
then register it in the user's kernel registry. This leaves every existing
kernel unchanged. Run the analogous commands with Python 3.11 and a `py311`
name for the human notebook.

```bash
"$SCGEO_REVIEW/env_mouse/bin/python" -c "from jupyter_client.kernelspec import KernelSpecManager; assert 'scgeo-regcomm-f2e33b6-py312' not in KernelSpecManager().find_kernel_specs(), 'Choose a new kernel name; do not overwrite'"
"$SCGEO_REVIEW/env_mouse/bin/python" -m ipykernel install --user --name scgeo-regcomm-f2e33b6-py312 --display-name 'ScGeo closeout f2e33b6 (Python 3.12)'
```

## Replay from retained inputs

The exact local paths used in this closeout are below. On another machine,
transfer the retained inputs/native outputs with their manifests and replace
these paths; the compact ZIP intentionally does not contain them. Use new output
directories for every execution. No QC, doublet filtering, annotation refit or
upstream CellPhoneDB execution is needed for these replays.

```bash
export SCGEO_REVIEW=/home/liuyuchen/Github/scgeo/results/regulatory_communication/reconciliation_closeout_v3
export SCGEO_PRIOR=/home/liuyuchen/Github/scgeo/results/regulatory_communication/reconciliation_v2
export SCGEO_PUBLIC=/home/liuyuchen/Github/scgeo/results/regulatory_communication
export SCGEO_SOURCE_ROOT="$SCGEO_REVIEW/scgeo"
export SCGEO_EXPECTED_COMMIT=f2e33b6f399cb724b92c037a794bec272b80e0b6
cd "$SCGEO_REVIEW/notebooks"
../env_mouse/bin/python scripts/execute_gse211713_communication.py --data-dir "$SCGEO_PRIOR/mouse_inputs" --output-dir ../mouse_replay_next --executed-notebook ../mouse_replay_next/application.executed.ipynb --engine inprocess --reuse-cpdb-from "$SCGEO_PRIOR/mouse_run_final"
../env_kang/bin/python scripts/regulatory_communication/execute.py --data-dir "$SCGEO_PUBLIC/data" --output-dir ../kang_replay_next --scgeo-source "$SCGEO_SOURCE_ROOT" --expected-commit "$SCGEO_EXPECTED_COMMIT" --reuse-cpdb-from "$SCGEO_PUBLIC/final" --engine inprocess
../env_kang/bin/python scripts/regulatory_communication/verify_review.py --output-dir ../kang_replay_next --review-dir ../kang_review_next
../env_kang/bin/python scripts/regulatory_communication/verify_paired_receipt.py --output-dir ../kang_replay_next --receipt ../kang_paired_next.json
../env_mouse/bin/python scripts/compare_regcomm_closeout.py --historical notebooks/applications/results/gse211713/communication --previous "$SCGEO_PRIOR/mouse_run_final" --corrected ../mouse_replay_next --output ../mouse_comparison_next
../env_mouse/bin/python scripts/validate_published_mouse_replay.py --source notebooks/applications/results/gse211713/communication --output ../mouse_historical_join_next
../env_mouse/bin/python scripts/snapshot_gse211713_communication.py --data-dir "$SCGEO_PRIOR/mouse_inputs" --output-dir ../mouse_replay_next --destination ../mouse_snapshot_next
../env_mouse/bin/python scripts/snapshot_gse211713_communication.py --destination ../mouse_snapshot_next --validate-only
```

`inprocess` uses the existing tested IPython cell executor, preserving actual
rich outputs, execution counts and source correspondence. It is explicitly
recorded as such; it is not claimed to be a Jupyter socket-kernel execution.
The default `jupyter` option remains available when local kernel sockets work.
New receipts record the source commit actually executed, never a later artifact
commit. Historical snapshot validation uses its recorded historical Git source.

## Acceptance checks

```bash
cd "$SCGEO_REVIEW/scgeo"
../env_mouse/bin/python -m pytest -q
../env_kang/bin/python -m pytest -q
../env_mouse/bin/python scripts/validate_manifests.py
../env_mouse/bin/python scripts/gen_api_docs.py --check
../env_mouse/bin/python scripts/check_documentation.py --companion ../notebooks
cd "$SCGEO_REVIEW"
env_mouse/bin/python scgeo/scripts/smoke_installation.py --source-root scgeo
env_kang/bin/python scgeo/scripts/smoke_installation.py --source-root scgeo
cd notebooks
../env_mouse/bin/python -m pytest -q tests/test_*gse211713_communication*.py tests/test_regulatory_communication*.py
../env_kang/bin/python -m pytest -q tests/test_*gse211713_communication*.py tests/test_regulatory_communication*.py
../env_mouse/bin/python scripts/validate_regcomm_reconciliation.py
```

Building a fresh wheel requires the declared build dependencies in a separate
builder (`build`, `setuptools>=77`, `wheel`). From the clean core source run
`python -m build` (sdist then wheel) and `python -m twine check dist/*`.
Rebuilt archive timestamps may change the wheel hash; verify its 89 package
Python files against the exact source and issue a new build receipt rather than
editing the delivered wheel's checksum. The delivered wheel was built with
`python -m build --no-isolation --outdir ../dist` using the retained builder.

Future remote CI must use the exact approved published core and application
revisions. These local commands and receipts do not constitute remote CI.
