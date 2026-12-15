# Local reconciliation: regulatory programs and candidate communication

This branch integrates the existing GSE96583 paired-donor and GSE211713
independent-mouse applications. It introduces no dataset, regulatory inference
method, communication execution wrapper in scGeo, or statistical estimand.
The core is frozen locally at `e545b47d5e509be1886acac6e17b292111f09027`.
It is **unpublished**: use the supplied local wheel/bundle, not a GitHub install pin.
Neither reconciliation branch has remote CI or publication approval.

## Entry points and preserved historical results

- [GSE96583 source notebook](notebooks/applications/regulatory_communication/gse96583/application.ipynb),
  [specification](notebooks/applications/regulatory_communication/gse96583/SPECIFICATION.md).
  Eight paired biological donors, sixteen donor-condition aliquots. Sender means
  ligand-expressing population; receiver means receptor-expressing population.
  Historical results and review files remain in the `gse96583` subdirectory;
  corrected downstream execution is versioned separately under `review_v2`.
- [GSE211713 source notebook](notebooks/applications/regulatory_communication/01_gse211713_regulatory_communication.ipynb),
  [specification](configs/gse211713_regulatory_communication_v1.json).
  Nine independent mice (five control, four late), strict one-to-one orthology.
  Published primary and post-hoc results in `results/gse211713/communication`
  remain unchanged. Reproduction outputs are separate under `communication_reconciliation_v2`.

## Core contract and keys

One parser, `get.cellphonedb_results`, retains raw upstream values and tables,
optionally completes a planned catalog and screens explicit population/component
coverage. `get.cellphonedb` delegates to it and provides documented legacy names.
The core integration guide contains the complete signature/return mapping.
Explicit v5 Ligand-Receptor metadata assigns A=ligand/sender and B=receptor/receiver,
regardless of receptor flags. Only absent metadata permits unequal-flag fallback;
unsupported categories remain unresolved. Database direction does not prove signaling.

Both applications use source_id + sample_id + condition + interaction ID + ordered
sender/receiver for specimen-level evidence. source_id + sample_id qualifies the
specimen globally; source_id + donor_id qualifies the biological individual.
GSE96583 sample_id includes the condition (for example GSE96583::patient_101::ctrl),
whereas donor_id repeats across conditions. pool_id is separately recorded.
GSE211713 uses its GSM specimen accession within source_id=GSE211713; each mouse
has one specimen, so its donor_id equals its sample_id. Technical pools are unknown.

GSE96583 contrasts use source_id + contrast_id + interaction ID + sender + receiver.
Its integrated contrast table adds program. It is an application-level many-to-one
summary join, after donor weighting, not a fabricated sample-level join.
GSE211713 uses `get.communication_evidence` on genuine per-mouse measurements,
then attaches independently computed contrast summaries. Program expansion never
creates additional biological samples. Missing estimates stay NA, not zero.

## Intervals and interpretation

GSE96583 robust_shift uses n_boot=0. Its displayed geometric interval is computed
by `paired_geometry_summary`: subtract matched donor vectors, resample donor IDs
jointly, then take the norm of the mean. Program, composition and communication
intervals use `paired_summary` on complete paired differences. Both use equal
donor weights, 2,000 draws and seed 37; eligible IDs and exclusion reasons are
exported. explain_shift explicitly uses paired=True and its own documented paired
sample bootstrap. No paired leave-one-donor-out diagnostic is produced.
Representation sensitivity/local diagnostics use n_boot=0 and no coordinate-vector
comparison across incompatible representations. The GSE211713 independent bootstrap
and independent-mouse leave-one-out helper remain separate and unchanged.

Signed DoRothEA target expression is not measured TF activity; RNA priors and
RNA-derived representations are dependent evidence. CellSign links are receptor-to-TF
priors, never measured signaling. Bridge audits distinguish missing priors,
selected-program mismatch and insufficient coverage. Exogenous IFN-beta and shared
condition sequencing pools remain explicit limitations. Non-secreted/contact partners
remain correctly annotated. GSE211713 orthology, receiver-specificity and ambient-RNA
limitations, and post-hoc sensitivity labels remain in force.

## Reproduction and a separate JupyterHub kernel

Use the review bundle to obtain both local branches and verify the wheel SHA-256
against `package_identity.json`. In the commands below, `CORE` is the local core
checkout, `APPS` this checkout, and `REVIEW` the unpacked review directory. These
commands create new environments only; they do not replace an existing kernel.

```bash
python3.11 -m venv "$HOME/venvs/scgeo-regcomm-kang-v2"
PY="$HOME/venvs/scgeo-regcomm-kang-v2/bin/python"
"$PY" -m pip install -r "$APPS/notebooks/applications/regulatory_communication/gse96583/requirements-lock.txt"
"$PY" -m pip install --no-deps "$REVIEW/dist/scgeo-0.2.1-py3-none-any.whl"
"$PY" "$CORE/scripts/deployment_preflight.py" --source-root "$CORE" --expected-commit e545b47d5e509be1886acac6e17b292111f09027 --output preflight-kang.json
"$PY" -m ipykernel install --user --name scgeo-regcomm-kang-v2 --display-name 'ScGeo reconciliation: paired RNA'
"$PY" "$APPS/scripts/regulatory_communication/execute.py" --data-dir /path/to/public/kang-inputs --output-dir /path/to/new/kang-v2 --scgeo-source "$CORE" --expected-commit e545b47d5e509be1886acac6e17b292111f09027 --reuse-cpdb-from /path/to/verified/historical/kang-run
"$PY" "$APPS/scripts/regulatory_communication/verify_review.py" --output-dir /path/to/new/kang-v2 --review-dir /path/to/new/kang-review-v2

python3.12 -m venv "$HOME/venvs/scgeo-regcomm-mouse-v2"
PY="$HOME/venvs/scgeo-regcomm-mouse-v2/bin/python"
"$PY" -m pip install -r "$APPS/environment/gse211713_communication_requirements.txt"
"$PY" -m pip install "$REVIEW/dist/scgeo-0.2.1-py3-none-any.whl"
"$PY" -m ipykernel install --user --name scgeo-regcomm-mouse-v2 --display-name 'ScGeo reconciliation: independent mice'
export SCGEO_SOURCE_ROOT="$CORE"
export SCGEO_EXPECTED_COMMIT=e545b47d5e509be1886acac6e17b292111f09027
"$PY" "$APPS/scripts/gse211713_communication_data.py" --stage all --data-dir /path/to/new/mouse-inputs --workers 2
"$PY" "$APPS/scripts/execute_gse211713_communication.py" --data-dir /path/to/new/mouse-inputs --output-dir /path/to/new/mouse-v2 --executed-notebook /path/to/new/mouse-v2/application.executed.ipynb
```

Check `jupyter kernelspec list` first and choose a new name if either name already
exists. Never overwrite a working kernelspec. On JupyterHub, select the newly named
kernel and inspect `sys.executable`, `scgeo.__file__` and the preflight report.
Use new output directories. Without verified historical Kang runs, omit the reuse
argument to run all sixteen upstream jobs. Mouse native runs must be regenerated
if the prepared input differs. Historical hashes must never be reassigned to a new run.

CI path filters cover both examples. Since the core candidate is local, the future
remote job requires an explicitly published, reviewed core SHA via workflow input
or repository variable; it must not silently fall back to the old PR32 pin.
