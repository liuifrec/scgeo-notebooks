# GSE96583 · Paired donor responses to IFN-β

[Both studies](../README.md) · [Executed notebook](review_closeout_v3/application.executed.ipynb) · [Paired shifts](review_closeout_v3/figures/state_geometry.svg) · [Target expression](review_closeout_v3/figures/regulatory_programs.svg)

The [corrected analysis](review_closeout_v3/integration_validation.json) retained 50 of 23,600 candidate contrasts after coverage checks. None had an eligible CellSign link to the selected STAT1 or NFKB1 programs. Pairing controls for donor identity. Sequencing pool remains confounded with condition.

Use the [analysis record](../../../../RECONCILIATION_CLOSEOUT.md) and [replay commands](../../../../RECONCILIATION_CLOSEOUT_COMMANDS.md) for the corrected results. The [earlier comparison](../../../../RECONCILIATION.md) explains the changes to interaction direction and coverage.

## Public RNA regulatory and communication application

The following original setup and [historical results](RESULTS.md) document the earlier importer and its original thresholds.

This is a bounded KUSANAGI application, separate from the frozen paper workflows.
It connects measured state geometry, supplied regulatory priors and candidate
communication while preserving their different meanings. No package release,
private data, ATAC transfer, CyTOF, spatial or circRNA analysis is involved.

Start with [the pre-analysis specification](SPECIFICATION.md), including the
documented correction to treatment/pooling order from the original Methods.
The [source notebook](application.ipynb) executes the workflow; its outputs and
execution counts are intentionally empty. The implementation is
[application.py](../../../../scripts/regulatory_communication/application.py).
The [input manifest](inputs/inputs.json) pins every downloaded input by SHA256.

## Selection and reuse

GSE96583 / Kang 2018 provides measured RNA, eight identifiable paired donors,
and multiple potential sender/receiver populations. Donor aliquots were treated
separately with IFN-beta or control for six hours, then pooled by condition for
sequencing. The two sequencing pools remain confounded with condition. This is
a processed public derivative maintained by pertpy, not a reconstruction of the
paper's original cell-filtering or differential-expression analysis.

The selected derivative has 24,673 cells and 15,706 genes. CD14 monocytes and CD4
T cells were frozen as receivers before fitting; all 16 strata exceed 20 cells
for both. All eight populations remain in the sender roster, including missing
and insufficiently covered strata. The narrower existing HSPC examples were
unsuitable for a measured immune communication application; the replicated
mouse-lung example would require an additional orthology layer.

ScGeo's existing estimators, signed-regulon interpretation and PlotResult exports
are reused. The only new library API is the external `sg.get.cellphonedb`
importer. CellPhoneDB itself is installed only in this application environment.
COMET and other regulatory/communication methods are not dependencies or claimed
results. No broad method comparison is attempted.

## Reproduce in an isolated environment

Use **Python 3.11** and a new environment path. Do not upgrade an existing
JupyterHub environment or replace a working kernel. These commands assume the
two reviewed feature branches are available as local clean checkouts; this work
has not been published to a package index.

```bash
SCGEO_SRC=/absolute/path/to/scgeo
NOTEBOOKS_SRC=/absolute/path/to/scgeo-notebooks
APP_ENV=/absolute/path/to/new/scgeo-regcomm-env
APP_DATA=/absolute/path/to/public-regcomm-inputs
APP_OUT=/absolute/path/to/regcomm-results

python3.11 -m venv "$APP_ENV"
"$APP_ENV/bin/python" -m pip install -r "$NOTEBOOKS_SRC/notebooks/applications/regulatory_communication/requirements-lock.txt"
"$APP_ENV/bin/python" -m pip install --no-deps "$SCGEO_SRC"

# Exact local importer commit; do not substitute published scgeo==0.2.1.
SCGEO_COMMIT=6a1a84a2802c64118b9761619874d0227555096e
"$APP_ENV/bin/python" "$NOTEBOOKS_SRC/scripts/regulatory_communication/application.py" download \
  --data-dir "$APP_DATA" --output-dir "$APP_OUT"
"$APP_ENV/bin/python" "$NOTEBOOKS_SRC/scripts/regulatory_communication/execute.py" \
  --data-dir "$APP_DATA" --output-dir "$APP_OUT" \
  --scgeo-source "$SCGEO_SRC" --expected-commit "$SCGEO_COMMIT"
"$APP_ENV/bin/python" "$NOTEBOOKS_SRC/scripts/regulatory_communication/verify_review.py" \
  --output-dir "$APP_OUT"
```

The executor uses a temporary kernel specification inside the output directory
with this exact Python interpreter; it does not register or modify any existing
kernel. To work interactively, register a **new** kernel name, after verifying
that it is unused:

```bash
"$APP_ENV/bin/python" -m jupyter kernelspec list
"$APP_ENV/bin/python" -m ipykernel install --user \
  --name scgeo-regcomm-20261215 --display-name 'ScGeo regulatory communication (isolated)'
```

Manual notebook execution requires `SCGEO_REGCOMM_DATA`, `SCGEO_REGCOMM_OUTPUT`,
`SCGEO_SOURCE_ROOT`, and `SCGEO_EXPECTED_COMMIT` environment variables and the
notebook-repository root as working directory. The executor sets them explicitly.
The existing deployment verifier checks the real imported `scgeo.__file__`,
exact clean source commit, source bytes, AnnData compatibility and `pip check`.
The version string alone does not identify this development interface.

The source notebook runs prepare → ScGeo analysis → 16 external CellPhoneDB runs
→ import/integration → export validation. It regenerates analysis outputs; use a
dedicated result directory. Public downloads are explicit and checksum-checked.
No R runtime is required: the small frozen DoRothEA target subset is included.

## Outputs and meaning

| Output | Meaning |
|---|---|
| `tables/populations.csv.gz` | Complete sample/state counts and fractions; observed zero counts retained |
| `geometry`, `sample_centers`, `state_report` | Existing ScGeo effects and donor centers; paired conditional uncertainty |
| `representation_*`, `local_geometry_*` | Related-representation sensitivity; no cross-coordinate vector averaging |
| `regulatory_prior`, `explanation_*`, `program_*` | Signed prior membership, exact feature accounting, donor expression contrasts |
| `cellphonedb/*` | Actual external means and deconvoluted files, inputs and per-run provenance |
| `component_support`, `communication_samples` | Required subunits, measurements, raw scores, nullable coverage-qualified estimates |
| `communication_summary` | Complete candidate roster, including insufficient paired coverage |
| `integrated_evidence` | Geometry/program/candidate joins with exact IDs, uncertainty and evidence status |
| `exogenous_ifnb1_check`, `ifnb1_component_support` | Explicit check against assigning the added IFN-beta to an endogenous sender |
| `figures/*` | Five figure sets in PNG/SVG/PDF, source CSVs and hashed PlotResult manifests |
| `application.executed.ipynb` | Executed review copy; source notebook stays output-free |
| `validation_report.json` | Input/source/environment evidence and artifact hashes |

Full `.h5ad`, external method files and executed outputs remain outside Git.
Compact aggregate review assets are included in `review/` after execution; see
[RESULTS.md](RESULTS.md) for the observed results and limitations.

The DoRothEA inputs retain human TF, target, sign and confidence. In this frozen
subset all selected A/B edges happen to be confidence A. Unknown measured genes
are excluded from scoring and counted explicitly. Program contributions share
features with the representation and are not independent validation.

The CellSign v5 source contains receptor-to-TF links with unfilled interaction
IDs. Join by its explicit receptor partner and TF, preserve missing original
source fields, and label the result as a receptor–TF prior, never a verified
ligand-specific mechanism. Database candidates are not uniformly soluble signals:
TYROBP–CD44 is retained under its original annotation but is not interpreted as
TYROBP secretion. Missing RNA or unavailable interactions are not zero signaling.

## Sources

- [Kang et al., Nature Biotechnology (2018)](https://doi.org/10.1038/nbt.4042);
  [original Methods, page 9](https://stacks.cdc.gov/view/cdc/79371/cdc_79371_DS1.pdf).
- [pertpy public dataset loader](https://pertpy.scverse.org/en/1.0.3/_modules/pertpy/data/_datasets.html).
- [DoRothEA human signed priors](https://github.com/saezlab/dorothea),
  [Garcia-Alonso et al. (2019)](https://doi.org/10.1101/gr.240663.118).
  The frozen source RDA checksum and extraction filter are in `inputs.json`;
  the upstream resource and its attribution are retained.
- [CellPhoneDB results semantics](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html),
  [database 5.0.0 including CellSign](https://github.com/ventolab/cellphonedb-data/tree/v5.0.0).

Software regression tests validate identities, missingness, pairing, coverage and
source accounting. They do not establish biological mechanisms.
