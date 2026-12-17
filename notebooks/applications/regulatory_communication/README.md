# Regulatory programs and candidate communication

[Workflow home](../../../README.md) · [Public figures](../results/README.md#regulatory-programs-and-candidate-communication) · [Design and inputs](../../../docs/DATASET_MAP.md) · [ScGeo API](https://github.com/liuifrec/scgeo/blob/main/docs/COMMUNICATION.md)

## Compare the two studies

| Study | Sampling design | Source and results |
| --- | --- | --- |
| GSE96583 · human peripheral blood | Eight paired donors. Each condition used a separate sequencing pool. | [Source](gse96583/application.ipynb) · [Executed notebook](gse96583/review_closeout_v3/application.executed.ipynb) · [Coverage](gse96583/review_closeout_v3/integration_validation.json) |
| GSE211713 · mouse lung | Five controls and four independent mice sampled late after irradiation. | [Source](01_gse211713_regulatory_communication.ipynb) · [Executed notebook](../results/gse211713/communication_closeout_v3/application.executed.ipynb) · [Summary](../results/gse211713/communication_closeout_v3/analysis_summary.json) |

Trace each result from a biological sample to an ordered pair of cell populations, then to the ligand and receptor. The receiver program describes target RNA expression. The evidence cannot establish that a receptor was activated.

Use the [execution record](../../../RECONCILIATION_CLOSEOUT.md) for the corrected results and the [replay instructions](../../../RECONCILIATION_CLOSEOUT_COMMANDS.md) for retained inputs. These runs require the ScGeo [development source](https://github.com/liuifrec/scgeo/blob/main/docs/INSTALLATION.md#development-installation). The [earlier comparison](../../../RECONCILIATION.md) documents how the two workflows were aligned.

## Original mouse workflow

The guide below preserves the original source pin and commands. For the corrected detection threshold and updated mouse preparation, use the executed notebook above.

This application links observed cell-state geometry, supplied receiver programs,
and candidate incoming interactions in **GSE211713**, a public whole-lung
radiation study. It uses measured RNA from five control mice and four independent
mice sampled 4–5 months after 17 Gy. It is a new nine-mouse analysis, with fresh
QC, condition-blind annotations and an explicitly fitted expression-linked PCA.

The original study already examined communication using CellChat. This workflow
adds sample-aware scGeo integration and inspectable evidence accounting; it does
not claim a new discovery merely by reanalyzing these interactions.

## Entry points

- [Executable application notebook](01_gse211713_regulatory_communication.ipynb)
- [Prespecified design](../../../configs/gse211713_regulatory_communication_v1.json)
- [Preparation implementation](../../../scripts/gse211713_communication_data.py)
- [Geometry and integration implementation](../../../scripts/gse211713_communication_analysis.py)
- [Optional upstream CellPhoneDB implementation](../../../scripts/gse211713_communication_cpdb.py)
- [scGeo evidence API guide](https://github.com/liuifrec/scgeo/blob/69fbbd47e53b8171cba6255a9c67f2c123edd11a/docs/COMMUNICATION.md)
- [Executed result and selected source tables](../results/gse211713/communication/README.md)

## Design and evidence definitions

| Layer | Definition | Interpretation |
| --- | --- | --- |
| Biological units | GSM6499593–597 control; GSM6499609–612 late 17 Gy | Independent, unpaired mice; late group combines months 4 and 5 |
| Population annotations | Existing major-compartment marker and Leiden rules, refitted without condition labels | Marker-inferred annotations; original publication barcode assignments are unavailable |
| Geometry | Fresh 30-PC affine map of full-library log1p(CP10k), 3,500 condition-blind HVGs | Equal-mouse state displacement; 500 mouse bootstrap draws conditional on fitted coordinates |
| Sensitivity | Nested 10/20/30 PCs, mean and geometric-median centers | Representation/estimator dependence; shared bases are not independent validation |
| Receiver | Fibroblast/stromal compartment | Broad-state composition and refined annotation counts are exported separately |
| Programs | Existing stromal matrix and myofibroblast marker sets | Supplied programs shared with annotation; no network fitting or independent confirmation |
| Communication | CellPhoneDB 5.0.1 simple analysis and database v5.0.0, run separately per mouse | Candidate interaction expression means; no cell-label permutation p-values |
| Orthology | Ensembl confident one-to-one mappings on stable IDs, checked before feature intersection | Human database priors projected to measured mouse RNA; no symbol capitalization shortcut |
| Subunit support | Every required protein component has unambiguous mapped RNA; detection fraction strictly >10% | Molecular compatibility; individual subunit values computed directly from RNA |
| Candidate contrast | Unpaired equal-mouse mean difference and 2,000 mouse bootstrap draws | Descriptive condition association; minimum three eligible mice per group |
| Integrated link | Explicit shared receiver state and contrast | Co-occurrence only; no inferred receptor-to-program or causal relationship |
| Receiver specificity sensitivity | Original high-confidence receiver subset, original fitted PCA and programs | Post-hoc diagnostic prompted by cross-lineage transcripts; does not resolve ambient RNA or replace primary estimates |

Each sample/population requires at least 30 captured cells. Absent population
counts remain zero, while expression and communication estimates for absent or
insufficient populations remain unavailable. Unmapped components, ambiguous
protein/gene mappings, threshold failures and omitted CellPhoneDB results retain
separate status fields. CellSign receptor–TF fields are retained as database
priors, without a claim that the TF was active.

The zero-inclusive coverage table retains all annotation categories.
Its `analysis_status` field reports the cell-count threshold. Actual geometry
uses only the five explicitly named compartments above; communication uses the
four listed sender compartments and the fibroblast/stromal receiver. Counts for
ambiguous or low-quality annotations do not make those cells participants in the
inferred interactions.

CellPhoneDB's simple-analysis means require an independent subunit check: the
current upstream code can return positive means even where the expression
fraction threshold is not met. The workflow does not use separately scaled
`interaction_scores` to compare mice, and does not interpret cell-label
specificity as a condition test.

## Reproduce

Use Python 3.12 and check out the reviewed scGeo feature source alongside this
repository. The library remains installable without CellPhoneDB. The following
optional dependencies are needed only to reproduce this application; the exact
executed versions are recorded in the result provenance.

```bash
python -m pip install "scgeo @ git+https://github.com/liuifrec/scgeo.git@69fbbd47e53b8171cba6255a9c67f2c123edd11a"
python -m pip install -r environment/gse211713_communication_requirements.txt

python scripts/gse211713_communication_data.py --stage all \
  --data-dir /path/outside/repository/gse211713_communication --workers 2

python scripts/execute_gse211713_communication.py \
  --data-dir /path/outside/repository/gse211713_communication \
  --output-dir /path/outside/repository/communication_results \
  --executed-notebook /path/outside/repository/communication_results/executed.ipynb
```

Preparation downloads approximately 464 MB of official compressed processed
MEX files, validates expected file sizes and records SHA256. Raw/processed
matrices, full orthology sources and per-cell outputs remain outside git.
Intermediate stages can be inspected independently with `--stage`; the
prespecified sample configuration must match an existing output directory.
The first communication run downloads the pinned official CellPhoneDB v5.0.0
database if it is missing. Its SHA256 is checked on every run; a mismatched
existing file fails without replacement. This is separate from the mouse RNA
and Ensembl orthology downloads.

The notebook runner uses the current Python interpreter and a temporary kernel
specification. In environments that prohibit local kernel sockets, add
`--engine inprocess` to execute the same cells through IPython with captured
HTML, images, streams and errors. The checked-in execution records this
in-process engine. Both modes retain a partial notebook on failure and return
a nonzero status; execution receipts distinguish running, failed and completed
runs. Source hashes bind the executed notebook and scripts to the results.

### Replaying the archived orthology exactly

The default `--stage all` records a fresh BioMart retrieval from an unversioned
endpoint. A later Ensembl release can change that mapping. The published result
includes the exact strict mapping and all exclusions used in this execution.
To replay those mapping bytes, use a new external data directory, run preparation
without the `orthology` stage, and restore the archived files before running the
notebook:

```bash
for stage in check download assemble qc doublet prepare; do
  python scripts/gse211713_communication_data.py --stage "$stage" \
    --data-dir /path/outside/repository/gse211713_communication --workers 2
done

python - <<'PY'
from pathlib import Path
import gzip, hashlib, json, shutil
source = Path("notebooks/applications/results/gse211713/communication/preparation_provenance/orthology")
target = Path("/path/outside/repository/gse211713_communication/orthology")
target.mkdir(parents=True, exist_ok=True)
for name in ("strict_mouse_human.csv", "orthology_audit.csv"):
    with gzip.open(source / (name + ".gz"), "rb") as src, (target / name).open("wb") as dst:
        shutil.copyfileobj(src, dst)
for name in ("orthology_report.json", "retrieval.json", "query.xml"):
    shutil.copyfile(source / name, target / name)
report = json.loads((target / "orthology_report.json").read_text())
assert hashlib.sha256((target / "strict_mouse_human.csv").read_bytes()).hexdigest() == report["strict_mapping_sha256"]
PY
```

Then use the notebook command above. Calling `--stage orthology` or `--stage all`
after this restoration requests a new BioMart retrieval; treat that as a new
mapping analysis and retain its new provenance.

## Outputs and display selection

The complete output includes sample rosters, zero-inclusive population and
refined-state composition, state effects, sample centers, sensitivity results,
program membership/values/contributions, gene contributions, affine mapping
residuals, native CellPhoneDB outputs, imported interactions, component-level
coverage, all candidate condition summaries, explicit link tables, the integrated
evidence table, run provenance and hashes. The integrated table retains both
individual mouse values and explicitly prefixed communication/program contrast
estimates, coverage, bootstrap intervals and leave-one-mouse-out consistency.

The communication figure displays at most eight candidates with support in all
nine mice, ordered by absolute descriptive mean change. This is an exploratory
display selection; it is not a significance criterion or independent validation.
Bootstrap intervals are descriptive and unadjusted for candidate selection or
multiple comparisons.
The complete candidate universe and exclusions remain available in the output.
The public result snapshot includes the complete aggregate candidate and
integrated tables with lossless compression, selected figures, the executed
notebook and provenance. It excludes per-cell matrices and native per-cell
CellPhoneDB inputs. Create or verify the snapshot with
`scripts/snapshot_gse211713_communication.py`; its validation checks file hashes,
the successful execution receipt and the exact application source hashes.

## Material limits

Control-specific age/time alignment and technical batch covariates are not
recoverable from the deposited metadata. The late group combines two months;
no within-mouse trajectories or paired effects are inferred. Whole-lung
capture and dissociation bias affect cell proportions. Filtered matrices do
not include the empty droplets needed to reproduce the original ambient-RNA
correction. Broad compartments can change through subtype composition.

The same RNA contributes to annotations, programs and geometry. A supplied
program is interpretation of these observations, not independent biological
validation. Human interaction and orthology priors introduce species-transfer
assumptions. Neither expression compatibility nor database receptor–TF links
establish ligand secretion, receptor activation, physical contact or causality.
A small negative or unsupported result is retained rather than converted into
a mechanistic claim.

The post-hoc specificity diagnostic was motivated by prominent Scgb1a1, Sftpc,
Igkc, Lyz2 and Cd74 transcripts in the receiver contribution table. These signals
remain in the original high-confidence subset. Confidence is based on the same
stromal markers and cluster-level margin, so this subset is not an independent
purity check. Cross-lineage expression alone cannot establish contamination,
and Cd74 can be expressed outside immune cells. The diagnostic retains the
observed sensitivity of program estimates and leaves ambient confounding
explicitly unresolved.

## Sources

- Curras-Alonso et al. [An interactive murine single-cell atlas of the lung responses to radiation injury](https://doi.org/10.1038/s41467-023-38134-z). Nature Communications 14, 2445 (2023).
- [GSE211713](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211713), official processed matrices and sample metadata.
- [CellPhoneDB documentation](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html) and [v5.0.0 database](https://github.com/ventolab/cellphonedb-data/tree/v5.0.0).
- [Ensembl homology types](https://www.ensembl.org/info/genome/compara/homology_types.html); raw BioMart query, release metadata and checksum are recorded with each preparation.
