# Workflow catalog and dataset map

[Start here](START_HERE.md) · [Public results](../notebooks/applications/results/README.md) · [Paper results](RESULTS_OVERVIEW.md) · [Reproducibility](REPRODUCIBILITY_GUIDE.md) · [Cite and reuse](PUBLICATION_GUIDE.md)

## Workflow entry points

Choose the **analysis** as well as the accession. For example, GSE211713
appears in a 20-library validation study, a molecular analysis of three
groups totaling 13 mice and a separate nine-mouse communication analysis.

### Tutorials and public applications

| Question | Where to start | Design and inputs |
|---|---|---|
| How does sample coverage affect a shift estimate? | [ScGeo 0.2.0 lessons](../notebooks/tutorials/v0.2.0/README.md) · [Simulation design](SIMULATION_DESIGN.md) | Eleven synthetic lessons and one optional public-data lesson |
| What goes into a report? | [Small synthetic report](../notebooks/tutorials/01_quickstart_perturbation_report.ipynb) | Generated samples, resampling, figure and source table |
| Which shifts persist across representations? | [Native galleries](../notebooks/applications/results/README.md) · [Plotting workflows](../notebooks/applications/v0.2.0/README.md) | GSE249479, GSE211713 and GSE280305. Browsing uses stored figures. Regeneration requires the original inputs. |
| How do genes contribute to displacement? | [HSPC inflammation](../notebooks/applications/v0.2.0/06_gse249479_shift_explanations.ipynb) · [Mouse lung](../notebooks/applications/v0.2.0/07_gse211713_shift_explanations.ipynb) | Signed contributions in the original linear basis. The [mapping guide](../notebooks/applications/v0.2.0/MOLECULAR_SHIFTS.md) explains how normalization differs between datasets. |
| Which candidate interactions have paired donor coverage? | GSE96583 · [Source](../notebooks/applications/regulatory_communication/gse96583/application.ipynb) · [Executed notebook](../notebooks/applications/regulatory_communication/gse96583/review_closeout_v3/application.executed.ipynb) | Eight donors contributed control and IFN-β aliquots. Sequencing pool and condition are confounded. |
| Which candidates have support across independent mice? | GSE211713 · [Source](../notebooks/applications/regulatory_communication/01_gse211713_regulatory_communication.ipynb) · [Executed notebook](../notebooks/applications/results/gse211713/communication_closeout_v3/application.executed.ipynb) | Five controls and four late 17 Gy mice. The independent reanalysis uses a new cell preparation and annotation. |

### Frozen paper workflows

| Study | Guide and first stage | What the evidence measures |
|---|---|---|
| GSE280305 · mouse hematopoietic recovery | [Manuscript guide](../notebooks/manuscript/README.md) · [Preparation](../notebooks/data_prep/01_gse280305_paths.ipynb) | Reference annotation, displacement and RNA velocity alignment across post-irradiation time points. Day 8 is already post-exposure. |
| Synthetic benchmarks | [Benchmark guide](../notebooks/benchmarks/README.md) · [Overview](../notebooks/benchmarks/00_manuscript_benchmark_overview.ipynb) | Estimator robustness, representation and dynamics diagnostics, and ablation by simulation job and seed |
| GSE132188 · pancreatic development | [Pancreas guide](../notebooks/public_validation/pancreas/README.md) · [Acquisition](../notebooks/public_validation/pancreas/00_acquire_and_validate.ipynb) | Descriptive agreement between geometry and related scVelo and CellRank dynamics |
| GSE249479 · human hematopoietic stem and progenitor cells (HSPCs) | [Inflammation guide](../notebooks/public_validation/gse249479/README.md) · [Design audit](../notebooks/public_validation/gse249479/00_metadata_replication_and_memory_audit.ipynb) | TNF and LPS in a xenograft model. Shift, abundance and separability are descriptive because replicate IDs are unavailable. |
| GSE211713 · mouse lung | [Radiation guide](../notebooks/public_validation/gse211713/README.md) · [Study design](../notebooks/public_validation/gse211713/00_study_design_replication_and_file_audit.ipynb) | Cross-sectional contrasts between independent mice, representation sensitivity and fibroblast subgroups |
| Manuscript figures and claims | [Finalization guide](../notebooks/revision_finalization/README.md) | Metric definitions, evidence ledgers, figure sources and reproducibility audits |

## Implementation and environments

Use each runner with its recorded inputs and kernel. A full reproduction also
requires the [frozen revisions and path settings](REPRODUCIBILITY_GUIDE.md).

| Workflow | Implementation | Environment or configuration |
|---|---|---|
| API tutorials | [Tutorial runner](../scripts/execute_scgeo_v020_tutorials.py) | [ScGeo 0.2.0 requirements](../environment/scgeo_v020_tutorials.txt) |
| Public applications | [HSPC and lung runner](../scripts/execute_scgeo_v020_applications.py) · [Recovery notebook](../notebooks/applications/v0.2.0/08_gse280305_native_visualization.ipynb) | [0.2.1 source profile](../notebooks/applications/v0.2.0/README.md#opt-in-021-visualization-profile) · [Recovery inputs](../notebooks/applications/v0.2.0/GSE280305_NATIVE_PLOTS.md) |
| GSE96583 communication | [Paired donor runner](../scripts/regulatory_communication/execute.py) | [Python 3.11 requirements](../environment/regcomm_reconciled_py311.txt) |
| GSE211713 communication | [Independent mouse runner](../scripts/execute_gse211713_communication.py) | [Python 3.12 requirements](../environment/regcomm_reconciled_py312.txt) |
| Synthetic benchmark review | [Revision runner](../scripts/execute_revision_notebooks.py) | [Benchmark configuration](../configs/manuscript_benchmark_v1.json) |
| Pancreas validation | [Runner](../scripts/execute_pancreas_validation.py) · [Shared functions](../scripts/pancreas_validation_common.py) | [Pancreas environment](../environment/pancreas_environment.yml) |
| GSE249479 validation | [Runner](../scripts/execute_gse249479_validation.py) and `gse249479_*` modules | [HSPC environment](../environment/gse249479_environment.yml) |
| GSE211713 validation | [Runner](../scripts/execute_gse211713_validation.py) and `gse211713_*` modules | [Mouse lung environment](../environment/gse211713_environment.yml) |
| Original GSE280305 | [Preparation](../notebooks/data_prep/) · [Exploration](../notebooks/exploration/) · [Manuscript](../notebooks/manuscript/README.md) | Notebook metadata and semi-manual annotation steps |

The two communication runs used [ScGeo source `f2e33b6`](https://github.com/liuifrec/scgeo/commit/f2e33b6f399cb724b92c037a794bec272b80e0b6).
Their wheel reports 0.2.1, so record the commit and wheel hash as well.
The [execution record](../RECONCILIATION_CLOSEOUT.md) documents the corrected
runs and the sensitivity of the mouse results to preprocessing. The
[replay commands](../RECONCILIATION_CLOSEOUT_COMMANDS.md#replay-from-retained-inputs)
assume access to retained inputs and native CellPhoneDB outputs.

## Data provenance and comparison design

- **Input objects.** [GSE132188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132188) uses the processed CellRank input. [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) uses the [recorded pertpy derivative](../notebooks/applications/regulatory_communication/gse96583/inputs/inputs.json). The [GSE280305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280305) gallery uses a recovered checkpoint.
- **Comparators.** Official R Augur is the principal comparator for [GSE249479](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE249479). The Python approximation tests sensitivity to implementation.
- **Batch adjustment.** The GSE249479 and [GSE211713](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211713) validation workflows omit Harmony and Scanorama because no independent technical batch qualified. In mouse lung, dose, time, irradiation status, condition and mouse identity define the biological design.
- **File names.** Historical paths retain labels such as `dataset_b`, `dataset_c` and `dataset_d` for compatibility. Use the accession and analysis name when citing a result.
