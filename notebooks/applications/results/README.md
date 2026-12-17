# Results-first public applications

[Repository home](../../../README.md) · [Start here](../../../docs/START_HERE.md) · [Workflow catalog](../../../docs/DATASET_MAP.md) · [Full applications](../v0.2.0/README.md) · [Paper results](../../../docs/RESULTS_OVERVIEW.md)

Browse the figures on GitHub without installing ScGeo or downloading the
original single-cell matrices. Start with a state shift or jump to the
[paired donor and independent mouse analyses](#regulatory-programs-and-candidate-communication).

## State shifts and molecular contributions

| Study | Figures | Results notebook |
|---|---|---|
| **GSE249479** · Human hematopoietic stem and progenitor cells (HSPCs) | [5 summary figures](gse249479/README.md) · [14 native plots](gse249479/native/README.md) | [TNF and LPS relative to PBS](gse249479/GSE249479_inflammation_results.ipynb) |
| **GSE211713** · Irradiated mouse lung | [6 summary figures](gse211713/README.md) · [16 native plots](gse211713/native/README.md) | [Fibroblast responses](gse211713/GSE211713_fibroblast_results.ipynb) |
| **GSE280305** · Mouse hematopoietic recovery | [11 native plots](gse280305/README.md) | [Post-irradiation time points](gse280305/GSE280305_native_results.ipynb) |

**How closely do TNF and LPS shifts align?** A directional cosine of 1 means
the shifts point the same way. A value of 0 means they are perpendicular.
In the [seven-state comparison](gse249479/figures/01_geometry.svg), the
cosine ranged from 0.002 in lymphoid-labeled cells to 0.518 in activated stem
cells. The [14 pooled contrasts](gse249479/selected_results.json) cover
34,432 cells without biological replicate IDs.

**How does the early response compare with the late response?** Relative
to controls, the [two shifts after 17 Gy](gse211713/figures/02_direction.svg)
were 78.4° apart in Col13a1-like fibroblasts and 38.2° apart in Col14a1-like
fibroblasts. The [27 state–contrast summaries](gse211713/selected_results.json)
use a representation fitted to 131,157 cells. Five control, four early and
four late mice form independent groups. To estimate [gene contribution intervals](gse211713/figures/03_col3a1.svg),
the analysis resamples mice while holding each fitted axis fixed.

**Which clusters are sensitive to representation choice?** In the
[day 8 to day 21 comparison](gse280305/figures/02_representation_heatmap.svg),
12 of 14 clusters met the stability criterion. The [state table](gse280305/state_report.csv)
identifies clusters 5 and 6 as unstable. The checkpoint covers 31,605 cells
and one recorded library per time point. This descriptive comparison uses
day 8, already after irradiation, as the reference.

## Regulatory programs and candidate communication

### GSE96583 · Do target expression scores change consistently across donors?

[![Paired STAT1 and NFKB1 target expression scores rise from control to IFN-β for all eight donors in CD14+ monocytes and CD4 T cells](../regulatory_communication/gse96583/review_closeout_v3/figures/regulatory_programs.svg)](../regulatory_communication/gse96583/review_closeout_v3/figures/regulatory_programs.svg)

Each line connects [two aliquots from one donor](../regulatory_communication/gse96583/review_closeout_v3/figures/regulatory_programs_samples.csv).
In **all eight donors**, both programs scored higher in IFN-β samples than
in controls in each cell population. The [program scores](../regulatory_communication/gse96583/review_closeout_v3/figures/regulatory_programs_summaries.csv)
summarize target RNA expression using signed DoRothEA weights. Transcription
factor activity was unmeasured. The panels have different vertical scales,
and each condition used its own sequencing pool. The differences can include
pool effects.

### Which interactions have enough sample coverage?

These analyses check expression of the required interaction components across
samples. Passing the coverage screen supports a descriptive comparison.
Establishing signaling or receptor activation would require additional evidence.

| Executed analysis | Biological units | Coverage results |
|---|---|---|
| [GSE96583 · IFN-β and control](../regulatory_communication/gse96583/review_closeout_v3/application.executed.ipynb) | Eight paired donors | [50 of 23,600 contrasts](../regulatory_communication/gse96583/review_closeout_v3/integration_validation.json) passed. CellSign linked none of these to the selected transcription factors. |
| [GSE211713 · late 17 Gy and control](gse211713/communication_closeout_v3/application.executed.ipynb) | Five control and four late mice, analyzed separately from the molecular gallery | [117 of 5,900 contrasts](gse211713/communication_closeout_v3/communication_condition_contrasts.csv.gz) passed. Of these, 82 had coverage in all nine mice. [View eight examples](gse211713/communication_closeout_v3/displayed_candidates.csv). |

The [execution record](../../../RECONCILIATION_CLOSEOUT.md) explains the
coverage rules and compares the independent mouse preparation with the
historical run. Both communication analyses used [ScGeo source `f2e33b6`](https://github.com/liuifrec/scgeo/commit/f2e33b6f399cb724b92c037a794bec272b80e0b6).
The [human](../regulatory_communication/gse96583/review_closeout_v3/execution_receipt.json)
and [mouse](gse211713/communication_closeout_v3/execution_receipt.json) receipts
identify the corresponding workflow revisions.

## Inspect or regenerate a figure

- **Check a summary.** Open the results notebook in its own folder in Jupyter and run all cells. The HSPC and lung summary notebooks use pandas to verify and read compact JSON snapshots. The selected molecular examples are exploratory.
- **View a native plot.** The [HSPC](gse249479/native/GSE249479_native_results.ipynb), [lung](gse211713/native/GSE211713_native_results.ipynb) and [recovery](gse280305/GSE280305_native_results.ipynb) viewers verify hashes and display the original SVGs. The galleries retain the plot metadata. Some full source tables remain outside Git.
- **Regenerate an export.** The 41 native plots used [ScGeo 0.2.1 source `683228b`](https://github.com/liuifrec/scgeo/commit/683228b1c52808d3cc5df2de5f6e104932c29328). Follow the [geometry](../v0.2.0/README.md), [molecular](../v0.2.0/MOLECULAR_SHIFTS.md) or [recovery](../v0.2.0/GSE280305_NATIVE_PLOTS.md) guide for the original inputs and software settings.
