<img align="right" width="150" src="https://raw.githubusercontent.com/liuifrec/scgeo/111f46d13e79c8cf828458245d438081d7d69fc9/docs/assets/ScGeo_logo.png" alt="ScGeo compass and branching cells">

# ScGeo workflows

**Trace a cell-state shift from figure to data.** Explore public single-cell studies, check the numbers behind a plot or run a tutorial with a known input. Read the results on GitHub without installing ScGeo or downloading expression matrices.

**[Start here](docs/START_HERE.md) · [Figures](notebooks/applications/results/README.md) · [Tutorials](notebooks/tutorials/v0.2.0/README.md) · [Package](https://github.com/liuifrec/scgeo) · [Paper](https://doi.org/10.1093/bioadv/vbag266)**

## Can a gene increase in expression and still oppose a shift?

In mouse lung (GSE211713), *Col3a1* expression was higher in all three fibroblast groups early after 17 Gy than in controls. Its signed contribution was **−0.0187** in Col14a1-like cells and **+0.0588** in myofibroblasts. The calculation multiplies the expression change by the gene’s loading on each group’s shift axis.

![Positive Col3a1 expression differences in three fibroblast groups. Signed contributions are negative in Col13a1-like and Col14a1-like cells and positive in myofibroblasts.](notebooks/applications/results/gse211713/figures/03_col3a1.svg)

*Five control and four irradiated mice contributed to this comparison. The intervals hold each fitted axis fixed. The interval for Col13a1-like cells includes zero. These contributions describe the observed shifts and cannot establish causality.*

[Full-size figure](notebooks/applications/results/gse211713/figures/03_col3a1.svg) · [Inspect the values](notebooks/applications/results/gse211713/selected_results.json) · [Open the notebook](notebooks/applications/results/gse211713/GSE211713_fibroblast_results.ipynb) · [See the full analysis](notebooks/applications/v0.2.0/07_gse211713_shift_explanations.ipynb)

## Find your starting point

| I want to… | Start with |
| --- | --- |
| Read a result and check the underlying numbers | [Public galleries](notebooks/applications/results/README.md) with 41 native ScGeo plots and 11 summary figures |
| Analyze my own AnnData object | [Install ScGeo 0.2.1](https://github.com/liuifrec/scgeo/blob/main/docs/INSTALLATION.md) and [make a state report](https://github.com/liuifrec/scgeo/blob/main/docs/QUICKSTART.md) |
| Learn with simulated data | [Illustrated simulation design](docs/SIMULATION_DESIGN.md) and [12 tutorials](notebooks/tutorials/v0.2.0/README.md) |
| Redraw a plot or run a full application | [Plotting guide](docs/PLOTTING_WORKFLOWS.md) and [application notebooks](notebooks/applications/v0.2.0/README.md) |
| Check a claim in the paper | [Published results](docs/RESULTS_OVERVIEW.md), [workflow catalog](docs/DATASET_MAP.md) and [reproduction guide](docs/REPRODUCIBILITY_GUIDE.md) |

## Analyses included

| Study | Scientific question | Study design |
| --- | --- | --- |
| [Mouse hematopoietic recovery](notebooks/applications/results/gse280305/README.md) · GSE280305 | Which shifts from day 8 to day 21 persist across representations? | One library per time point. Day 8 is already post-irradiation. |
| [Human stem and progenitor cells](notebooks/applications/results/gse249479/README.md) · GSE249479 | Do the TNF and LPS responses point in the same direction? | Pooled comparison of 34,432 cells. Biological replicate IDs were unavailable. |
| [Mouse lung](notebooks/applications/results/gse211713/README.md) · GSE211713 | Which genes contribute to early and late responses? | Five control, four early and four late mice in the primary contrasts. The [original study workflow](notebooks/public_validation/gse211713/README.md) covers 20 libraries. |
| [Pancreatic development](notebooks/public_validation/pancreas/README.md) | Where do geometry and fitted dynamics agree? | Descriptive comparison using scVelo and CellRank outputs. |
| [Synthetic benchmarks](notebooks/benchmarks/README.md) | When do the estimators recover a known effect? | Separate calibration and held-out simulations. |

## Regulatory programs and candidate communication

**How consistent is a response across donors?** Each line below connects control and IFN-β samples from the same donor (GSE96583). Across eight donors, the mean paired shift was larger in CD14+ monocytes than in CD4 T cells.

![Paired centers for eight donors in CD14-positive monocytes and CD4 T cells. Blue points are controls and red points are stimulated samples.](notebooks/applications/regulatory_communication/gse96583/review_closeout_v3/figures/state_geometry.svg)

*The panels show two PCs with different axis limits. The lengths of the mean paired vectors, 22.44 and 10.24, use all 30 PCs. Each condition had its own sequencing pool, so stimulus and pool effects cannot be separated.*

[Full-size figure](notebooks/applications/regulatory_communication/gse96583/review_closeout_v3/figures/state_geometry.svg) · [Paired estimates](notebooks/applications/regulatory_communication/gse96583/review_closeout_v3/figures/state_geometry_effects_30pc.csv) · [Eight-donor notebook](notebooks/applications/regulatory_communication/gse96583/review_closeout_v3/application.executed.ipynb) · [Nine-mouse notebook](notebooks/applications/results/gse211713/communication_closeout_v3/application.executed.ipynb)

These later applications use the [development source](https://github.com/liuifrec/scgeo/blob/main/docs/COMMUNICATION.md). The analysis keeps donor IDs separate from sender and receiver cell populations and from ligand and receptor identities. In the human study, [50 of 23,600 candidate contrasts](notebooks/applications/regulatory_communication/gse96583/review_closeout_v3/integration_validation.json) met coverage criteria. None had an eligible CellSign link to the selected STAT1 or NFKB1 programs.

## Learn the method with known answers

Start with [input coverage](notebooks/tutorials/v0.2.0/00_input_contract.ipynb), then [estimate a shift](notebooks/tutorials/v0.2.0/01_robust_shift_report.ipynb). The tutorials pin **ScGeo 0.2.0**. Lessons 00–10 generate their own data. Lesson 11 optionally reads local PBMC or pancreas data.

From a checkout, in a fresh Python 3.12 environment, validate the tutorial sources before running the [first two lessons](docs/START_HERE.md#learn-the-released-020-api).

```bash
python -m pip install -r environment/scgeo_v020_tutorials.txt
python scripts/execute_scgeo_v020_tutorials.py --validate-only
```

## Current use and paper reproduction

Each gallery records the source and inputs used for its figures. The [viewer notebooks](notebooks/applications/results/README.md) read saved results. Recomputing them requires the matching data and environment.

For the paper, start with ScGeo [`9a0ed16`](https://github.com/liuifrec/scgeo/tree/9a0ed16cbaa57f935f9c9bc87d1643a25b51012c) and workflows [`958a0ad`](https://github.com/liuifrec/scgeo-notebooks/tree/958a0ada568c53e78864ede022c050830cb55a36). Check [input hashes and local paths](docs/REPRODUCIBILITY_GUIDE.md) before running the [manuscript notebooks](notebooks/manuscript/README.md).

## Cite ScGeo

Liu Y-C, Yoshida K. [ScGeo reveals non-canonical trajectories beyond RNA velocity in radiation-induced hematopoietic recovery](https://doi.org/10.1093/bioadv/vbag266). *Bioinformatics Advances* **6**(1), vbag266 (2026).

[BibTeX](CITATION.bib) · [RIS](CITATION.ris) · [CITATION.cff](CITATION.cff) · [Methods guide](docs/PUBLICATION_GUIDE.md) · [Report an issue](https://github.com/liuifrec/scgeo-notebooks/issues) · [MIT license](LICENSE)
