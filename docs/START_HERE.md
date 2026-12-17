# Start here

[Repository home](../README.md) · [Public results](../notebooks/applications/results/README.md) · [Workflow catalog](DATASET_MAP.md) · [Paper results](RESULTS_OVERVIEW.md) · [Cite and reuse](PUBLICATION_GUIDE.md)

## Read a figure before running code

**How similar are the shifts associated with TNF and LPS?**
In the [activated hematopoietic stem cell panel](../notebooks/applications/results/gse249479/figures/02_direction.svg),
the shifts from the PBS reference measure 2.67 units for TNF and 2.83 for
LPS. The angle between the two shifts is 58.8°.
The arrows summarize pooled cell groups in a shared coordinate system.
Biological replicate IDs were unavailable.

Use the [results notebook](../notebooks/applications/results/gse249479/GSE249479_inflammation_results.ipynb)
to check the numbers against the stored data. The [public galleries](../notebooks/applications/results/README.md)
also cover mouse lung, hematopoietic recovery and two studies of
[candidate cell communication](../notebooks/applications/results/README.md#regulatory-programs-and-candidate-communication).
You can browse the figures on GitHub without installing ScGeo.

## Use ScGeo on your own data

The [installation guide](https://github.com/liuifrec/scgeo/blob/main/docs/INSTALLATION.md)
and [package quick start](https://github.com/liuifrec/scgeo/blob/main/docs/QUICKSTART.md)
work independently of this repository. Before running a contrast, identify
the reference condition, the independent biological samples and any pairing.
Check how many samples contribute to each cell state. Choose a quantitative
representation shared across conditions and reserve UMAP for display.
The [analysis guide](https://github.com/liuifrec/scgeo/blob/main/docs/ANALYSIS_LAYERS.md)
explains how to interpret displacement, uncertainty and representation sensitivity.

## Learn the released 0.2.0 API

The [tutorial series](../notebooks/tutorials/v0.2.0/README.md) pins ScGeo 0.2.0.
Lessons 00–10 use [simulated inputs](SIMULATION_DESIGN.md) and run independently.
Lesson 11 optionally renders local public data with verified checksums.

With Git and Python 3.12 on Linux or macOS, run the first two lessons in a
separate environment. The [setup guide](../notebooks/tutorials/v0.2.0/README.md#install-in-a-separate-environment)
also covers Windows and JupyterLab.

```bash
git clone https://github.com/liuifrec/scgeo-notebooks.git
cd scgeo-notebooks
python3.12 -m venv .venv-tutorials
source .venv-tutorials/bin/activate
python -m pip install -r environment/scgeo_v020_tutorials.txt
python -m pip check
python -m ipykernel install --sys-prefix --name scgeo-v020-tutorial --display-name "ScGeo 0.2.0 tutorials"
python scripts/execute_scgeo_v020_tutorials.py --lesson 00 01 --kernel scgeo-v020-tutorial
```

Open the executed copies under `results/scgeo_v020_tutorials/`. Compare the
[input coverage](../notebooks/tutorials/v0.2.0/00_input_contract.ipynb) with the
[sample centers](../notebooks/tutorials/v0.2.0/01_robust_shift_report.ipynb).
Then try [signed gene contributions](../notebooks/tutorials/v0.2.0/08_shift_explanations.ipynb)
or [sparse reference states](../notebooks/tutorials/v0.2.0/09_sparse_states.ipynb).

<a name="try-a-small-report-example"></a>

## Try the earlier conceptual report example

The [synthetic report](../notebooks/tutorials/01_quickstart_perturbation_report.ipynb)
uses NumPy, pandas and Matplotlib to demonstrate state ranking and sample
resampling. Run it from the repository root in the tutorial environment above.

```bash
python scripts/execute_revision_notebooks.py \
  --notebook notebooks/tutorials/01_quickstart_perturbation_report.ipynb \
  --kernel scgeo-v020-tutorial --output-dir results/tutorial_quickstart --keep-executed
```

The runner saves the figure, source CSV, alt text, metadata and an executed
copy under `results/tutorial_quickstart/`. The [source notebook stays unchanged](THIN_NOTEBOOK_ARCHITECTURE.md).

## Redraw existing result tables

Use the [plotting guide](PLOTTING_WORKFLOWS.md) for the CSV renderer introduced
after ScGeo 0.1.0. The [public application guide](../notebooks/applications/v0.2.0/README.md)
lists the local inputs and source versions for regenerating the native figures.

## Read the published evidence

The [paper results guide](RESULTS_OVERVIEW.md) connects claims to datasets,
evidence ledgers and figure sources. The [workflow catalog](DATASET_MAP.md)
separates the paper analyses from later applications of the same datasets.

## Reproduce a dataset or rebuild a figure

1. Find the dataset and its first notebook in the [workflow catalog](DATASET_MAP.md#workflow-entry-points).
2. Match both repository revisions, inputs, checksums and environments using the [reproducibility guide](REPRODUCIBILITY_GUIDE.md). Some stages require external files or workstation paths.
3. Run the numbered stages in order. Check each execution report and the numerical source tables before assembling a figure.

## Cite or adapt a workflow

Use the [citation and reuse guide](PUBLICATION_GUIDE.md) for citation files and
Methods reporting. Record the dataset, both commits and any changes to the
sample design, preprocessing or parameter settings.
