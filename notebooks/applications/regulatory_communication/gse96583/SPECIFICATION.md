# GSE96583: regulatory programs and candidate incoming signals

Specification frozen before fitting, 15 December 2026. This is a bounded public
RNA application in KUSANAGI, not activation of its other proposed workstreams.

## Selection and source audit

Selected: Kang et al., *Multiplexed droplet single-cell RNA-sequencing using
natural genetic variation*, Nature Biotechnology (2018),
[doi:10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042),
[GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583).
Use the [pertpy-maintained AnnData](https://scverse-exampledata.s3.eu-west-1.amazonaws.com/pertpy/kang_2018.h5ad)
listed in the [pertpy source](https://pertpy.scverse.org/en/1.0.3/_modules/pertpy/data/_datasets.html).
SHA256: `e6a5adac64dcdeb36eaba27db49b63e0c64bb0ed4a64c6705971506b41c39830`.
The object contains 24,673 cells and 15,706 unique gene symbols. Sparse `X`
contains nonnegative integer counts; every row total equals `nCount_RNA` exactly.
Use its supplied `cell_type`, `replicate` and `label` metadata. Supplied PCA/UMAP
lack the required expression mapping and will not be used as analysis geometry.

There are 12,315 control and 12,358 stimulated cells, eight donors in both
conditions, and eight broad populations. All 16 donor–condition strata contain
CD14+ Monocytes (minimum 126 cells) and CD4 T cells (minimum 180). Freeze those
two receiver populations, all eight populations as potential senders, and retain
the complete population roster including zero and low-cell slots. No receiver
selection is based on computed effects or communication results.

Alternatives inspected: the existing human HSPC GSE249479 workflow has no
recoverable biological-replicate IDs and does not measure a complete niche;
GSE280305 samples selected mouse hematopoietic populations; GSE211713 has
replicated whole-lung RNA but requires an additional human-orthology layer for
CellPhoneDB. GSE96583 avoids that additional mapping and has paired donor IDs.
Existing frozen application/manuscript outputs will not be changed.

## Design and limits

- Contrast: IFN-beta stimulation minus control, a paired ex vivo six-hour
  response, not longitudinal patient follow-up or pseudotime.
- Biological unit: genotype-demultiplexed donor. Each donor was split into two
  aliquots, treated separately, then pooled by condition after six hours. Thus
  there are eight paired biological donors, but condition and sequencing-pool
  effects cannot be separated. Preserve the shared condition library ID.
  Autologous physical signaling is unobserved even within a donor aliquot.
- Source-qualified cell key: dataset::donor::condition::original_barcode;
  separate donor, sample, state and pool keys. Never join by barcode alone.
- At least 20 cells per population/stratum and at least six complete donor pairs
  for a communication contrast. Report all excluded pairs and their reasons;
  available-pair summaries are conditional on that coverage. Counts of zero
  cells remain zero; expression and interaction estimates for those cells do not.
- Donor bootstraps use 2,000 paired resamples, seed 37. Intervals are descriptive,
  conditional on fixed preprocessing, annotations and representations, and not
  multiplicity-adjusted confirmatory tests. No cell-label permutation is a
  donor-condition test. Do not report a treatment p-value from CellPhoneDB.

## Geometry and regulatory interpretation

Normalize measured counts to 10,000 counts/cell and log1p; use the same gene order
throughout. Fit centered PCA50 to the 2,000 highest-variance transformed genes,
without using condition labels for selection. Store full-universe loadings with
zero weights for unselected genes. Use PCA30 as the primary representation;
PCA50 and a separately fitted PCA30 excluding the selected regulon targets are
sensitivity views. These are related representations, not independent evidence.

Reuse `tl.robust_shift(center='mean', sample_key=donor, n_boot=0)` for the
equal-donor effect and exact stored centers; it currently has no paired-bootstrap
option. Compute paired uncertainty from those stored donor centers in this
application, rather than interpreting its independent-group bootstrap as paired.
Reuse `representation_stability(n_boot=0)`, local geometry diagnostics, state
reports and PlotResult exports. Composition is the observed sample/state count
and fraction, with paired donor differences kept separate from within-state RNA.

Reuse `tl.explain_shift(paired=True)` with the actual transformed matrix and
loadings. Contributions must reconstruct the original effect within its mapping
tolerance. Prior: human [DoRothEA](https://github.com/saezlab/dorothea), confidence
A/B, STAT1 and NFKB1 only. Preserve signed edges, resource file checksum and
confidence; exclude contradictory duplicate signs explicitly. Report measured
target coverage, signed mean target-expression changes and conditional geometric
contributions. These are supplied-prior interpretations, not inferred TF activity,
network rewiring, causal drivers or independent validation of the geometry.
COMET is an external candidate with distinct input/output semantics; it is not
run or claimed as part of this measured-RNA application.

## Communication and integration

Execute unmodified **CellPhoneDB 5.0.1, method 1 (non-statistical means)** separately
for each donor–condition stratum with database **5.0.0**, log1p(CP10k), threshold
0.1 and fixed precision. This execution belongs to the optional application
environment; the scGeo interface imports external result tables without a
CellPhoneDB dependency or an execution wrapper. Means are expression-based
scores, not calibrated signaling strength. Retain the original wide means and
deconvoluted files, complete database complex membership, per-component detection
fractions, population counts and score/method/database provenance.

Use protein ligand/receptor interactions with documented direction. Non-protein
ligand proxies and ambiguous direction are not reinterpreted as measured ligand
RNA. Missing interactions or required components stay unavailable; below-threshold
support is distinct from a measured zero. Use the complete database catalog to
retain rows removed upstream by expression filtering.

Keep geometry, regulatory evidence and communication as separate tables. Join
their summaries by exact dataset, receiver state and contrast. CellSign receptor–TF
links in the same database provide optional prior bridges, with original source
fields retained. Co-occurrence in a receiver state alone is labelled as such,
not as a demonstrated receptor-to-program mechanism. Rank displayed candidates
by complete-pair coverage, then mean stimulated score and stable interaction ID;
export the full eligible and unavailable tables. Do not select by significance.

The exogenous IFN-beta treatment must not be assigned to an endogenous sender.
Explicitly retain IFNB1/IFN-receptor candidates and their measured-RNA support,
including absence. Cell-level RNA compatibility and curated priors do not prove
secretion, receptor activation, physical proximity or causality. No in-house
ATAC, RERF, CyTOF, spatial, repertoire or circRNA data are used.

## Deliverables and acceptance

Output-free source notebook, separately executed notebook, runnable scripts,
locked inputs/environment capture, audited source tables and three to five
PlotResult figures. Require valid qualified joins; complete missingness and
coverage labels; paired donor resampling; successful affine accounting;
regression tests for complexes, orientation, sample/pool context and incompatible
joins; and a report distinguishing observed, supplied-prior and model-derived
evidence. Negative or unavailable communication support is a valid outcome.

## Source-audit correction, 15 December 2026

After the initial fit, the original Methods were retrieved from the
[CDC-hosted author manuscript, page 9](https://stacks.cdc.gov/view/cdc/79371/cdc_79371_DS1.pdf).
They establish treatment **before** pooling. The first specification commit
incorrectly described treatment after pooling. The design paragraph above and
all generated provenance were corrected; dataset selection, donor pairing,
receiver selection, preprocessing, thresholds and estimators did not change.
The observed AnnData labels identify eight biological donors, not eight culture
replicates of one pool. A single sequencing pool per condition remains a batch
limitation. All outputs are regenerated with this corrected provenance.
