# GSE211713: geometry, receiver programs and candidate communication

**Completed 15 December 2026.** This is a new, executed nine-mouse application:
five controls and four independent mice sampled 4–5 months after 17 Gy. It
connects observed RNA geometry, supplied programs and candidate incoming
interactions while retaining biological-sample support and missingness.

The application shows an observed displacement of the broad fibroblast/stromal
compartment and several expression-supported communication candidates. The two
prespecified receiver marker programs do **not** show a clear average change in
the primary analysis. Cross-lineage RNA in the receiver remains an unresolved
specificity concern. These findings support an inspectable application and
candidate hypotheses; they do not establish a ligand–receptor–program mechanism.

## Review entry points

- [Executed notebook with six completed code cells](01_gse211713_regulatory_communication.executed.ipynb)
- [Reproduction instructions and source notebook](../../../regulatory_communication/README.md)
- [Analysis summary](analysis_summary.json) and [successful execution receipt](execution_receipt.json)
- [Complete integrated evidence table](integrated_evidence.csv.gz)
- [Displayed candidates and uncertainty](displayed_candidates.csv)
- [Displayed candidates joined to sample/program/geometry evidence](displayed_integrated_evidence.csv.gz)
- [Snapshot manifest and file hashes](snapshot_manifest.json)

The scGeo API source used here is commit
`69fbbd47e53b8171cba6255a9c67f2c123edd11a`, reviewed in
[scgeo PR #32](https://github.com/liuifrec/scgeo/pull/32). The installed package
version remains `0.2.1`; these new APIs are unreleased feature-source additions,
so the version string alone does not identify this execution. The analysis
summary records the commit and every installed scGeo Python source hash.

## Dataset and scope

| Item | Executed definition |
| --- | --- |
| Data | Public whole-lung measured RNA, GSE211713 |
| Control mice | GSM6499593–GSM6499597, five independent samples |
| Late 17 Gy mice | GSM6499609–GSM6499612, two at month 4 and two at month 5 |
| Retained data | 57,618 cells; full deposited universe of 31,053 genes |
| Primary receiver | 3,207 fibroblast/stromal cells: 2,015 control and 1,192 late |
| Candidate senders | Epithelial, endothelial, myeloid and lymphoid compartments |
| Population coverage | At least 30 cells per included population in every mouse; receiver minimum 161 |
| Geometry | Fresh 30-PC affine map, 3,500 condition-blind HVGs, equal mouse weights |
| Expression scale | log1p(10,000 × count / total counts over the full deposited gene universe) |
| Communication | CellPhoneDB 5.0.1 simple analysis, database v5.0.0, separately per mouse |
| Species handling | Strict confident one-to-one mouse-to-human orthology, with exclusions retained |
| Sample comparison | Unpaired, cross-sectional; five controls versus four late mice |

The [analysis specification](preparation_provenance/analysis_specification.json)
was recorded before the full analysis. Source-qualified sample/cell IDs are
preserved. The original publication already examined communication with
CellChat; this application contributes scGeo integration, provenance and
coverage accounting rather than a claim of first communication analysis of
these data. See [Curras-Alonso et al., Nature Communications 2023](https://doi.org/10.1038/s41467-023-38134-z).

This analysis uses new QC, marker-inferred annotations and a fresh PCA. It is
separate from the historical 20-mouse manuscript results in the parent folder.
Control-specific age/time alignment and sample-specific technical batch
covariates were not recoverable from the deposited metadata.

## 1. Observed state geometry

![Sample centers and state displacement](figures/state_geometry.png)

| State | Displacement norm in 30 PCs | Conditional 95% bootstrap range |
| --- | ---: | ---: |
| Epithelial | 10.164 | 6.423–13.469 |
| Endothelial | 6.698 | 5.968–7.784 |
| Fibroblast/stromal | 5.458 | 4.517–7.604 |
| Myeloid | 5.010 | 4.096–6.645 |
| Lymphoid | 2.748 | 2.003–4.049 |

Each point in the left panel is a mouse center. The first two PCs are displayed;
the right panel measures displacement in all 30 PCs. These are observed
displacement magnitudes with 500 mouse-bootstrap draws conditional on the
fitted representation and annotation. A positive norm or its bootstrap range
is not a formal null test of a condition effect.

[State effects](state_effects.csv), [sample centers](sample_centers.csv),
[10/20/30-PC and center-estimator sensitivity](representation_estimator_sensitivity.csv),
[population coverage](population_coverage.csv) and
[refined composition](refined_composition.csv) are retained.
The coverage table includes unresolved/low-quality annotations for transparency;
its `analysis_status` reports the count threshold. Actual inference uses only
the explicitly defined compartments, not every count-eligible label.

The [affine mapping audit](mapping_audit.json) passed with maximum coordinate
residual `9.57e-7` after the existing scGeo float32 coordinate conversion.
Gene contributions reconstruct the receiver displacement with error `1.52e-8`.
See [molecular accounting](molecular_accounting_summary.csv) and
[all gene contributions](gene_contributions.csv.gz).

## 2. Prespecified receiver programs

![Individual-mouse receiver program values](figures/receiver_programs.png)

| Supplied program | Late minus control expression | 95% mouse-bootstrap range |
| --- | ---: | ---: |
| Stromal matrix markers, seven genes | +0.0293 | −0.1721 to +0.2347 |
| Myofibroblast markers, five genes | −0.0666 | −0.2104 to +0.1007 |

The quantity is each mouse's mean member-gene log1p(CP10k), averaged equally
between mice. Both primary intervals include zero. Their signed geometric
contributions are also small: −0.00393 and +0.00968, respectively. The measured
state displacement is therefore not explained by a clear mean shift of these
two supplied programs.

The programs reuse the original annotation marker definitions. They are not
inferred TF activities, fitted networks, or independent validation. All 12
requested genes were measured and uniquely mapped. The full
[membership audit](program_membership.csv), [sample values](sample_programs.csv),
[condition summaries](program_contrasts.csv) and
[geometric contributions](program_contributions.csv) are included.

## 3. Candidate incoming interactions

The complete universe contains **1,475 directional protein–protein database
interactions × four sender compartments × nine mice = 53,100 sample rows**.
Every planned row is retained. The 5,900 sender–interaction contrasts comprise:

- **1,306** sample estimates passing population, orthology, complete-component
  and RNA-detection checks; **51,794** unsupported estimates remain unavailable.
- **99** contrasts with at least three supported mice in each condition.
- **70** contrasts with all five controls and all four late mice supported.
- **Eight** displayed candidates, selected from those 70 by absolute descriptive
  mean change, using the prespecified display rule.

![Incoming candidates in each independent mouse](figures/communication_candidates.png)

| Sender → fibroblast/stromal | Database interaction | Late minus control | 95% bootstrap range |
| --- | --- | ---: | ---: |
| Myeloid | SPP1–integrin α9β1 | +0.930 | +0.460 to +1.400 |
| Epithelial | SFTPD–ADGRE5 | −0.658 | −0.887 to −0.410 |
| Endothelial | CD93–IFNGR1 | −0.471 | −0.558 to −0.407 |
| Endothelial | APP–CD74 | +0.398 | +0.325 to +0.456 |
| Myeloid | APP–CD74 | +0.260 | +0.156 to +0.374 |
| Epithelial | GAS6–AXL | −0.254 | −0.354 to −0.156 |
| Epithelial | APP–SORL1 | −0.249 | −0.316 to −0.187 |
| Endothelial | EDN1–EDNRA | −0.207 | −0.254 to −0.160 |

Names are human database labels applied through explicit orthology to measured
mouse RNA. All eight displayed candidates have complete component support in
all nine mice and retain the difference's direction in all nine leave-one-mouse-out
checks. Each required component must be mapped unambiguously and detected in
**strictly more than 10%** of its corresponding population. Native means were
independently recomputed from measured components; the maximum supported-mean
discrepancy was `1.49e-6`, consistent with upstream numerical precision.

These are candidate expression differences, not measured signaling strengths.
The 2,000-draw intervals are descriptive and unadjusted for exploratory
selection or multiple comparisons. No condition p-values, cell-label
permutation p-values or separately scaled interaction scores were calculated.
The [CellPhoneDB methods documentation](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html)
distinguishes expression means from cell-type-specificity permutation tests.

Inspect [every candidate sample row](communication_candidate_samples.csv.gz),
[all condition summaries](communication_condition_contrasts.csv.gz),
[the interaction universe](cellphonedb/directional_protein_interaction_universe.csv.gz),
[protein/orthology exclusions](cellphonedb/protein_orthology_mapping_audit.csv) and
[native run provenance](cellphonedb/run_provenance.json).

## 4. Receiver specificity is an unresolved biological limitation

The receiver contribution table contains conspicuous Scgb1a1, Sftpc, Igkc,
Lyz2 and Cd74 signals alongside stromal markers. This prompted a clearly
labeled **post-hoc** diagnostic, keeping the original labels and PCA.

The original high-confidence subset retains 2,714 cells and all nine mice.
Its displacement remains 5.315 (conditional range 4.506–7.173), but substantial
cross-lineage RNA persists. For example, equal-mouse Scgb1a1 detection fractions
in that subset are approximately 99.5% in controls and 91.7% late; Igkc is
approximately 16.9% and 67.1%. The marker evidence supports a stromal label,
while these other transcripts raise an unresolved ambient-RNA/specificity
concern. Expression alone cannot distinguish all possible sources, and Cd74
can be expressed by nonimmune cells.

The high-confidence matrix-program difference is +0.145 (range +0.004 to +0.285),
whereas the myofibroblast-program difference is +0.020 (−0.150 to +0.191).
Confidence itself uses stromal-marker detection, so this selection-sensitive
result does not replace the primary interval crossing zero or provide
independent confirmation. The deposited filtered matrices lack the empty
droplets needed to reproduce the original ambient-RNA correction.

The [specificity audit](receiver_specificity_audit.json) and its eight source
tables preserve the diagnostic selection, coverage, marker values and results.
The primary analysis and communication selection were not changed after this
review. Ambient-aware validation and finer receiver annotation are needed
before interpreting a candidate as a specific endogenous stromal response.

## 5. Integrated evidence and reproducibility

The complete integrated table contains **106,200 rows**: every sample-level
candidate joined to each of the two explicit receiver-program links. Its
[join audit](evidence_join_audit.json) confirms that no sample interaction was
lost and that only these declared links expanded the rows.

| Evidence fields | Meaning |
| --- | --- |
| `source_id`, `sample_id`, `condition`, `contrast_id` | Qualified biological identities and explicit unpaired contrast |
| `geometry_*` | Receiver state effect, sample/cell coverage, representation and conditional uncertainty |
| `program_*` | Individual-mouse supplied-program expression and its evidence source |
| `communication_contrast_*` | Supported mouse counts, descriptive differences, intervals and leave-one-out consistency |
| `program_contrast_*` | Separate mouse-level program summaries and uncertainty |
| `ligand_*`, `receptor_*`, `required_subunit_status` | Complete molecular components and direct measured-RNA support |
| `link_evidence_status` | Explicit co-occurrence in the same receiver/contrast; no receptor-to-program mechanism inferred |
| `receiver_tf_prior_*` | Database prior only; TF activity was not measured |

The execution receipt binds all six completed code cells, embedded figures and
scientific source hashes. Execution used in-process IPython because local
kernel sockets were unavailable; the same notebook also supports a standard
Jupyter kernel. The 80-file aggregate snapshot retains all candidate and
integrated rows, losslessly compressing large tables. It omits raw matrices,
per-cell annotations and native per-cell inputs, which the documented workflow
recreates outside git. Full native-output hashes remain in
[the run checksum manifest](complete_run_checksums.json).

From the repository root, verify the saved evidence with:

```bash
python scripts/snapshot_gse211713_communication.py --validate-only \
  --destination notebooks/applications/results/gse211713/communication
```

The [source application guide](../../../regulatory_communication/README.md)
documents preparation, the pinned database download/checksum, installation,
full notebook execution and scientific limits. This snapshot makes the
positive, negative and unsupported evidence available together for review.
