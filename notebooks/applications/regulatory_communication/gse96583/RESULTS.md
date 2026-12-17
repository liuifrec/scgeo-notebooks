# Review of the public RNA application

> **Historical analysis.** The counts below belong to the original importer. For the corrected candidate set, see the [executed notebook](review_closeout_v3/application.executed.ipynb), [coverage counts](review_closeout_v3/integration_validation.json) and [comparison of versions](../../../../RECONCILIATION_CLOSEOUT.md).

This review accompanies the isolated regulatory-communication feature branch.
The exact executed result and machine-readable validation report are generated
by the [source notebook](application.ipynb), using the
[frozen analysis specification](SPECIFICATION.md).

## Completed execution

Executed on 15 December 2026 with ScGeo source
`6a1a84a2802c64118b9761619874d0227555096e` and application source
`97877979cf67c14e72f7ef38b144b4b3796d846e`. The output-free source notebook and
its six executed code cells match exactly. The full executed copy is
`application.executed.ipynb` in the explicit output directory, outside Git.
The [JSON validation report](review/validation_report.json) records the verified
source, imported package path, input hashes, environment and 243 generated files.

Five figure sets produced 15 PNG/SVG/PDF files and 13 exact plotted source CSVs;
all 28 figure/source hashes passed validation. Fifty-six analysis/source tables
and all 16 external CellPhoneDB runs were generated. The [review manifest](review/review_manifest.json)
identifies the compact copied subset; the full output includes the remaining
cell-level and external-method files. No package or public release was created.

## Observed geometry and prior-linked expression

| Receiver | 30-PC raw displacement | Paired donor 95% interval | Minimum cells per donor-condition |
|---|---:|---:|---:|
| CD14+ Monocytes | 22.438 | 21.566–23.334 | 126 |
| CD4 T cells | 10.242 | 9.955–10.489 | 180 |

These are representation-specific Euclidean magnitudes in the stated RNA PCA,
not a universal biological effect scale. Eight paired donors contribute equally.
Excluding the selected prior targets from a refitted representation changes the
raw magnitudes to 17.245 and 7.137, respectively. Both selected states retain
their magnitude ordering across the three related representations. With only
two selected states that ordering is weak sensitivity evidence, not broad
representation invariance. The exported local-neighborhood diagnostics show
substantial changes in neighbor membership despite similar scalar ordering.

![Donor state centers](review/figures/state_geometry.png)

| Receiver | Signed prior | Measured / total targets | Paired signed-expression change | Conditional 95% interval |
|---|---|---:|---:|---:|
| CD14+ Monocytes | STAT1 | 257 / 290 | 0.2638 | 0.2513–0.2743 |
| CD14+ Monocytes | NFKB1 | 131 / 164 | 0.1437 | 0.1280–0.1567 |
| CD4 T cells | STAT1 | 257 / 290 | 0.1278 | 0.1246–0.1306 |
| CD4 T cells | NFKB1 | 131 / 164 | 0.0414 | 0.0376–0.0446 |

The score is a signed mean of measured target log1p(CP10k) expression with
absolute weights summing to one. All eight observed donor differences are
positive in each row. All selected prior edges in this frozen A/B subset are A.
Seventy-one STAT1 targets and 40 NFKB1 targets are among the 2,000 primary PCA
features. The priors may overlap; their contributions are not disjoint effects.
Feature accounting reconstructs the stored displacements with maximum error
`1.49e-8`. These are descriptive conditional intervals, not adjusted significance
claims, TF activities, or independent corroboration of the same RNA geometry.

![Signed-prior target expression](review/figures/regulatory_programs.png)

Observed composition is kept separate. The mean paired CD14-monocyte fraction
difference is −0.0165 (conditional interval −0.0312 to −0.0061); other displayed
fraction intervals include zero. This describes the supplied processed cells,
not absolute tissue abundance or a replication of the original publication's
composition analysis. Low-cell and missing megakaryocyte slots remain visible.

![Observed composition](review/figures/composition.png)

The native response curves use a fitted geometric coordinate and a between-donor
range band. The band is not a confidence interval, and the coordinate is neither
time nor pseudotime. ISG15 and IFIT1 illustrate measured RNA along this axis.

![Native response curves](review/figures/native_shift_curves.png)

## Candidate communication and the negative bridge result

The protein Ligand–Receptor catalog contains 1,475 interactions. Receptor flags
leave 534 directions unresolved; those rows remain in the full imported tables
and are not assigned a sender. The remaining receiver-specific roster contains
15,056 interaction/sender/receiver contrasts. Only **37** meet all component and
population thresholds in at least six paired donors; **15,019** retain an
insufficient-pair label. Individual available sample estimates are retained even
when a condition contrast is unavailable. None is replaced by zero.

The eight displayed rows follow the frozen coverage/mean ranking. They include
NK-cell CCL5–monocyte CCR1 compatibility (paired score change 0.305, conditional
interval 0.177–0.455) and ANXA1–FPR3 candidates. These are examples of database
and expression compatibility, not evidence that these signals produced the
observed geometry or regulatory response. High-ranking TYROBP–CD44 associations
are explicitly retained as non-secreted database annotations, not interpreted
as incoming soluble TYROBP signaling. CD58–CD2 is also not a soluble-signal claim.

![Database candidate compatibility](review/figures/candidate_communication.png)

**No coverage-eligible candidate has a CellSign receptor–TF prior bridge to
either selected program in this database/application.** Consequently, supported
communication/program links here are receiver-state co-occurrence only. This is
a useful negative result for the integration contract, not a reason to invent
a receptor-to-program mechanism or add methods until a bridge appears.

All 16 IFNB1 candidate contrasts have zero complete coverage-qualified pairs.
The complete subunit table retains IFNB1 and IFNAR measurements and the reasons
for exclusion. This does not prove absence of IFN-beta protein: the experimental
stimulation was exogenous and must not be assigned to an endogenous sender.

The [integrated evidence table](review/tables/integrated_evidence.csv.gz) contains
30,112 rows, retaining eligible and unavailable combinations for both priors.
It includes contrast, geometry, coverage, regulatory source, sender, interaction,
subunit support, paired consistency, intervals, evidence status and prior-bridge
status. The [communication summary](review/tables/communication_summary.csv.gz)
and original external outputs remain separate objects. An independent score
check reproduced 43,396 raw CellPhoneDB means within `2e-6` absolute plus `1e-6`
relative tolerance (maximum absolute error `1.61e-6`, consistent with upstream
precision). That check did not replace any upstream scores.

## Validation and acceptance

- ScGeo full suite: **811 passed, one optional integration test skipped**; this
  includes 21 importer tests. Application paired-design tests: **5 passed**.
- API/manifest and generated-documentation checks pass; both repositories' local
  documentation targets and citation consistency checks pass.
- Wheel and sdist built and passed `twine check`; the installed wheel passed the
  existing smoke tests outside the checkout. `pip check` and source preflight pass.
- The existing synthetic shift-explanation gallery ran successfully. All five
  public figures were visually reviewed; a clipped response-curve title was fixed
  in the application without changing library plotting behavior.
- No changes to ScGeo's `tl`, `pl`, package dependencies, frozen manuscript
  workflows or private inputs. No external-method condition p-values were used.

The source implementation and this executed evidence are complete for review.
Independent biological mechanism validation, resolved condition/batch effects,
protein-level support and any future ATAC/COMET application remain outside this
deliverable.

The two selected receiver populations have complete eight-donor pairing and
adequate measured RNA coverage. Conditional feature contributions reconstruct
the fitted displacement. Program scores describe signed target expression under
a supplied DoRothEA prior; they do not establish TF activation or network rewiring.

Communication is a separate evidence object. All database candidates and absent
or insufficiently covered estimates remain in the source tables. Candidate ranks
are based on coverage and stimulated mean, not a significance test or a claim
that the largest score explains the IFN response. Non-secreted database partners
remain explicitly marked, and receptor–TF priors remain separate from measured
expression. The experimental IFN-beta exposure has no inferred endogenous sender.

Sequencing pool is confounded with condition even though donor aliquots were
treated separately before pooling. The bootstrap intervals describe variation
among the measured paired donors, conditional on preprocessing and representation;
they do not resolve the shared technical effect. The example is not a reconstruction
of the original paper's statistical analysis.
