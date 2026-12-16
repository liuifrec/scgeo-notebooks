# Regulatory/communication reconciliation review

Historical review of the d8752fa/419757b candidate. The subsequent
[bounded closeout](RECONCILIATION_CLOSEOUT.md) records corrections, new receipts
and separate core/application readiness; the historical findings below remain
unchanged.

The two applications now use one ScGeo parser, `get.cellphonedb_results`, with a
thin `get.cellphonedb` compatibility adapter and the retained sample-level
`get.communication_evidence` join. No statistical or plotting implementation in
`scgeo.tl` or `scgeo.pl` changed. No new dataset or inference method was added.
Both applications executed against the same installed, source-verified wheel.
The software checks pass locally. **Do not merge yet:** the independent mouse
reproduction has unresolved preparation differences, and these local revisions
have not been published or tested by remote CI.

## Original state and preserved history

| Repository / implementation | Confirmed original full commit |
|---|---|
| scgeo local `feat/regulatory-communication-20261215` | `6a1a84a2802c64118b9761619874d0227555096e` |
| scgeo PR32 `feature/regulatory-communication-20261215` | `69fbbd47e53b8171cba6255a9c67f2c123edd11a` |
| notebooks local `applications/regulatory-communication-20261215` | `ef813205ce677941faaee698c82517396867b0d8` |
| notebooks PR20 `feature/regulatory-communication-20261215` | `48a05f4ec53ea2998c6d5501d448c88e710d93a8` |

The named reviewed heads had not moved when fetched. Actual common ancestors are
`65a9b3987e06b33739d25651eeb0526dc2da5518` for core and
`95c9404e5315c852e2ef6e42342b5e238502d917` for notebooks. Reconciliation uses new
`reconcile/regulatory-communication-20261215` branches/worktrees based on the
published heads. Original branches and worktrees remain intact, including the
unrelated notebooks production checkout at
`eadd8ada11783bd1881ee78af21c1e36747c43ba`.
[The starting-state receipt](notebooks/applications/regulatory_communication/reconciliation_audit/starting_state.json)
records statuses, worktrees and the historical source/artifact difference.

The frozen execution core is `ec71b9a613e821528757338c77da1b4d76b4bb83`;
the final core review head `419757b7504d9cffaeb9530e2a8cbdd90dda9e32` adds only
integration-guide corrections. Their entire package source trees are identical.
Application scientific source is
`f0aab763ee772e4d66b5db9b8a8bf8d1f52dc719`; later application commits collect
audits, artifacts and documentation, without relabeling earlier execution.
[Package identity](notebooks/applications/regulatory_communication/reconciliation_audit/package_identity.json)
records both actual installed paths, all 89 matching package files and wheel SHA-256.

## API and evidence contracts

The published parser was the canonical choice because it already preserved all
four native value tables and supplied the explicit evidence join. The local
implementation contributed planned-universe, population and component-coverage
validation. They now share the same parsing, alignment, direction and coverage
implementation; the adapter contains argument/return mapping only.

| Public interface | Arguments and return policy |
|---|---|
| `cellphonedb_results(means, *, source_id, sample_id, condition, method, method_version, database_version, normalization, ...)` | Existing signature/return fields retained; optional catalog, components, expression, ordered pairs, minimum cells, donor and pool added. Returns `schema_version`, `interactions`, `population_coverage`, `components`, `provenance`, `input_tables`. |
| `cellphonedb(means, *, catalog, components, populations, expression, context, provenance, pvalues=None, pairs=None, min_cells=20, expression_threshold=0.1, separator="\u007c")` | Original signature retained. `context.dataset_id` → `source_id`; `catalog/populations/pairs` → `interaction_catalog/population_coverage/population_pairs`; method1/2/3 → analysis/statistical_analysis/degs_analysis. Returns canonical fields plus legacy `metadata`, `populations` and table aliases. |
| `communication_evidence(interactions, *, sample_contrasts, state_effects, programs, links)` | Same DataFrame contract. Validates sample-level identities and receiver joins; it does not accept fabricated samples representing contrast summaries. |

Legacy aliases are `cpdb_mean` → `mean`, `specificity_pvalue` → `pvalue`,
`pair` → `cell_type_pair`, `direction` → `direction_status`, and `dataset_id` →
`source_id`. `ligand_partner/receptor_partner` explicitly identify molecules;
`sender_partner/receiver_partner` remain equivalent fields. `estimate` is the
coverage-screened mean, while the original `mean` is unchanged. Significant means,
interaction scores and specificity p-values stay separate. Raw A/B fields and
original input tables survive. The canonical defaults do not imply the adapter's
20-cell screen. Full signatures, thresholds and examples are in the delivered
core `docs/COMMUNICATION.md` and generated API documentation.

Source + sample identify one specimen/aliquot; source + donor identify a biological
individual. GSE96583 uses, for example, `sample_id=GSE96583::patient_101::ctrl` and
`donor_id=GSE96583::patient_101`; the stimulated aliquot has a different sample ID.
Condition and condition-confounded pool remain separate. A biological donor can
provide both sender and receiver populations. GSE211713 GSM sample IDs identify
independent mice within `source_id=GSE211713`, with explicit biological donor IDs.

Per-aliquot communication keys include source, sample, condition, interaction and
ordered sender/receiver. GSE96583 contrast keys replace sample/condition with an
explicit contrast; its integrated table adds program only **after** donor summaries.
The application summary join checks cardinality and receiver identity. The mouse
application uses genuine per-mouse measurements in the core evidence join before
adding independently computed contrast summaries. No cross-donor or cross-condition
sender/receiver combinations are constructed. Missing expression remains unavailable;
population counts, measured zero, unknown and absent measurements are distinct.

## Directionality and GSE96583 results

The exact database hash is
`b726745421b6c8f091f9b464e1d20fc676908d18a6669a969eb08877f6dff07f`.
All 1,475 `is_ppi=True`, `directionality=Ligand-Receptor` IDs were compared against
the actual published parser and its application catalog. The flag counts are
919 F/T, 477 F/F, 57 T/T and 22 T/F. Explicit annotation assigns partner A as
ligand/sender and B as receptor/receiver. This resolves 534 formerly excluded rows
and corrects 22 reversed rows. Only absent directionality permits the documented
unequal-flag fallback; explicit unsupported categories remain unresolved.
[The complete interaction comparison](notebooks/applications/regulatory_communication/reconciliation_audit/directionality_all_1475.csv)
retains old/new/published direction, basis, inclusion, partners and required components.

| GSE96583 receiver | Planned contrasts, old → corrected | Coverage eligible, old → corrected | Eight complete pairs, old → corrected |
|---|---:|---:|---:|
| CD14+ Monocytes | 7,528 → 11,800 | 29 → 38 | 10 → 12 |
| CD4 T cells | 7,528 → 11,800 | 8 → 12 | 4 → 6 |
| Both receivers | 15,056 → 23,600 | 37 → 50 | 14 → 18 |

Eligibility requires at least six complete biological-donor pairs. The 47,200
contrast-by-program rows reflect two program links per contrast, not additional
replication. The ranking rule remains complete-pair coverage, then stimulated
mean, then stable identifiers. Corrected displayed incoming candidates include
CD44 → TYROBP for monocytes, and CD58 → CD2 / PPIA → BSG for CD4 T cells; the
[old/new ranking tables](notebooks/applications/regulatory_communication/reconciliation_audit/kang_displayed_reconciled.csv)
and figures retain the sender populations and molecular roles.

Eligible CellSign bridges remain **zero**. Of the expanded audit rows, 39,520 lack
a receptor prior, 6,864 lack a selected-TF match, and 816 fail component/population
pair coverage. HBEGF–EGFR is correctly A → B despite two True receptor flags;
EGFR → STAT1 exists in the database, but all sixteen ordered application candidates
have zero eligible complete RNA pairs. CD80–CD28, CD86–CD28 and PVR–TIGIT also retain
their explicit A → B annotation despite apparently opposing flags.
[The targeted bridge audit](notebooks/applications/regulatory_communication/reconciliation_audit/targeted_bridge_audit.csv)
preserves these failures. No programs were added to obtain a positive bridge.

The [role audit](notebooks/applications/regulatory_communication/reconciliation_audit/role_mapping_both_applications.csv)
includes HBEGF–EGFR (resolved, unsupported RNA), CD80–CD28 (opposing flags),
IL7 → the intact IL7 receptor complex with two required receptor subunits,
THBS1 → CD36 within monocytes (same-population, not proof of autocrine signaling),
an explicit Adhesion–Adhesion row with unavailable normalized roles, and mouse
complex/resolved examples. Each resolved row preserves side-specific population
counts and support; expression in the opposite population cannot substitute.

All historical geometry, signed-program expression and composition estimates and
intervals match exactly (maximum absolute change 0). For geometry, `robust_shift`
uses `n_boot=0`; `paired_geometry_summary` jointly resamples matched donor vectors
before taking the norm. `paired_summary` jointly resamples paired scalar differences
for programs, composition and communication. Both use equal donor weights, 2,000
draws and seed 37, with quantity-specific eligible pairs and exclusion reasons.
`explain_shift` explicitly uses `paired=True` and its existing paired expression
bootstrap. The independent [paired receipt](notebooks/applications/regulatory_communication/reconciliation_audit/paired_estimator_validation.json)
checks all 23,600 complete-pair sets/exclusion rosters and 64 available displayed
summary intervals. No paired biological-donor leave-one-out diagnostic is produced;
representation leave-one-out is a different diagnostic. Mouse bootstrap and
leave-one-mouse-out calculations remain independent and unchanged.

Signed DoRothEA target expression is not measured TF activity. Priors overlap and
share RNA with the representation. CellSign is prior evidence only. IFNB1 remains
unsupported as an endogenous incoming candidate; IFN-beta was supplied externally.
Condition/pool confounding remains. Secretion/contact annotations are retained;
ligand-expressing sender does not imply a secreted ligand or measured signaling.

## GSE211713 independent reproduction

The original prepared input hash
`335ef14dc775e4961edd65de66a1fb00f71cc83fedfc69d49f55457e1a996843`
is unavailable, as confirmed by the user. Read-only inspection of both supplied
workstation locations found 20 individual-sample H5ADs and six combined H5ADs;
none of the combined files had the required nine-mouse prepared shape. No older
20-mouse matrix was substituted. The new complete prepared matrix has hash
`1ae7e9ee6d07b8775806a53529a4c20999f74388945345d0691ac643cf824227`.

Published and reproduced counts are respectively 57,618 and 57,630. The same nine
samples, pre-doublet aggregate QC metrics, preparation/helper hashes, configuration,
seed and eight recorded package versions match. Current raw sample hashes match
local reconstruction receipts; the published nine-mouse snapshot did not archive
those raw hashes. Earliest observed count divergence is **post-doublet retention,
before annotation**:

| Mouse GSM suffix | Published → independent reproduction | Difference |
|---|---:|---:|
| 593 | 6,729 → 6,730 | +1 |
| 594 | 5,942 → 5,943 | +1 |
| 595 | 5,157 → 5,159 | +2 |
| 596 | 4,561 → 4,561 | 0 |
| 597 | 5,800 → 5,799 | −1 |
| 609 | 9,355 → 9,358 | +3 |
| 610 | 5,523 → 5,527 | +4 |
| 611 | 6,657 → 6,657 | 0 |
| 612 | 7,894 → 7,896 | +2 |

The original per-cell doublet scores and complete build environment were not
archived. A repeated local GSM6499593 run produced identical scores. Unrecorded
Annoy/BLAS/platform differences are possibilities, not established causes.
[QC comparisons and provenance](notebooks/applications/regulatory_communication/reconciliation_audit/mouse_reproduction_discrepancy.json)
record this limit. No cells were removed to force agreement.

Annotation changes extend beyond the net 12-cell difference. Coverage-eligible
contrasts are 99 → 117, including 70 → 82 complete across nine mice. The stromal
30-PC displacement changes from 5.45780 (conditional bootstrap range
4.51664–7.60401) to 5.39948 (4.60933–7.14988). These are reproduction differences,
not new validated biological findings or changes attributed to the core join.
The [original primary evidence join replay](notebooks/applications/regulatory_communication/reconciliation_audit/published_mouse_join_replay.json)
preserves every original evidence column through the integrated core.
Original primary results and the explicitly post-hoc receiver-specificity sensitivity
remain untouched. Strict orthology, shared annotation/program markers and unresolved
ambient-RNA concerns continue to limit interpretation. No comparison of total
evidence-row counts between studies is used as a scientific result.

## Execution, validation and review package

The GSE96583 historical source commit `97877979cf67c14e72f7ef38b144b4b3796d846e`
and final original artifact commit `ef813205ce677941faaee698c82517396867b0d8`
have identical scientific script hash
`d507dc21d9973600fd2a843c72d28c8e4981133b0e00a434dccadadeaca0a96d`.
Later changes added artifacts/docs and a verifier. All 243 original run-file hashes
were checked. That manifest omitted the executed notebook; the
[separate historical notebook receipt](notebooks/applications/regulatory_communication/reconciliation_audit/historical_kang/receipt.json)
now binds its source, six successful matching code cells and executed notebook.
Old execution is never relabeled as new code.

Final versioned executions:

- [GSE96583](notebooks/applications/regulatory_communication/gse96583/review_final/README.md):
  source and executed notebooks, six matching successful cells, 15 renders,
  13 plotted-source tables, aggregate evidence and JSON reports. Sixteen native
  CPDB runs were reused only after verifying hashes, RNA values/order, metadata,
  database and parameters. All 246 final run files and 56,122 comparable upstream
  means were checked; score tolerance is documented in the receipt.
- [GSE211713 independent reproduction](notebooks/applications/results/gse211713/communication_reconciliation_final/README.md):
  six successful notebook cells, 81 hash-validated snapshot files including figures,
  source tables and preparation provenance. Nine native CPDB runs were rerun
  against the new prepared matrix. Execution used the documented in-process engine;
  the Kang execution used an actual isolated Jupyter kernel.

The full local data/run inventory retains 591 files (1,598,968,367 bytes), including
the complete new mouse matrix and all native runs. Hashes and exact local locations
are in [the retention receipt](notebooks/applications/regulatory_communication/reconciliation_audit/retained_full_artifacts_final.json).
Large raw/per-cell inputs and virtual environments are excluded from the compact
review ZIP. Historical and preliminary executions remain separately retained.

Validation: 892 passed / one optional integration test skipped on **each** of Python
3.11 and 3.12; 46 application tests passed; 107 exports and runtime signatures match
the manifests; eight generated API pages match; documentation checks, sdist/wheel
build, package metadata and installed-wheel smoke checks passed. The synthetic
explanation gallery passed affine reconstruction, rotation and sample-duplication
invariance, and composition-only checks. Final figures were inspected with their
plotted data; all eight PNGs match the preceding reconciliation render exactly.
[The machine-readable validation report](notebooks/applications/regulatory_communication/reconciliation_audit/validation.json)
contains test/log hashes, execution identities and limitations.

CI filters now cover both applications. Future remote CI requires an explicitly
published reviewed integrated-core SHA; it cannot fall back to the old PR32 core.
Historical PR32 checks (15 successes, two skips) and PR20 checks (four successes)
do not certify these local commits. See [reproduction and isolated-kernel commands](RECONCILIATION.md).
Final local commit IDs, review-diff hashes and ZIP inventory are recorded in the
delivery receipt outside the repository to avoid a self-referential commit hash.

Acceptance before a later merge: review the corrected direction/role policy and
paired evidence, explicitly resolve or accept the documented mouse reproduction
limitation without overwriting primary results, authorize publication, and run
the updated CI on the actual published candidates. No push, merge, tag, release,
PR closure, private-data access or frozen-manuscript modification occurred here.
