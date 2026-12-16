# Regulatory/communication closeout — 15 December 2026

This bounded follow-up addresses the supplied independent review (F1–F6),
starting from core `419757b7504d9cffaeb9530e2a8cbdd90dda9e32` and applications
`d8752fa5aea1ae96c7b1d213e4ddd024163557fc`. Both follow-up branches are named
`closeout/regulatory-communication-20261215`. Original branches, historical
snapshots, prepared inputs and native CellPhoneDB runs remain intact. No remote
branch, PR, tag or release was changed.

The review text was supplied in the conversation. Its separate audit ZIP was
not available as local bytes; this pass independently reproduces the reported
defects and numerical comparisons using the retained sources and artifacts.

## Finding-by-finding resolution

| Finding | Resolution and evidence |
|---|---|
| F1 categorical catalog completion | Convert categorical values only on private parser working copies before catalog fill. Tests include categorical interaction IDs and annotations, catalog-only values, unused categories, object equivalence and unchanged caller/raw tables. |
| F2 categorical molecular evidence join | Normalize private comparison columns, including nullable molecular roles. Resolved forward/reverse and unresolved interactions retain their meanings; object and categorical joins agree. |
| F3 empty native compatibility | Header-only native results are accepted only with a valid nonempty catalog and explicit planned ordered population pairs. The wrapper supplies its documented full roster when pairs are omitted. Planned scores stay missing; malformed universes fail. |
| F4 legacy identities | Promote provenance donor/pool IDs when explicit arguments are unset, accept matching declarations and reject conflicts before coverage validation. The wrapper delegates this policy. No donor is inferred from a population or free-text biological unit. |
| F5 selection hiding contradictions | All native means, p-values, significant means and scores are checked for finite values involving declared absent/unmeasured populations before output pair selection. Reported zero is also finite. |
| Metadata cleanup | Preserve wrapper `source_sha256.catalog`/`pairs` aliases and original `estimate_meaning`/`limitations`. Reserve all generated A/B component-count, fraction, state and support-status fields so native metadata cannot be overwritten. |
| F6 strict mouse detection | Derive integer detected-cell counts and population denominators from retained RNA. Compare against the exact decimal threshold by integer cross-products. Regression: 34/340 fails and 35/340 passes. Both counts survive in component source tables. |
| Presentation | Mouse heatmap labels show database gene/complex names with stable partner IDs retained in source tables. Human response curves use the same blue control/red stimulation palette as the geometry and communication panels. No library plotting code changed. |

The core remains one canonical `get.cellphonedb_results` parser, the thin
`get.cellphonedb` adapter and `get.communication_evidence`. Public signatures,
107 exported callables and normalized result keys are unchanged. The updated
core `docs/COMMUNICATION.md` contains the argument/return mapping and compatibility
policy; generated API pages and manifests match it. Explicit v5
Ligand–Receptor direction still means A ligand/sender → B receptor/receiver;
unequal receptor flags are used only when directionality is absent. Unsupported
directions remain unresolved. There are no `scgeo.tl` or `scgeo.pl` changes.

## Executed containment of the mouse fix

The retained new matrix remains 57,630 × 31,053, SHA-256
`1ae7e9ee6d07b8775806a53529a4c20999f74388945345d0691ac643cf824227`.
Nine native runs are reused only after checking the prepared hash, database,
orthology, method/parameters, sample/condition/donor identities, full native
matrix values, cell order and feature order. Their input/output bytes are copied
unchanged. CPDB's original float32 in-memory means are restored only where they
match hash-verified archived raw imports exactly; no support estimates are reused.

Exactly one sample row changes eligibility: GSM6499610, epithelial →
fibroblast/stromal, EFNB2–EPHB6 (`CPI-SS05ABE6795`), ligand Efnb2 detected in
34/340 epithelial cells. Raw CPDB means are unchanged. Supported sample rows
decrease **1,407 → 1,406**. This contrast already lacked sufficient biological
coverage (zero supported controls); it now has no supported late mouse either.
The individual raw measurement and exclusion reason remain available.
Other detection fractions can differ at the last floating-point bits because
they now use exact counts divided by their population denominator; the audit
records these changes separately from eligibility.

**117 eligible contrasts, 82 complete across nine mice, and the displayed eight
are unchanged.** All condition-effect estimates/intervals, population counts,
geometry and program tables agree exactly with the preceding independent run.
The refresh has its own six-cell executed notebook and receipt in
[the mouse closeout snapshot](notebooks/applications/results/gse211713/communication_closeout_v3/).

## Historical mouse sensitivity is a separate comparison

The historical 57,618-cell input hash was
`335ef14dc775e4961edd65de66a1fb00f71cc83fedfc69d49f55457e1a996843`.
That exact matrix and historical per-cell doublet records remain unavailable.
The first observed aggregate divergence is after doublet filtering and before
annotation/geometry: 214 historical exclusions versus 202 in the independent
preparation. Pre-doublet counts, recorded source/config hashes and eight recorded
dependency versions agree. The exact cause is unresolved; build/platform/BLAS
explanations remain hypotheses. No cells were removed to force agreement, and no
preprocessing or upstream CPDB analysis was rerun for this closeout.

| Quantity | Historical | Independent reproduction |
|---|---:|---:|
| Retained cells | 57,618 | 57,630 |
| Epithelial cells | 9,321 | 7,670 |
| Late epithelial cells | 2,534 | 1,420 |
| Ambiguous/low-quality cells | 2,547 | 4,200 |
| Fibroblast/stromal cells | 3,207 | 3,120 |
| High-confidence stromal cells | 2,714 | 2,712 |
| Stromal displacement norm | 5.4578 | 5.3995 |
| Epithelial displacement norm | 10.1639 | 8.7775 |
| Eligible communication contrasts | 99 | 117 |
| Complete communication contrasts | 70 | 82 |

Late epithelial coverage falls about 44%; its displacement norm changes about
13.64%. These aggregates do not establish cell-by-cell annotation transitions.
The same 5,900 ordered candidate keys are retained. Of 99 historically eligible
contrasts, 98 remain eligible, one loses eligibility and 19 others gain it. All
70 originally complete candidates remain complete. Eight of the 98 shared
eligible effects change sign; their effect correlation is 0.969817, which does
not imply identical conclusions.

Six displayed candidates overlap. Epithelial GAS6–AXL and APP–SORL1 leave;
epithelial AREG–EGFR and myeloid TGFB1–TGFBR3 enter. All four had complete
historical coverage, so this is a value/ranking change. Stromal norm changes
about 1.07%. Primary matrix-program differences are +0.0293 → +0.0747 and
myofibroblast-program differences −0.0666 → −0.0484; both intervals still include
zero. The high-confidence diagnostic remains post hoc, shares annotation
markers and does not resolve ambient RNA or mixed-lineage concerns.

[Comparison tables and JSON](notebooks/applications/regulatory_communication/closeout_audit/sensitivity/)
separate this sensitivity from the one-row threshold correction. Norms are
summarized within each fitted representation; vectors from different fits are
not equated. A separate historical evidence-join replay preserves all original
published evidence columns without reconstructing missing native inputs.

## Human application and biological units

GSE96583 retains **23,600 contrasts, 50 eligible, 47,200 integrated rows and zero
eligible CellSign bridges**. The 50 eligible contrasts have 26 six-pair, six
seven-pair and 18 eight-pair sets. The 816 prior-matched integrated rows all lack
eligible communication support. Absence of an eligible bridge is not evidence
of absence of signaling; no program was added to create a positive bridge.

Eight biological donors contribute 16 condition-specific aliquots in two
condition-associated sequencing pools. `source_id`, `sample_id`, `donor_id`,
`condition` and `pool_id` remain separate from ordered sender/receiver and
ligand/receptor roles. Sample measurements precede contrast summaries, which
precede the two-program expansion. Paired intervals jointly resample complete
eligible donor pairs (2,000 draws, seed 37, equal donor weights); `robust_shift`
is used with `n_boot=0`, followed by the established paired vector helper.
`explain_shift` remains explicitly paired. No donor leave-one-out is claimed.
Mouse intervals continue to resample independent mice, with their existing seeds
and estimands. No statistical implementation was changed.

The human replay has a new six-cell notebook and receipt in
[its closeout snapshot](notebooks/applications/regulatory_communication/gse96583/review_closeout_v3/).
All 58 scientific tables and 13 plotted-source tables match the preceding
execution exactly. All 64 available paired intervals and 23,600 complete-pair
sets/exclusion rosters were independently checked from source tables. The actual
128 displayed aliquot rows produce identical object/categorical joins with 256
explicit program rows; caller tables remain unchanged.
Signed DoRothEA target expression remains distinct from measured TF activity;
the shared RNA representation and overlapping priors are not independent
validation. Exogenous IFN-beta has no inferred endogenous sender. Paired donor
intervals do not remove condition/sequencing-pool confounding. CellSign remains
a database prior, and candidate compatibility is not demonstrated signaling.

## Source identity, validation and readiness

The exact wheel source and core head are
`f2e33b6f399cb724b92c037a794bec272b80e0b6`. Its SHA-256 is
`4f664c5cb57f5074e22269f3f2778cb9ed5be99e76130b6f552fb4d361c0c920`;
all 89 package Python files match the checkout and sdist. Both new environments
import the installed wheel outside the core checkout. The package-source digest
is `86b2f3b69e639347467d6e49a8398b4666ff3601075161c62692b34e21d72ca8`.

Mouse scientific execution is bound to application commit
`1860658e9ca91f044b8128d18b7f7158e9fc4a52`; human execution is bound to
`67d561aaedaff84cc3f6f6d2f1e764f5b836f29e`. The follow-up executor adds the existing
in-process option and keeps pending receipts out of completed artifact manifests; it does not change estimators.
Both use the same corrected wheel. Later review/artifact commits do not relabel
these executions. The original ec71b9a/f0aab76 executions and all old receipts are
preserved, as are an interrupted human kernel-start attempt and an uncompleted
kernel run ending with signal 143. Only successful receipts certify executions.
A completed intermediate in-process attempt is also retained: its temporary
running receipt was captured by the artifact manifest. A synthetic notebook
regression now checks this lifecycle, and the final execution writes its receipt
after notebook completion so every recorded artifact hash remains valid.

Validation includes 925 core tests passed with one optional integration test
skipped on each of Python 3.11 and 3.12; 135 installed-wheel communication
regressions and 50 application regressions passed in each environment. API and
documentation checks, build-through-sdist, metadata validation, installed-wheel
smoke tests, dependency checks, retained-artifact hashes and both notebook gates
are recorded in [closeout audit](notebooks/applications/regulatory_communication/closeout_audit/).
All 591 previously retained files (1,598,968,367 bytes) still match their hashes.

**Core readiness:** locally accepted for publication/review of the corrected
contract. Recovery of the lost mouse matrix is not a core-library gate.
**Application readiness:** locally accepted as the human replay and a clearly
labelled independent mouse reproduction with documented sensitivity, not exact
historical preprocessing reproduction. **Merge readiness remains pending remote
CI on the exact revisions eventually published.** No publication is authorized
in this round. The workflow covers both applications and requires an explicit
published full core SHA; it has no old-PR fallback.

[Exact local reproduction and isolated-kernel commands](RECONCILIATION_CLOSEOUT_COMMANDS.md)
use the supplied wheel and two complete Git transfer bundles. The compact review
ZIP excludes large matrices/per-cell inputs and does not replace retained data.
