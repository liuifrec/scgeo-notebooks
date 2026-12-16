# Independent GSE211713 reproduction against the reconciled core

This is a separate reproduction, not a replacement for the published primary
snapshot in `../communication`. No historical files or checksums were changed.
The original exact nine-mouse prepared matrix was generated in a temporary
execution workspace and is no longer available, as confirmed by the user.

The new preparation retains **57,630** cells; the published preparation retained
**57,618**. The nine selected samples, deposited cell counts, pre-doublet QC
aggregate metrics, parameters, seeds and recorded dependency versions match.
The earliest observed count divergence is **post-doublet cell retention**,
before annotation, geometry or CellPhoneDB. Original per-cell doublet scores and
its complete dependency/build environment were not archived, so the exact cause
cannot be isolated. A repeated local single-sample run gave identical scores.
Older twenty-mouse files do not match the required nine-mouse prepared shape and
were not substituted. See the reconciliation report for per-mouse differences.

Subsequent marker annotations differ. Coverage-qualified communication contrasts
are 117 (82 complete across all nine mice), versus 99 (70 complete) in the
published primary. These are reproduction differences requiring scientific review,
not new validated biological findings. No threshold or cell selection was changed
to obtain the published total. The original primary evidence join was replayed
through the integrated core with every original evidence column preserved.

All six notebook cells executed successfully against the hash-verified local core
wheel. Nine native CPDB runs were rerun because their prepared input changed.
The complete prepared matrix, native inputs/outputs, component RNA measurements
and receipts remain in the local `reconciliation_v2/mouse_inputs` and `mouse_run_final`
directories. `retained_full_artifacts_final.json` binds the full local files by SHA-256.
This snapshot contains reviewable aggregate artifacts, not per-cell input matrices.

Execution core: `ec71b9a613e821528757338c77da1b4d76b4bb83`. Application scientific
source: `f0aab763ee772e4d66b5db9b8a8bf8d1f52dc719`. Later audit/documentation
commits do not relabel these executions.
