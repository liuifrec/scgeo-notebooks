# GSE96583 reconciled execution

All six source code cells were executed against the locally frozen reconciled
ScGeo wheel. Sixteen original native CPDB runs were reused only after verifying
all upstream hashes, parameters, expression values, feature/cell order, aliquot,
biological donor, condition, population and pool identities. The reuse receipt
is included. Original runs remain unchanged.

The corrected interaction-level direction policy resolves all 1,475 planned
Ligand-Receptor rows A → B. The candidate roster changes from 15,056 to 23,600
contrasts; coverage-eligible contrasts change from 37 to 50, and complete-eight-
pair contrasts from 14 to 18. CD14+ monocytes and CD4 T cells remain distinct
receivers. No eligible CellSign receptor-to-selected-program bridge remains.
HBEGF–EGFR has the EGFR→STAT1 database prior but zero eligible complete RNA pairs
in this application. IFNB1 remains unsupported as an endogenous incoming signal;
the experimental stimulation was exogenous IFN-beta.

Geometry, signed target-program expression and composition estimates and
intervals are numerically unchanged. Independent verification checked every
communication complete-pair count and 64 available intervals using joint donor
resampling. No sample IDs were invented for contrast summaries. Programs are
expanded only after the donor summaries have been computed.

`source.ipynb`, `application.executed.ipynb` and `review_validation.json` document
exact code-cell correspondence and successful sequential execution. The full
run's JSON lists 246 artifacts and separately verified 56,122 native score values;
the notebook has its own receipt. The historical original report listed 243
files and omitted the executed notebook; its separately verified source notebook,
executed notebook and receipt are retained in the reconciliation audit archive.

Execution core: `ec71b9a613e821528757338c77da1b4d76b4bb83`. Application scientific
source: `f0aab763ee772e4d66b5db9b8a8bf8d1f52dc719`. Later audit/documentation
commits do not relabel these executions.
