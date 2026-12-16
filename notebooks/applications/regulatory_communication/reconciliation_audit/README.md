# Reconciliation audit receipts

These reports describe local validation only. `validation.json` records passing
software checks and `merge_ready=false`; the independent mouse reproduction has
an unresolved post-doublet retention difference. `package_identity.json` binds
the installed wheel to execution core ec71b9a and the later documentation-only
review head 419757b. No remote CI is claimed for these commits.

- `directionality_all_1475.csv` and `targeted_directionality.csv`: every pinned
  Ligand-Receptor interaction, both original policies and the corrected roles.
- `role_mapping_both_applications.csv`: original A/B identities, normalized
  molecular and population roles, and side-specific coverage.
- `kang_counts_before_after.csv`, `kang_contrast_before_after.csv.gz`,
  `kang_displayed_original.csv`, `kang_displayed_reconciled.csv`: roster,
  eligibility and ranking changes; contrast rows precede program expansion.
- `paired_estimator_validation.json`: all complete-pair ID sets, exclusions and
  64 available summary intervals; equal biological-donor weights.
- `targeted_bridge_audit.csv`: prior matching and failed RNA pair support.
- `mouse_qc_stage_comparison.csv`, `mouse_reproduction_discrepancy.json`,
  `older_local_h5ad_inspection.json`: earliest observable divergence and missing
  original records. `repeat_doublet_receipt.json` verifies exact within-environment
  repeat scores/flags; differing compressed-file hashes include gzip metadata.
- `published_mouse_join_replay.json`: unchanged published primary evidence columns
  through the integrated core. It is not a fresh run of missing original inputs.
- `historical_kang/`: original source script, source/executed notebooks and receipt.
- `retained_full_artifacts_final.json`: full retained local files, including the
  complete new prepared matrix/native runs; these large inputs are outside the ZIP.
- `visual_review.json`, `final_environment_*.json`, `logs/`: figure inspection,
  complete dependency/build capture and validation outputs.

Recompute these receipts with the audit scripts in `scripts/regulatory_communication`
and `scripts/inspect_mouse_reproduction.py`, using the explicitly versioned full
run directories. Do not overwrite historical executions or reassign their hashes.
