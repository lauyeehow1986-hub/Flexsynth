## Submission

Update submission of `flexsynth` (version 0.4.0).

Version 0.4.0 adds:
* `diagnose_relational()` (with `print()`, `summary()`, `as.data.frame()`, and
  4-panel base-R `plot()`): null-calibrated per-table scorecards, per-FK
  `CardinalityShapeSimilarity`, multi-hop `C2ST-Agg` discrimination, and
  oracle-parent vs. synthetic-parent error propagation decomposition.
* `sibling_control()`, `score_driver_fks()`, `order_fks_cmi()`, and
  `order_siblings_cmi()`: 5-criterion cardinality driver scoring (disqualifying
  `coherent_via` Diamond edges), greedy Miller-Madow CMI FK ordering, and
  sequential Fan sibling-spoke chains.
* Upgraded `rel_schema()`, `synth_linked()`, and `synth_linked_result`: adds
  `auto_driver = TRUE`, `fk_order = "cmi"`, and `sibling_bridge = "sequential"`
  with fail-closed Track B DP guard and zero `..sib_*` helper leakage.
* `rel_optimize_schema()`, `synth_linked_auto()`, `diagnose_stepwise()`, and
  `compare_orders()` (with `print()` and `plot()` methods).
* New `litedown` vignette (`order-and-stepwise-diagnostics`) and 8 CRAN-safe
  `testthat` suites (< 5 s in CRAN mode).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.4.0.tar.gz` (573,614 bytes):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite: 1,325 passed | 0 failed | 0 warnings | 2 skipped.
* CRAN-mode 8 new suites (`NOT_CRAN=""`): 64 passed | 0 failed | 0 warnings | 4.08 s.

## Downstream dependencies

None.
