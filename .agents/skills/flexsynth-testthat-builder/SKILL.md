---
name: flexsynth-testthat-builder
description: Generates, executes, and verifies CRAN-compliant testthat suites and litedown vignettes for flexsynth rel_optimize_schema(), synth_linked_auto(), diagnose_relational(), diagnose_stepwise(), compare_orders(), driver scoring, CMI FK ordering, and dm parity. Use when adding regression tests or preparing a flexsynth CRAN submission. Do NOT use outside R package testthat suites.
compatibility: Requires R >= 4.1, testthat >= 3.0.0, litedown, flexsynth source repository.
---

# Flexsynth CRAN-Safe `testthat` & Vignette Builder

Use this skill to install, run, and verify all 8 relational test suites and the `litedown` vignette for `flexsynth`.

## Guardrails
1. **CRAN Timing Budget**: Keep total CRAN-executed test runtime under 5 seconds; guard heavy permutations with `testthat::skip_on_cran()`.
2. **Optional Suggests Isolation**: Guard `dm`, `ranger`, `partykit`, `rpart`, and `data.table` with `testthat::skip_if_not_installed()`.
3. **Device & RNG Hygiene**: Test all `plot()` methods inside `grDevices::pdf(NULL)` + `on.exit(grDevices::dev.off(), add = TRUE)` and confirm `.Random.seed` restoration.

## Included Test Suites (`scripts/`, 8 Files)
- `test-rel-wrappers.R`: End-to-end tests for `rel_optimize_schema()`, `synth_linked_auto()`, Track B DP guard, `diagnose_stepwise()`, `compare_orders()`, and headless plots.
- `test-rel-ordering.R`: Tests `score_driver_fks()`, `order_fks_cmi()`, and `sibling_bridge = "sequential"` cross-spoke Fan recovery.
- `test-diagnose-relational.R`: Tests 4-layer `diagnose_relational()`, upstream vs. child bottleneck separation, and 4-panel `plot()`.
- `test-star-order-invariance.R`, `test-star-cross-spoke-coupling.R`, `test-stepwise-table-addition.R`, `test-linked-parity-gaps.R`, `test-dm-and-snapshots.R`.

## Execution
Invoke `generate_and_run_testthat(install_templates = True, install_dropin_r = True, install_vignette = True, run_cran_check = True)` and confirm 0 ERRORs, 0 WARNINGs, 0 NOTEs.
