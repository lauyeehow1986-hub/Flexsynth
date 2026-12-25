# ANTIGRAVITY NEON HIGH ORCHESTRATOR — FLEXSYNTH v0.4.0 FULL RELEASE MISSION (v4)

You are operating in **Google Antigravity IDE (Orchestrator: Neon High)** with workspace MCP server `flexsynth-relational-lab` (8 tools) and workspace skills:
- `.agents/skills/flexsynth-star-schema-auditor`
- `.agents/skills/flexsynth-stepwise-benchmarker`
- `.agents/skills/flexsynth-testthat-builder`

All production drop-in artifacts are ready under `pkg_dropin/`:
- `pkg_dropin/R/diagnose_relational.R`
- `pkg_dropin/R/rel_ordering.R`
- `pkg_dropin/R/rel_schema_v04.R`
- `pkg_dropin/R/rel_wrappers.R` (`rel_optimize_schema()`, `synth_linked_auto()`, `diagnose_stepwise()`, `compare_orders()`)
- `pkg_dropin/vignettes/order-and-stepwise-diagnostics.Rmd` (`litedown::vignette`)
- `pkg_dropin/tests/testthat/{test-diagnose-relational.R, test-rel-ordering.R, test-rel-wrappers.R}`

---

## Mandatory Execution Phases (Gate Every Phase)

### Phase 1 — Repo Forensics & Baseline Benchmark
1. Inspect existing `R/rel_schema.R`, `R/synth_linked.R`, `R/diagnose.R`, `DESCRIPTION`, and `tests/testthat/`.
2. Activate `flexsynth-star-schema-auditor` and run `inspect_rel_schema_dag`, `score_driver_fks`, `order_fks_cmi`, and `run_diagnose_relational` (`auto_oracle = true`, `plot_output_path = "inst/benchmarks/phase1_dashboard.png"`).

### Phase 2 — Integrate All 4 Drop-In R Modules & CRAN `litedown` Vignette
1. Merge `pkg_dropin/R/{diagnose_relational.R, rel_ordering.R, rel_schema_v04.R, rel_wrappers.R}` into `R/` preserving full v0.3.6 backward compatibility (including Track B DP and existing `rule_sum()` / temporal features).
2. Copy `pkg_dropin/vignettes/order-and-stepwise-diagnostics.Rmd` into `vignettes/` and confirm `VignetteBuilder: litedown` is set in `DESCRIPTION` with zero new mandatory `Imports`.
3. Run `roxygen2::roxygenise()` to export all functions and S3 methods (`print`, `summary`, `as.data.frame`, `plot`, `as.list`).

### Phase 3 — Post-Upgrade Empirical Verification
1. Re-run `run_diagnose_relational` (`plot_output_path = "inst/benchmarks/phase3_dashboard.png"`), `diagnose_stepwise()`, and `compare_orders()`.
2. Confirm exit gates:
   - `rel_optimize_schema()` picks true entity drivers over lookup and `coherent_via` edges.
   - `synth_linked_auto()` recovers cross-spoke Fan correlation (`sibling_bridge = "sequential"`), enforces fail-closed Track B DP guards, and leaves zero `..sib_*` columns.
   - `OSVI <= 0.08` and 100% linkage & Diamond coherence.

### Phase 4 — CRAN Six-Sigma Gate & Build
1. Activate `flexsynth-testthat-builder` and invoke `generate_and_run_testthat(install_templates = True, install_vignette = True, run_cran_check = True)`.
2. Build vignette via `litedown::fuse("vignettes/order-and-stepwise-diagnostics.Rmd")` and confirm `R CMD check --as-cran` exits with **0 ERRORs, 0 WARNINGs, 0 NOTEs** and CRAN test runtime < 5 seconds.
3. Bump `DESCRIPTION` to `Version: 0.4.0` and finalize `NEWS.md`.
