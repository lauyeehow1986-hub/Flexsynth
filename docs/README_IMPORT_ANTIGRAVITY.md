# Flexsynth Antigravity Neon High Kit (v4 — Full Release Candidate Bundle)

Complete, self-contained importable workspace bundle for **Google Antigravity IDE (Orchestrator: Neon High)** to upgrade CRAN `flexsynth` (v0.3.6 -> v0.4.0).

## What's Inside v4
- **4 Production Drop-In R Modules (`pkg_dropin/R/` — Zero New Mandatory `Imports`)**:
  1. `diagnose_relational.R`: 4-layer `diagnose_relational()` + `print()`/`summary()`/`as.data.frame()` + 4-panel base-R `plot.flexsynth_relational_diagnosis()`.
  2. `rel_ordering.R`: `sibling_control()`, `score_driver_fks()`, `order_fks_cmi()`, `order_siblings_cmi()`, `.extract_sibling_summaries()`.
  3. `rel_schema_v04.R`: Upgraded `rel_fk()`, `rel_schema()`, and `synth_linked()` (`auto_driver = TRUE`, `fk_order = "cmi"`, `sibling_bridge = "sequential"`, linked missingness parity, fail-closed Track B DP guard).
  4. `rel_wrappers.R`: High-level convenience wrappers `rel_optimize_schema()`, `synth_linked_auto()`, `diagnose_stepwise()` (+ `print`/`plot`), and `compare_orders()` (+ `print`/`plot`).
- **CRAN `litedown` Vignette (`pkg_dropin/vignettes/order-and-stepwise-diagnostics.Rmd`)**: End-to-end clinical Star + Fan + Diamond walkthrough with interpretation tables and `NOT_CRAN` runtime scaling.
- **8 CRAN-Safe `testthat` Suites** (`pkg_dropin/tests/testthat/` & `.agents/skills/flexsynth-testthat-builder/scripts/`).
- **8-Tool FastMCP Stdio Server (`mcp/`)**: `inspect_rel_schema_dag`, `score_driver_fks`, `order_fks_cmi`, `audit_star_synthesis_orders`, `run_stepwise_table_addition`, `run_diagnose_relational`, `rank_weak_tables`, and `generate_and_run_testthat` (supporting `install_dropin_r = True` and `install_vignette = True`).

## Quick Import into Google Antigravity IDE
1. Unzip into your `Flexsynth` repository root and copy `.agents/` and `mcp/` into your workspace root.
2. Install all drop-in files via `generate_and_run_testthat(pkg_path = ".", install_dropin_r = True, install_templates = True, install_vignette = True)` or copy `pkg_dropin/{R,tests,vignettes}` manually.
3. Add `VignetteBuilder: litedown` to `DESCRIPTION` (if not already present) and run `roxygen2::roxygenise()`.
4. Reload MCP servers in Antigravity (`flexsynth-relational-lab`, 8 tools), select **Orchestrator: Neon High**, and paste `MASTER_PROMPT_NEON_HIGH.md`.
