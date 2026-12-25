# SWOT Analysis & Relational Upgrade Roadmap — `flexsynth` (CRAN v0.3.6 -> v0.4.0, v3 Bundle)

## 1. SWOT Matrix

| Dimension | Key Findings |
| :--- | :--- |
| **Strengths** | Zero-compilation base-R core (`Depends: R >= 4.1`, base `Imports` only); native long-format and general relational DAG support (`Star`, `Fan`, `Snowflake`, `M:N`, `3NF`, `Diamond`, `rule_sum()`); zero-conversion temporal types; Dual-Track Track A + opt-in Track B person-level $(\varepsilon, \delta)$ DP; built-in `check_linkage()`, `diagnose()`, `compare_estimates()`, `disclosure_risk()`. |
| **Weaknesses (Addressed in v3)** | Manual `driver = TRUE` guessing on multi-parent Fact tables; arbitrary secondary FK order inside Star Fact hubs; Fan chasm-trap reliance on static clusters only; single-table-only missingness indicator in v0.3.6; lack of null-calibrated relational diagnostics, `CardinalityShapeSimilarity`, `C2ST-Agg`, stepwise PASV attribution, and oracle-vs-synthetic error propagation decomposition. |
| **Opportunities** | First-mover relational DAG leadership in R (ahead of single-table `synthpop` and `arf`); unifying information-theoretic ordering (Miller-Madow CMI), sequential sibling-summary conditioning, SyntheRela `C2ST-Agg`, SDMetrics `CardinalityShapeSimilarity`, and teacher-forced error propagation attribution natively in base R. |
| **Threats** | Python multi-table synthesizers (SDV HMA/HSA, ClavaDDPM, REaLTabFormer, Betterdata IRG-1, PluRel); CRAN check timing limits on permutation loops; Track B DP privacy leakage if cross-spoke bridges lack sensitivity bounds (mitigated fail-closed in `synth_linked()`). |

## 2. Complete v3 Production Deliverables

1. `pkg_dropin/R/diagnose_relational.R`: 4-layer `diagnose_relational()` + base-R 4-panel `plot.flexsynth_relational_diagnosis()`.
2. `pkg_dropin/R/rel_ordering.R`: `sibling_control()`, `score_driver_fks()`, `order_fks_cmi()`, `order_siblings_cmi()`, `.extract_sibling_summaries()`.
3. `pkg_dropin/R/rel_schema_v04.R`: Upgraded `rel_fk()`, `rel_schema()`, and `synth_linked()` with fail-closed Track B guard and linked missingness-indicator support.
4. `pkg_dropin/tests/testthat/`: `test-diagnose-relational.R` and `test-rel-ordering.R` (plus 5 additional CRAN-safe suites in `.agents/skills/flexsynth-testthat-builder/scripts/`).
5. `mcp/`: 8-tool FastMCP stdio server exposing `score_driver_fks`, `order_fks_cmi`, and `run_diagnose_relational` directly to Antigravity Neon High.
