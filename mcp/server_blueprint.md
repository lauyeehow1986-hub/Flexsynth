# FastMCP Server Blueprint — `flexsynth-relational-lab` (v3)

## Transport & Protocol Compliance
- **Transport:** `stdio` JSON-RPC 2.0 (strictly zero non-MCP writes to `stdout`; all operational logging routed to `stderr`).
- **Execution Bridge:** Calls `mcp/r_helpers/flexsynth_mcp_bridge.R` via `Rscript` (`FLEXSYNTH_R_BIN`) and auto-sources `pkg_dropin/R/{diagnose_relational.R, rel_ordering.R}`.

## Exposed Tools (8)

| Tool Name | Annotations | Purpose |
| :--- | :--- | :--- |
| `inspect_rel_schema_dag` | `readOnlyHint=True, idempotentHint=True` | Classifies DAG topology (`star`, `fan`, `snowflake`, `diamond`, `hybrid`), validates acyclicity, and enumerates valid topological linear extensions. |
| `score_driver_fks` | `readOnlyHint=True, idempotentHint=True` | Scores candidate FKs across 5 structural/NMI criteria to automatically choose `driver = TRUE` for multi-parent child tables (disqualifying `coherent_via` edges). |
| `order_fks_cmi` | `readOnlyHint=True, idempotentHint=True` | Computes greedy Miller-Madow CMI foreign-key orderings, CMI selection traces, CMI-optimal sequential Fan sibling chains, and recommended topological synthesis order. |
| `audit_star_synthesis_orders` | `readOnlyHint=True, idempotentHint=True` | Synthesizes across multiple valid topological orders and computes `check_linkage()`, per-order utility, OSVI, Order-Gain, and recommended $\pi^*$. |
| `run_stepwise_table_addition` | `readOnlyHint=True` | Runs stepwise prefix sub-schemas $S_1 \subset \dots \subset S_K$, returning $\Delta U_t(\pi)$ and optional DAG-admissible Priority-Aware Shapley Value (PASV) drag $\phi_i$. |
| `run_diagnose_relational` | `destructiveHint=False` (optional plot) | Runs full `diagnose_relational()` (null-calibrated per-table scores, `CardinalityShapeSimilarity`, `C2ST-Agg`, oracle-vs-synthetic error propagation) and optionally renders the base-R 4-panel PNG/PDF dashboard. |
| `rank_weak_tables` | `readOnlyHint=True, idempotentHint=True` | Scores every table worst-to-best across fidelity axes and assigns automated bottleneck tags. |
| `generate_and_run_testthat` | `destructiveHint=False, openWorldHint=False` | Copies CRAN-safe `testthat` suites (7) and optionally all drop-in R modules (3) into `pkg_path`, executes `testthat::test_local()`, and optionally runs `R CMD check --as-cran`. |
