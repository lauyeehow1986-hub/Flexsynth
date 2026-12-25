---
name: flexsynth-star-schema-auditor
description: Audits flexsynth Star (Dim->Fact), Fan (Hub->Spokes), Snowflake, and Diamond relational DAG schemas for automatic driver=TRUE selection, CMI foreign-key ordering, sequential sibling-summary conditioning, and synthesis-order sensitivity. Use when evaluating or upgrading flexsynth::rel_schema() and synth_linked(). Do NOT use for single-table flat synthesis or unrelated R packages.
compatibility: Requires R >= 4.1, flexsynth >= 0.3.6, testthat >= 3.0.0, and the flexsynth-relational-lab MCP server.
---

# Flexsynth Star Schema, Driver Scoring & CMI Ordering Auditor

Use this skill to diagnose and fix ordering pathologies in multi-table `flexsynth` relational DAGs. Read `references/star-order-theory.md` before patching `R/rel_schema.R` or `R/synth_linked.R`.

## Step-by-Step Workflow

1. **Inspect Topology**: Call `inspect_rel_schema_dag` to classify topology (`star`, `fan`, `snowflake`, `diamond`, `hybrid`) and enumerate valid topological linear extensions $\Pi_{\preceq}$.
2. **Score Cardinality Drivers**: Call `score_driver_fks` to inspect the 5-component structural/NMI driver score per multi-parent table and confirm `coherent_via` Diamond edges are disqualified.
3. **Compute CMI FK & Sibling Chains**: Call `order_fks_cmi` (`include_sibling_plans = true`) to inspect greedy Miller-Madow CMI FK orderings and sequential Fan sibling-spoke chains.
4. **Audit Order Sensitivity & Error Propagation**: Call `audit_star_synthesis_orders` and `run_diagnose_relational` (`auto_oracle = true`) to evaluate $\text{OSVI}$, `CardinalityShapeSimilarity`, `C2ST-Agg` $\Delta_{\mathrm{agg}}$, and oracle-vs-synthetic propagation share $\rho_{\mathrm{prop}}$.
5. **Apply Drop-In Modules**: Integrate `pkg_dropin/R/rel_ordering.R` and `pkg_dropin/R/rel_schema_v04.R` (`auto_driver = TRUE`, `fk_order = "cmi"`, `sibling_bridge = "sequential"`).
6. **Verify**: Re-run `run_diagnose_relational` and `generate_and_run_testthat`.
