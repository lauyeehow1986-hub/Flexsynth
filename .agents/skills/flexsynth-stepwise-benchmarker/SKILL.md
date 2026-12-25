---
name: flexsynth-stepwise-benchmarker
description: Measures stepwise multi-table addition trajectories, DAG-admissible Priority-Aware Shapley degradation, null-calibrated per-table scores, CardinalityShapeSimilarity, C2ST-Agg, and oracle-vs-synthetic error propagation in flexsynth. Use when diagnosing multi-table fidelity drop-offs or identifying which tables synthesize least well. Do NOT use for single-table marginals or non-relational datasets.
compatibility: Requires R >= 4.1, flexsynth >= 0.3.6, rpart, ranger, and the flexsynth-relational-lab MCP server.
---

# Flexsynth Stepwise Addition & Relational Diagnostics Benchmarker

Use this skill to measure stepwise table addition, run full `diagnose_relational()` audits, and generate base-R visual dashboards.

## Execution Protocol

1. **Full 4-Layer Relational Diagnosis**: Call `run_diagnose_relational` (`auto_oracle = true`, `n_null = 50`, `plot_output_path = "dashboard.png"`):
   - Inspect **Null-Calibrated Per-Table Scorecard** (sorted worst -> best by `calibrated_utility`).
   - Inspect **CardinalityShapeSimilarity** (`< 0.70` red alert, `< 0.85` warning, check `zero_child_abs_diff` and `orphan_rate_syn`).
   - Inspect **C2ST-Agg** (`c2st_agg_auc`, `parent_only_auc`, and `delta_agg_auc` to see if child aggregations leak synthetic artifacts).
   - Inspect **Error Propagation Decomposition** (`e_oracle_composite`, `e_prop_composite`, `propagation_share`, `amplification_factor`, `diagnosis`).
2. **Stepwise Prefix Trajectory & PASV**: Call `run_stepwise_table_addition` (`compute_pasv = true`) to quantify $\Delta U_t(\pi)$ and precedence-constrained Shapley table drag $\phi_i$:
   - Strongly negative $\phi_i$ => intrinsically hard table.
   - High $\text{SD}_\pi(\Delta U_i(\pi))$ => order-sensitive table.
3. **Standalone R Execution**: Source `pkg_dropin/R/diagnose_relational.R` or `scripts/run_stepwise_benchmark.R` for offline CI pipelines.
