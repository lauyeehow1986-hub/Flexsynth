---
name: flexsynth-relational-dag-architect
description: Design, verify, and implement multi-table relational synthetic data generation in flexsynth across Star schemas (multi-parent N:1 facts + lookup dimensions), Fan schemas (1:N + 1:M sibling bridges & sum conservation), Snowflake chains, Associative Bridges (M:N), 3NF surrogate primary keys, and Diamond FK DAGs under both Track A (CART/Ranger) and Track B (person-level DP).
---

# `flexsynth` Relational DAG Architect

## Core Invariants

1. **Zero Non-Base `Imports`:** Every graph, topological sort, cluster bridge, and foreign-key matcher in `R/schema.R`, `R/engine-linked.R`, and `R/dp-linked.R` must run on base R (`stats`, `utils`) with optional `rpart` / `ranger` / `data.table` fast-paths from `Suggests`.
2. **100% Backward Compatibility:** Calling `synth_linked(tables, structures, keys)` without `schema` must compile `keys` into an equivalent `rel_schema` object and preserve identical behaviour and referential integrity for prefix-composite-key trees.
3. **Explicit Table Roles (`role`):**
   - `"entity"`: Synthesised dimension / root or intermediate unit table (e.g., `patients`, `providers`, `admissions`). Surrogate primary keys are regenerated uniquely (`1..n_syn`).
   - `"fact"`: Event / transaction table with $\ge 1$ foreign keys to parent `"entity"` or `"lookup"` tables (e.g., `encounters`, `labs`, `claim_lines`).
   - `"lookup"`: Public / static reference dimension (e.g., `icd10_codes`, `loinc`, `facilities`, `calendar`). Rows are **immutable** (never resampled, dropped, or altered); synthetic child/fact rows select valid lookup PKs conditionally and inherit lookup attributes as predictors. Under Track B (DP), `"lookup"` tables carry **person-sensitivity $0$**.
   - `"bridge"`: Associative many-to-many table (`M:N`) linking two or more entity/lookup tables with composite uniqueness on the paired foreign keys (e.g., `admission_diagnoses(admission_id, icd_code)`).
4. **Solving the Star Schema (`N:1` Multi-Parent Co-Assignment):**
   - Each non-root table with $\ge 1$ synthesised `"entity"` parents designates one **driver parent** (governing the child-per-parent count model) and zero or more **secondary parents** (`"entity"` or `"lookup"`).
   - Secondary foreign keys are **never assigned uniformly at random** when predictors exist: for `"lookup"` parents, fit a conditional classifier/tree predicting the lookup key (or lookup cluster + within-cluster conditional draw) from `(driver_attrs, own_attrs)`; for secondary `"entity"` parents, match synthetic secondary entities via conditional cluster/leaf propensity so assortative mixing (e.g., pediatric patient $\leftrightarrow$ pediatrician) survives synthesis.
5. **Solving the Fan Schema (`1:N` + `1:M` Chasm Trap & Sum Conservation):**
   - **Bottom-Up Sibling Latent Bridge (`sibling_bridge = "cluster"` / `"summary"`):** Before synthesising a hub/parent table that fans out to $\ge 2$ child tables, extract compact per-parent child summaries on the real training data (child count $n_c$ + a $K$-cluster / dominant-leaf categorical profile of child attributes). Synthesise those transient `.lat_*` columns on the parent, use them to drive exact child counts and condition child attributes across siblings, then strip `.lat_*` before returning.
   - **Compositional Sum Conservation (`rule_sum()`):** When a parent column equals the sum of a child column (`order$total == sum(lines$amount)`), synthesise the parent total first, draw non-negative child weights, and renormalise child values proportionally (handling $n_c = 0$ and zero-sum edge cases deterministically).
6. **Diamond Foreign-Key Coherence:**
   - Whenever table $C$ carries a foreign key to $B$ (`enc_id`) AND a shortcut foreign key to an ancestor $A$ of $B$ (`person_id` where `Encounter.person_id` already points to `Patient.person_id`), detect the commutative triangle in `rel_schema()` and **copy `person_id` deterministically from the matched synthetic `Encounter`**, guaranteeing zero cross-path contradictions.
7. **Track B (Person-Level DP) DAG Accounting:**
   - Require an explicit `privacy_root` (defaulting to the unique `"entity"` root).
   - Propagate `path_cap` top-down along every directed path from `privacy_root` using per-edge branching caps (`max_rows_per_person`), assigning `0` sensitivity to `"lookup"` tables and composing all measured marginals/counts into one exact Laplace L1 or Gaussian zCDP $\rho$ budget.
