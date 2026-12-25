# Relational Schema Optimization, Stepwise Diagnostics, and Synthesis-Order Auditing

## Why Synthesis Order and Multi-Table Diagnostics Matter

Parent-first topological generation guarantees referential integrity
(zero orphan foreign keys) by construction, yet **topological sort
orders are rarely unique**. In clinical and enterprise databases that
combine Star, Fan, and Diamond substructures, three subtle failure modes
emerge when tables and foreign keys are synthesized in an arbitrary
order:

1.  **Cardinality Driver Misassignment (Star
    $`D_1, \dots, D_k \rightarrow F`$):** Choosing a low-row lookup
    table (such as `dim_icd`) as the cardinality driver instead of the
    core entity (`dim_patient`) distorts per-patient encounter counts
    and downstream longitudinal totals.
2.  **Secondary Foreign-Key Order Sensitivity (Star FK Coupling):**
    Cross-dimension associations mediated through the fact table depend
    on the sequential order in which secondary foreign keys are sampled.
3.  **Sibling-Spoke Chasm Trap (Fan
    $`H \rightarrow S_1, \dots, S_k`$):** Synthesizing sibling spokes
    conditionally independently given only the hub’s baseline columns
    breaks cross-spoke covariance.

This vignette demonstrates the complete `flexsynth` relational workflow
on a 6-table clinical **Star + Fan + Diamond** schema using:

- [`rel_optimize_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_optimize_schema.md)
- [`synth_linked_auto()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked_auto.md)
- [`diagnose_relational()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_relational.md) +
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
- [`diagnose_stepwise()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_stepwise.md) +
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
- [`compare_orders()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_orders.md) +
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)

------------------------------------------------------------------------

## 1. Building a Clinical Star + Fan + Diamond Schema

``` text
  dim_hospital (lookup) ──┐
                          ▼
  dim_icd (lookup) ──► fact_admission (fact) ──► fact_claim_line (fact)
                          ▲                            ▲
                          │   (Coherent Diamond)       │
  dim_patient (entity) ───┴────────────────────────────┘
        │
        └──► fact_outpatient_rx (fact)   [Fan sibling spoke of fact_admission]
```

``` r

library(flexsynth)

build_clinical_db <- function(n_patients = 150L, seed = 2026L) {
  set.seed(seed)

  latent_severe <- stats::rbinom(n_patients, 1L, prob = 0.45)
  peds_flag     <- stats::rbinom(n_patients, 1L, prob = 0.30) == 1L

  dim_patient <- data.frame(
    patient_id = seq_len(n_patients),
    peds_flag  = peds_flag,
    age        = ifelse(
      peds_flag,
      sample(1:16, n_patients, replace = TRUE),
      sample(35:84, n_patients, replace = TRUE)
    ),
    sex        = sample(c("F", "M"), n_patients, replace = TRUE),
    stringsAsFactors = FALSE
  )

  dim_icd <- data.frame(
    icd_code        = c("Q21.0", "Q21.1", "I21.0", "I25.1", "E11.9", "J44.1"),
    chapter         = c("peds", "peds", "cardiac", "cardiac", "endo", "resp"),
    severity_weight = c(1.6, 1.4, 2.2, 1.8, 1.0, 1.3),
    stringsAsFactors = FALSE
  )

  dim_hospital <- data.frame(
    hosp_id = c("H_TERT_1", "H_TERT_2", "H_COMM_1", "H_COMM_2"),
    tier    = c("tertiary", "tertiary", "community", "community"),
    region  = c("central", "east", "west", "north"),
    stringsAsFactors = FALSE
  )

  n_adm_per_p <- ifelse(
    latent_severe == 1L,
    stats::rpois(n_patients, lambda = 2.6) + 1L,
    stats::rbinom(n_patients, size = 2L, prob = 0.35)
  )
  adm_pid    <- rep(dim_patient$patient_id, times = n_adm_per_p)
  n_adm      <- length(adm_pid)
  adm_peds   <- dim_patient$peds_flag[adm_pid]
  adm_severe <- latent_severe[adm_pid]

  adm_icd <- ifelse(
    adm_peds,
    sample(c("Q21.0", "Q21.1"), n_adm, replace = TRUE),
    ifelse(
      adm_severe == 1L,
      sample(c("I21.0", "I25.1"), n_adm, replace = TRUE),
      sample(c("E11.9", "J44.1"), n_adm, replace = TRUE)
    )
  )
  adm_hosp <- ifelse(
    adm_peds | adm_severe == 1L,
    sample(c("H_TERT_1", "H_TERT_2"), n_adm, replace = TRUE),
    sample(c("H_COMM_1", "H_COMM_2"), n_adm, replace = TRUE)
  )
  admit_date <- as.Date("2025-01-01") + sample(0:330, n_adm, replace = TRUE)
  los_days   <- pmax(1L, as.integer(round(
    ifelse(adm_severe == 1L, 6.5, 2.0) +
      ifelse(adm_peds, -1.0, 0.8) +
      stats::rnorm(n_adm, 0, 1.2)
  )))

  fact_admission <- data.frame(
    admission_id   = seq_len(n_adm),
    patient_id     = adm_pid,
    icd_code       = adm_icd,
    hosp_id        = adm_hosp,
    admit_date     = admit_date,
    discharge_date = admit_date + los_days,
    los_days       = los_days,
    acuity_score   = round(ifelse(adm_severe == 1L, 78, 28) + stats::rnorm(n_adm, 0, 8), 1),
    stringsAsFactors = FALSE
  )

  n_rx_per_p <- ifelse(
    latent_severe == 1L,
    stats::rpois(n_patients, lambda = 3.2) + 1L,
    stats::rbinom(n_patients, size = 1L, prob = 0.50)
  )
  rx_pid <- rep(dim_patient$patient_id, times = n_rx_per_p)
  n_rx   <- length(rx_pid)
  rx_sev <- latent_severe[rx_pid]

  fact_outpatient_rx <- data.frame(
    rx_id        = seq_len(n_rx),
    patient_id   = rx_pid,
    drug_class   = ifelse(
      rx_sev == 1L,
      sample(c("anticoag", "beta_blocker"), n_rx, replace = TRUE),
      sample(c("statin", "metformin"), n_rx, replace = TRUE)
    ),
    monthly_cost = round(ifelse(rx_sev == 1L, 340, 55) + stats::rnorm(n_rx, 0, 20), 2),
    adherence    = round(stats::rbeta(n_rx, shape1 = ifelse(rx_sev == 1L, 5, 3), shape2 = 2), 3),
    stringsAsFactors = FALSE
  )

  n_clm_per_adm <- stats::rpois(n_adm, lambda = 1.4) + 1L
  clm_adm_idx   <- rep(seq_len(n_adm), times = n_clm_per_adm)
  n_clm         <- length(clm_adm_idx)
  clm_sev       <- adm_severe[clm_adm_idx]
  raw_oop       <- round(exp(stats::rnorm(n_clm, mean = ifelse(clm_sev == 1L, 6.2, 4.5), sd = 0.7)), 2)
  raw_oop[stats::runif(n_clm) < ifelse(clm_sev == 1L, 0.22, 0.08)] <- NA_real_

  fact_claim_line <- data.frame(
    claim_id      = seq_len(n_clm),
    admission_id  = fact_admission$admission_id[clm_adm_idx],
    patient_id    = fact_admission$patient_id[clm_adm_idx],
    revenue_code  = ifelse(
      clm_sev == 1L,
      sample(c("ICU", "SURG", "PROC"), n_clm, replace = TRUE),
      sample(c("WARD", "LAB", "PHARM"), n_clm, replace = TRUE)
    ),
    billed_amount = round(exp(stats::rnorm(n_clm, mean = ifelse(clm_sev == 1L, 8.5, 6.8), sd = 0.65)), 2),
    out_of_pocket = raw_oop,
    stringsAsFactors = FALSE
  )

  list(
    dim_patient        = dim_patient,
    dim_icd            = dim_icd,
    dim_hospital       = dim_hospital,
    fact_admission     = fact_admission,
    fact_outpatient_rx = fact_outpatient_rx,
    fact_claim_line    = fact_claim_line
  )
}

tabs <- build_clinical_db(n_patients = 150L, seed = 2026L)
vapply(tabs, nrow, integer(1L))
```

    ##        dim_patient            dim_icd       dim_hospital     fact_admission 
    ##                150                  6                  4                293 
    ## fact_outpatient_rx    fact_claim_line 
    ##                311                683

``` r

raw_schema <- rel_schema(
  tables = tabs,
  roles = list(
    dim_patient        = "entity",
    dim_icd            = "lookup",
    dim_hospital       = "lookup",
    fact_admission     = "fact",
    fact_outpatient_rx = "fact",
    fact_claim_line    = "fact"
  ),
  pk = list(
    dim_patient        = "patient_id",
    dim_icd            = "icd_code",
    dim_hospital       = "hosp_id",
    fact_admission     = "admission_id",
    fact_outpatient_rx = "rx_id",
    fact_claim_line    = "claim_id"
  ),
  fks = list(
    rel_fk("fact_admission", "icd_code", "dim_icd", "icd_code"),
    rel_fk("fact_admission", "hosp_id", "dim_hospital", "hosp_id"),
    rel_fk("fact_admission", "patient_id", "dim_patient", "patient_id"),
    rel_fk("fact_outpatient_rx", "patient_id", "dim_patient", "patient_id"),
    rel_fk("fact_claim_line", "admission_id", "fact_admission", "admission_id"),
    rel_fk("fact_claim_line", "patient_id", "dim_patient", "patient_id",
           coherent_via = "fact_admission")
  ),
  auto_driver    = FALSE,
  fk_order       = "schema",
  sibling_bridge = "none"
)

raw_schema
```

    ## <rel_schema> 6 table(s); sibling_bridge: none 
    ##   - dim_patient    pk=(patient_id)  [entity]
    ##   - dim_icd        pk=(icd_code)  [lookup]
    ##   - dim_hospital   pk=(hosp_id)  [lookup]
    ##   - fact_admission pk=(admission_id)  [fact] -> dim_patient
    ##   - fact_outpatient_rx pk=(rx_id)  [fact] -> dim_patient
    ##   - fact_claim_line pk=(claim_id)  [fact] -> fact_admission

------------------------------------------------------------------------

## 2. Optimizing the Schema with `rel_optimize_schema()`

``` r

opt_schema <- rel_optimize_schema(
  raw_schema,
  auto_driver    = TRUE,
  fk_order       = "cmi",
  sibling_bridge = "sequential",
  sibling_order  = "auto_cmi",
  sibling_ctrl   = sibling_control(
    max_summary_cols = 8L,
    numeric_stats    = c("mean", "max"),
    include_mode     = TRUE
  ),
  cmi_alpha      = 0.6
)

opt_schema
```

    ## <rel_schema> 6 table(s); sibling_bridge: sequential 
    ##   - dim_hospital   pk=(hosp_id)  [lookup]
    ##   - dim_icd        pk=(icd_code)  [lookup]
    ##   - dim_patient    pk=(patient_id)  [entity]
    ##   - fact_admission pk=(admission_id)  [fact] -> dim_patient
    ##   - fact_claim_line pk=(claim_id)  [fact] -> fact_admission
    ##   - fact_outpatient_rx pk=(rx_id)  [fact] -> dim_patient
    ##   Sequential sibling chains:
    ##     * dim_patient: fact_admission -> fact_outpatient_rx

``` r

opt_schema$driver_scores$fact_admission[, c(
  "fk", "parent", "parent_role", "score_degree_nmi",
  "score_attr_nmi", "driver_score", "selected_driver"
)]
```

    ##           fk       parent parent_role score_degree_nmi score_attr_nmi
    ## 1 patient_id  dim_patient      entity                0     0.01871141
    ## 2   icd_code      dim_icd      lookup                1     0.10217314
    ## 3    hosp_id dim_hospital      lookup                1     0.09332159
    ##   driver_score selected_driver
    ## 1    0.5687423            TRUE
    ## 2    0.5021573           FALSE
    ## 3    0.4739733           FALSE

``` r

opt_schema$driver_scores$fact_claim_line[, c(
  "fk", "parent", "coherent_derived", "driver_score", "selected_driver"
)]
```

    ##             fk         parent coherent_derived driver_score selected_driver
    ## 1 admission_id fact_admission            FALSE      0.54939            TRUE
    ## 2   patient_id    dim_patient             TRUE         -Inf           FALSE

``` r

opt_schema$cmi_traces$fact_admission
```

    ##   step          child         fk       parent      role cmi_child_attrs
    ## 1    1 fact_admission patient_id  dim_patient    driver              NA
    ## 2    2 fact_admission    hosp_id dim_hospital secondary       0.2665302
    ## 3    3 fact_admission   icd_code      dim_icd secondary       0.1900196
    ##   cmi_other_fks cmi_score
    ## 1            NA        NA
    ## 2     0.3687746 0.3074280
    ## 3     0.0000000 0.1140118

``` r

opt_schema$sibling_plans$dim_patient$cmi_trace
```

    ##           hub step              spoke mean_ncmi_remaining_spokes
    ## 1 dim_patient    1     fact_admission                  0.7245968
    ## 2 dim_patient    2 fact_outpatient_rx                  0.0000000

------------------------------------------------------------------------

## 3. One-Call Synthesis with `synth_linked_auto()`

``` r

res_raw <- synth_linked(raw_schema, m = 2L, method = synth_method, seed = 101L)

res_opt <- synth_linked_auto(
  raw_schema,
  m              = 2L,
  method         = synth_method,
  sibling_bridge = "sequential",
  fk_order       = "cmi",
  verify_linkage = TRUE,
  seed           = 101L
)

res_opt$linkage_ok
```

    ## [1] TRUE

``` r

syn1 <- as.list(res_opt)[[1L]]
identical(names(syn1$dim_patient), names(tabs$dim_patient))
```

    ## [1] TRUE

``` r

clm_check <- merge(
  syn1$fact_claim_line[, c("claim_id", "admission_id", "patient_id")],
  syn1$fact_admission[, c("admission_id", "patient_id")],
  by = "admission_id",
  suffixes = c("_claim", "_adm")
)
mean(clm_check$patient_id_claim == clm_check$patient_id_adm)
```

    ## [1] 1

``` r

spoke_degree_cor <- function(db) {
  pk <- db$dim_patient$patient_id
  d_adm <- tabulate(match(db$fact_admission$patient_id, pk), nbins = length(pk))
  d_rx  <- tabulate(match(db$fact_outpatient_rx$patient_id, pk), nbins = length(pk))
  stats::cor(d_adm, d_rx)
}

c(
  real     = round(spoke_degree_cor(tabs), 3),
  raw_none = round(spoke_degree_cor(as.list(res_raw)[[1L]]), 3),
  opt_seq  = round(spoke_degree_cor(as.list(res_opt)[[1L]]), 3)
)
```

    ##     real raw_none  opt_seq 
    ##    0.668    0.041    0.358

------------------------------------------------------------------------

## 4. Four-Layer Relational Audit with `diagnose_relational()`

``` r

n_null_use <- if (run_long) 50L else 15L

diag_opt <- diagnose_relational(
  real        = opt_schema,
  syn         = res_opt,
  auto_oracle = TRUE,
  classifier  = clf_backend,
  n_null      = n_null_use,
  null_mode   = "permutation",
  k_folds     = 3L,
  max_hops    = 2L,
  seed        = 2026L
)

print(diag_opt, digits = 3L)
```

    ## flexsynth Relational Diagnosis
    ##   Tables: 6 | FK Edges: 6 | Replicates: 2 | Classifier: ranger | Null: permutation (B=50)
    ##   Calibrated Table Utility : mean = 0.954, min = 0.901 (weakest: fact_claim_line)
    ##   CardinalityShapeSim      : mean = 0.856, min = 0.667 | max orphan rate = 0.0000
    ##   C2ST-Agg (Multi-Table)   : mean AUC = 0.648 | mean fidelity = 0.703
    ##   Error Propagation Share  : mean rho_prop = 0.103
    ## 
    ## Per-Table Null-Calibrated Scorecard (worst -> best):
    ##               table n_real n_syn calibrated_utility marg_sim_cal assoc_sim_cal
    ##     fact_claim_line    683 677.5              0.901        0.925         1.000
    ##  fact_outpatient_rx    311 379.0              0.919        0.969         1.000
    ##      fact_admission    293 290.5              0.933        0.962         0.982
    ##         dim_patient    150 150.0              0.974        1.000         1.000
    ##        dim_hospital      4   4.0              1.000        1.000         1.000
    ##             dim_icd      6   6.0              1.000        1.000            NA
    ##  pmse_ratio c2st_auc c2st_p_perm bottleneck
    ##       3.315    0.620       0.020    HEALTHY
    ##       1.997    0.627       0.020    HEALTHY
    ##       2.186    0.590       0.029    HEALTHY
    ##       0.874    0.556       0.108    HEALTHY
    ##          NA    0.500       1.000    HEALTHY
    ##       2.742    0.500       1.000    HEALTHY
    ## 
    ## CardinalityShapeSimilarity (per FK edge):
    ##          parent              child cardinality_shape_similarity card_cal
    ##         dim_icd     fact_admission                        0.667    1.000
    ##    dim_hospital     fact_admission                        0.750    1.000
    ##     dim_patient fact_outpatient_rx                        0.863    0.928
    ##     dim_patient    fact_claim_line                        0.940    1.000
    ##  fact_admission    fact_claim_line                        0.958    1.000
    ##     dim_patient     fact_admission                        0.960    1.000
    ##  zero_child_abs_diff orphan_rate_syn p_perm
    ##                0.000               0  0.882
    ##                0.000               0  1.000
    ##                0.057               0  0.059
    ##                0.023               0  0.706
    ##                0.000               0  0.461
    ##                0.023               0  0.892
    ## 
    ## C2ST-Agg Multi-Table Discrimination:
    ##    parent_table n_child_features c2st_agg_auc c2st_agg_acc parent_only_auc
    ##     dim_patient              154        0.843        0.755           0.568
    ##  fact_admission               19        0.750        0.688           0.598
    ##    dim_hospital              117        0.500        0.500           0.500
    ##         dim_icd              117        0.500        0.500           0.500
    ##  delta_agg_auc c2st_agg_fidelity p_perm
    ##          0.274             0.315   0.02
    ##          0.152             0.499   0.02
    ##          0.000             1.000   1.00
    ##          0.000             1.000   1.00
    ## 
    ## Oracle-Parent vs. Synthetic-Parent Error Propagation Decomposition:
    ##         child_table                          parents e_total_composite
    ##     fact_claim_line       fact_admission+dim_patient             0.238
    ##  fact_outpatient_rx                      dim_patient             0.236
    ##      fact_admission dim_patient+dim_hospital+dim_icd             0.150
    ##  e_oracle_composite e_prop_composite propagation_share amplification_factor
    ##               0.178            0.061             0.255                1.307
    ##               0.224            0.012             0.054                0.637
    ##               0.178           -0.028             0.000                0.000
    ##               diagnosis
    ##  CHILD_MODEL_BOTTLENECK
    ##  CHILD_MODEL_BOTTLENECK
    ##  CHILD_MODEL_BOTTLENECK

``` r

plot(diag_opt, which = "all")
```

![Four-panel base-R relational diagnostic dashboard showing
null-calibrated per-table fidelity heatmap, FK
CardinalityShapeSimilarity bar chart, C2ST-Agg parent-only versus
aggregated AUC contrast, and oracle-parent versus synthetic-parent
stacked error propagation
decomposition.](order-and-stepwise-diagnostics_files/figure-html/plot-diagnose-relational-1.png)

### Decision Thresholds for Interpreting `diagnose_relational()`

[TABLE]

------------------------------------------------------------------------

## 5. Stepwise Table Addition & PASV Drag with `diagnose_stepwise()`

``` r

step_diag <- diagnose_stepwise(
  opt_schema,
  m            = if (run_long) 3L else 1L,
  method       = synth_method,
  compute_pasv = TRUE,
  n_perm       = if (run_long) 12L else 6L,
  seed         = 2026L
)

print(step_diag, digits = 3L)
```

    ## flexsynth Stepwise Diagnosis (m=3, method=cart, sibling_bridge=sequential, orders=12)
    ## 
    ## Stepwise Prefix Trajectory:
    ##  step        added_table   role linkage_ok u_local_added mean_cardinality_sim
    ##     1       dim_hospital lookup       TRUE         1.000                1.000
    ##     2            dim_icd lookup       TRUE         1.000                1.000
    ##     3        dim_patient entity       TRUE         0.953                1.000
    ##     4     fact_admission   fact       TRUE         0.923                0.789
    ##     5    fact_claim_line   fact       TRUE         0.898                0.810
    ##     6 fact_outpatient_rx   fact       TRUE         0.925                0.844
    ##  cross_spoke_sim u_join delta_u
    ##            1.000  1.000   0.000
    ##            1.000  1.000   0.000
    ##            1.000  0.992  -0.008
    ##            1.000  0.921  -0.071
    ##            1.000  0.921   0.000
    ##            0.848  0.901  -0.020
    ## 
    ## DAG-Admissible Priority-Aware Shapley (PASV) Table Drag:
    ##               table   role mean_position phi_pasv sd_across_orders min_delta_u
    ##      fact_admission   fact         4.667   -0.066            0.009      -0.075
    ##  fact_outpatient_rx   fact         4.000   -0.022            0.006      -0.034
    ##         dim_patient entity         2.000   -0.007            0.004      -0.010
    ##             dim_icd lookup         2.500    0.002            0.004       0.000
    ##        dim_hospital lookup         2.000    0.003            0.005       0.000
    ##     fact_claim_line   fact         5.833    0.012            0.009      -0.005
    ##  max_delta_u           quadrant
    ##       -0.044 INTRINSICALLY_HARD
    ##       -0.014 INTRINSICALLY_HARD
    ##        0.000      STABLE_ANCHOR
    ##        0.013      STABLE_ANCHOR
    ##        0.016      STABLE_ANCHOR
    ##        0.024      STABLE_ANCHOR

``` r

plot(step_diag)
```

![Two-panel base-R plot displaying the stepwise prefix table-addition
utility trajectory and DAG-admissible Priority-Aware Shapley Value
per-table
drag.](order-and-stepwise-diagnostics_files/figure-html/plot-stepwise-1.png)

------------------------------------------------------------------------

## 6. Auditing Topological Order Sensitivity with `compare_orders()`

``` r

ord_cmp <- compare_orders(
  opt_schema,
  max_orders = if (run_long) 12L else 4L,
  m          = if (run_long) 3L else 1L,
  method     = synth_method,
  seed       = 2026L
)

print(ord_cmp, digits = 4L)
```

    ## flexsynth Synthesis-Order Comparison (12 orders, m=3, sibling_bridge=sequential)
    ##   OSVI = 0.0150 (ROBUST) | Order-Gain = 0.0361 | All Linkage OK: TRUE
    ##   Recommended order: dim_patient -> fact_outpatient_rx -> dim_icd -> dim_hospital -> fact_admission -> fact_claim_line 
    ## 
    ##  order_id is_schema_default
    ##         8             FALSE
    ##        11             FALSE
    ##         9             FALSE
    ##        10             FALSE
    ##         3             FALSE
    ##         6             FALSE
    ##         7             FALSE
    ##        12             FALSE
    ##         5             FALSE
    ##         1              TRUE
    ##         4             FALSE
    ##         2             FALSE
    ##                                                                                        order_label
    ##  dim_patient -> fact_outpatient_rx -> dim_icd -> dim_hospital -> fact_admission -> fact_claim_line
    ##  dim_patient -> dim_hospital -> fact_outpatient_rx -> dim_icd -> fact_admission -> fact_claim_line
    ##  dim_patient -> fact_outpatient_rx -> dim_hospital -> dim_icd -> fact_admission -> fact_claim_line
    ##  dim_icd -> dim_hospital -> dim_patient -> fact_outpatient_rx -> fact_admission -> fact_claim_line
    ##  dim_hospital -> dim_icd -> dim_patient -> fact_outpatient_rx -> fact_admission -> fact_claim_line
    ##  dim_hospital -> dim_patient -> dim_icd -> fact_outpatient_rx -> fact_admission -> fact_claim_line
    ##  dim_patient -> dim_icd -> dim_hospital -> fact_outpatient_rx -> fact_admission -> fact_claim_line
    ##  dim_patient -> dim_icd -> fact_outpatient_rx -> dim_hospital -> fact_admission -> fact_claim_line
    ##  dim_hospital -> dim_patient -> dim_icd -> fact_admission -> fact_outpatient_rx -> fact_claim_line
    ##  dim_hospital -> dim_icd -> dim_patient -> fact_admission -> fact_claim_line -> fact_outpatient_rx
    ##  dim_hospital -> dim_patient -> dim_icd -> fact_admission -> fact_claim_line -> fact_outpatient_rx
    ##  dim_hospital -> dim_icd -> dim_patient -> fact_admission -> fact_outpatient_rx -> fact_claim_line
    ##  linkage_ok mean_table_utility mean_cardinality_sim cross_spoke_sim u_join
    ##        TRUE             0.9638               0.8534          0.9736 0.9326
    ##        TRUE             0.9628               0.8424          0.9924 0.9326
    ##        TRUE             0.9661               0.8386          0.9695 0.9285
    ##        TRUE             0.9611               0.8487          0.9565 0.9265
    ##        TRUE             0.9646               0.8266          0.9769 0.9257
    ##        TRUE             0.9626               0.8229          0.9809 0.9244
    ##        TRUE             0.9615               0.8189          0.9884 0.9241
    ##        TRUE             0.9628               0.8193          0.9707 0.9213
    ##        TRUE             0.9453               0.8527          0.8923 0.9070
    ##        TRUE             0.9448               0.8709          0.8296 0.8996
    ##        TRUE             0.9531               0.8341          0.8565 0.8981
    ##        TRUE             0.9431               0.8371          0.8693 0.8966
    ##    weakest_table
    ##  fact_claim_line
    ##   fact_admission
    ##   fact_admission
    ##   fact_admission
    ##   fact_admission
    ##   fact_admission
    ##   fact_admission
    ##   fact_admission
    ##  fact_claim_line
    ##  fact_claim_line
    ##  fact_claim_line
    ##  fact_claim_line

``` r

plot(ord_cmp)
```

![Horizontal bar chart comparing cumulative joined relational utility
across candidate topological synthesis orders alongside the
Order-Sensitivity Variance
Index.](order-and-stepwise-diagnostics_files/figure-html/plot-compare-orders-1.png)

### Interpreting `compare_orders()`

- **$`\mathrm{OSVI} \le 0.05`$ (`ROBUST`):** Keep
  `opt_schema$topo_order`.
- **$`0.05 < \mathrm{OSVI} \le 0.10`$ (`MODERATE_SENSITIVITY`):** Adopt
  `ord_cmp$recommended_order` ($`\pi^*`$) and validate with `m >= 5`.
- **$`\mathrm{OSVI} > 0.10`$ (`HIGH_ORDER_SENSITIVITY`):** Ensure
  `auto_driver = TRUE`, `fk_order = "cmi"`, and
  `sibling_bridge = "sequential"` are active, then inspect
  `diagnose_relational()$error_propagation`.
