# flexsynth

**Flexible synthetic data for nested, longitudinal and relational
multi-table data.**

`flexsynth` generates utility-oriented synthetic data for supported
flat, nested, longitudinal, and multi-table relational databases,
working **natively in long format** — no pivoting nested or longitudinal
data to wide. It supports general relational DAG schemas (**Star
`N:1`**, **Fan `1:N` + `1:M`**, **Snowflake chains**, **Associative
`M:N` bridges**, **3NF surrogate primary keys**, and **Coherent Diamond
DAGs**), **native zero-conversion temporal synthesis** (`Date`,
`POSIXct`, `POSIXlt`, `difftime`, and `hms`), automatic relational
schema optimization & 4-layer diagnostics
([`rel_optimize_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_optimize_schema.md),
[`synth_linked_auto()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked_auto.md),
[`diagnose_relational()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_relational.md),
[`diagnose_stepwise()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_stepwise.md),
[`compare_orders()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_orders.md)),
and pre-synthesis **feasibility & sample-size scanning**
([`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)).
Release `0.5.8` was validated across **12,000 unique open-source
datasets** (3 consecutive clean 1,000-dataset rounds with zero errors
and zero warnings).

It ships **two engines behind one interface**:

- **Track A — high-utility (default).** A sequential
  conditional-synthesis engine (CART, `ranger` random forests,
  conditional-inference trees, parametric methods, PMM,
  logistic/multinomial/Poisson regression) that models within-unit
  longitudinal dependence and cross-table relationships. No formal
  privacy guarantee; ships empirical utility and disclosure-risk
  diagnostics to inform review of a proposed release.
- **Track B — differentially private (opt-in).**
  `synth(..., privacy = dp_control(...))` and
  `synth_linked(..., privacy = dp_control(...))` implement
  **person-level** (ε, δ) mechanisms with exact Laplace L1 / Gaussian
  zCDP accounting and **fail closed** on unrecognised or unbounded
  non-public domains. A governed release still requires independent
  review of the privacy unit, public-domain assumptions, contribution
  caps, and selected mechanism.

> Synthetic data is **not** anonymisation, and Track A output must never
> be described as differentially private.

## Features

- **Supported structures, native long format.** Flat, nested /
  longitudinal (repeated visits), prefix-tree hierarchies
  (`~ id / visit / test`), and general acyclic multi-table schemas
  declared with
  [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md),
  [`rel_fk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_fk.md),
  [`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md),
  and
  [`as_rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/as_rel_schema.md)
  (Star `N:1`, Fan `1:N`+`1:M` + sum conservation, Snowflake,
  Associative `M:N` bridge, 3NF surrogate PKs, Diamond DAGs).
- **Native temporal & chronological synthesis.** Zero-conversion
  handling of `Date`, `POSIXct`, `POSIXlt`, `difftime`, and `hms`
  ([`temporal_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/temporal_control.md)),
  preserving timezone/units/sub-second precision, cyclical calendar
  conditioning, cross-column offset ordering
  (e.g. `discharge_date >= admit_date`), and fail-closed Track B
  differential privacy bounds.
- **Longitudinal dependence.** Learned rows-per-unit count model,
  initial-state model, and a lag-1 Markov transition model, so
  within-unit autocorrelation across visits is preserved.
  Subject-invariant baseline columns are synthesised once per unit and
  broadcast.
- **Linked & relational multi-table.** Parent-first topological
  generation with foreign keys sampled cleanly from synthetic parents
  (referential integrity by construction), zero-inflated
  children-per-parent counts, multi-parent lookups, and cross-table
  predictors.
  [`check_linkage()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_linkage.md)
  verifies key uniqueness and the absence of orphans.
- **Extensible methods.** `sample`, `cart`, `forest` (`ranger`),
  `ctree`, `norm`, `normrank`, `pmm`, `logreg`, `polyreg`, and `poisson`
  built in; add your own with
  [`register_method()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/register_method.md).
- **Constraints / temporal logic.**
  [`rule()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule.md)
  enforces row-wise or per-unit constraints (e.g. `dbp <= sbp`, monotone
  dates) by unit-grain rejection sampling, while
  [`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md)
  reconciles grouped totals across relational tables.
- **Pooled inference.**
  [`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md)
  (single-table and multi-table `synth_linked_result`) /
  [`synth_glm()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_glm.md)
  implement the published fully-synthetic variance rules (synthpop /
  Reiter) across `m` synthetic datasets.
  [`compare_estimates()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_estimates.md)
  scores real-vs-synthetic analyses by confidence-interval overlap.
- **Diagnostics & feasibility.**
  [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
  (traffic-light pre-flight sample-size, active-parent, multi-visit,
  missingness/blank-string, complete-case/overlap, and zero-data Track B
  DP SNR advisor with anti-upsampling safeguards),
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md)
  (marginal fit, correlation-matrix difference, categorical association
  via Cramer’s V, propensity pMSE, and `missingness`
  NA/blank/pattern-TVD fidelity),
  [`diagnose_relational()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_relational.md)
  (4-layer multi-table scorecard),
  [`diagnose_stepwise()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_stepwise.md),
  [`compare_orders()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_orders.md),
  and
  [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md)
  (replicated uniques, distance-to-closest-record, membership-inference
  AUC, and TCAP attribute-disclosure via `target =`).
- **Missing values & blank strings.** Track A defaults to
  `missingness = "preserve"` (companion indicator + observed-only value
  model) with opt-in `"impute"` (conditional draws, keeping 100%-`NA`
  columns `NA`). Track B defaults to `na_handling = "clamp"` with opt-in
  `na_handling = "bin"` (or a column-name vector) to reserve a dedicated
  DP-accounted `NA` cell decoded back to typed `NA`s. Blank/whitespace
  strings stay untouched unless `blank_as_na = TRUE` is explicitly set
  in
  [`synth_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_control.md)
  /
  [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md).
- **Native survival (`Surv`) outcomes.** Right-, left-, interval-,
  counting-process, and competing-risks
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) columns
  synthesize natively across Track A, Track B DP (with fail-closed
  public bounds), longitudinal, and linked tables (`metric = "km"`
  Kaplan–Meier distance in
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md),
  step KM plots, survival-aware DCR in
  [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md),
  and low-event checks in
  [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)),
  with zero non-base `Imports`.
- **Survey weights & IPF raking.** Track A accepts
  `synth_control(weights = ...)` (column name or positive vector) for
  weighted resampling and model fitting;
  `diagnose(..., weights = ..., syn_weights = ...)` scores weighted
  utility. Exported
  [`rake_weights()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rake_weights.md)
  calibrates any Track A or Track B synthetic table to public
  marginal/joint targets via iterative proportional fitting (with
  optional trimming and systematic PPS resampling).
- **Performance.** Optional `data.table` fast-path and parallel
  replicates (`synth_control(parallel = TRUE)`) with reproducible
  L’Ecuyer streams.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("lauyeehow1986-hub/Flexsynth")
```

The package installs with base-R dependencies. The default
`method = "cart"` requires the suggested `rpart` package; `ranger` /
`partykit` unlock additional tree methods, and `data.table` unlocks the
row-binding fast-path. Use `method = "sample"` when only base R is
available.

## Quick start

### Single nested / longitudinal table

``` r

library(flexsynth)

df <- data.frame(
  id    = rep(1:20, each = 2),
  visit = rep(1:2, times = 20),
  age   = rep(round(rnorm(20, 60, 8)), each = 2),
  sbp   = round(rnorm(40, 130, 15))
)

res <- synth(df, structure = ~ id / visit, method = "cart", seed = 1)
head(as.data.frame(res))
```

### Multiple linked tables, synthesised jointly

``` r

patients <- data.frame(id = 1:50, sex = sample(c("F", "M"), 50, TRUE))
adm <- do.call(rbind, lapply(patients$id, function(pid) {
  n <- 1 + rpois(1, 0.6)
  data.frame(id = pid, admission_id = seq_len(n), los = 1L + rpois(n, 3))
}))

res <- synth_linked(
  tables     = list(patients = patients, admissions = adm),
  structures = list(patients   = ~ id,
                    admissions = ~ id / admission_id),
  keys       = list(patients   = "id",
                    admissions = c("id", "admission_id")),
  seed = 1
)
syn <- as.list(res)
check_linkage(syn, keys = list(patients = "id",
                               admissions = c("id", "admission_id")))
```

### Pre-synthesis feasibility & sample-size check

``` r

# Track A: checks unique units, n/p ratio, longitudinal visits, and FK active parents
check_feasibility(df, structure = ~ id / visit)

# Track B DP zero-data metadata mode: evaluates cell SNR without touching real records
dp <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian", bins = 8, domain = "dp")
check_feasibility(data = NULL, n_units = 250, n_vars = 6, privacy = dp)
```

### Diagnostics and disclosure risk

``` r

syn <- as.data.frame(synth(df, structure = ~ id / visit, seed = 1))
analysis_vars <- c("age", "sbp")             # exclude generated structure keys
d <- diagnose(real = df, syn = syn, vars = analysis_vars)
plot(d)                                  # overlaid marginals
disclosure_risk(real = df, syn = syn, quasi = analysis_vars)
```

### Pooled inference from synthetic data

``` r

# Analyse all m synthetic sets with a published fully-synthetic pooling rule.
# A single set analysed naively generally under-states synthesis uncertainty.
res <- synth(df, structure = ~ id / visit, m = 10, seed = 1)
synth_glm(res, sbp ~ age)                 # pooled linear model
# any estimator works via pool_synth(res, function(d) <fit returning coef/vcov>)
```

### Opt into differential privacy (Track B)

``` r

dp <- dp_control(epsilon = 1, delta = 1e-6, mechanism = "gaussian",
                 bounds = list(visit = c(1, 2), age = c(18, 100), sbp = c(60, 240)))
dp_res <- synth(df, structure = ~ id, privacy = dp, seed = 1)
dp_res$privacy                           # the (ε, δ) accounting record
```

Track B supports three release shapes:

- a flat table (`~ id`);
- a longitudinal table (`~ id / visit`) using a bounded DP Markov model;
  and
- a tree-linked hierarchy via
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
  using the root entity as the privacy unit.

[`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md)
also exposes privately learned domains, cross-table conditioning,
higher-order transitions, adaptive marginal selection, Private-PGM
reconciliation, and AIM-style models. These controls trade statistical
fidelity, cell sparsity, runtime, and privacy budget; they are not
universally beneficial.

A governed DP release requires more than setting `epsilon`: define the
privacy unit and public domain assumptions, justify contribution caps,
retain the accounting record, review utility at the intended analysis
grain, and obtain independent privacy review. See
[`vignette("differential-privacy")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/differential-privacy.md)
for the supported combinations, accounting model, and limitations.

## Learn more

- **Package website:** <https://lauyeehow1986-hub.github.io/Flexsynth/>
- [`vignette("getting-started")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/getting-started.md)
  — getting started
- [`vignette("feasibility-and-sample-size")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/feasibility-and-sample-size.md)
  — pre-synthesis feasibility, sample-size advice, and Track B DP SNR
- [`vignette("valid-inference")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/valid-inference.md)
  — pooled inference and attribute-disclosure (TCAP)
- [`vignette("nested-longitudinal")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/nested-longitudinal.md)
  — repeated-measures data
- [`vignette("linked-cardiac")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/linked-cardiac.md)
  — multi-table linked synthesis
- [`vignette("star-and-fan-schemas")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/star-and-fan-schemas.md)
  — Star, Fan, Snowflake, Bridge & Diamond DAGs + native temporal
  synthesis
- [`vignette("order-and-stepwise-diagnostics")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/order-and-stepwise-diagnostics.md)
  — relational schema optimization, stepwise diagnostics, and
  synthesis-order auditing
- [`vignette("differential-privacy")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/differential-privacy.md)
  — Track B
- [`docs/roadmap.md`](https://github.com/lauyeehow1986-hub/Flexsynth/blob/main/docs/roadmap.md)
  — phased delivery and what’s next

## Data & privacy

Bundled example datasets are **fully synthetic** cardiac data (see
`data-raw/make_toy_cardiac.R`). No real patient data ships with this
package, and none should ever be committed.

## License

MIT © 2026 flexsynth authors
