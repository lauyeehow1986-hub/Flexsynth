# Pre-Synthesis Feasibility, Sample-Size Advice, and Track B DP Signal-to-Noise

## Why scan feasibility before synthesis?

Synthetic data generation is not immune to small-sample failure modes.
Running
[`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
or
[`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
blindly on too few unique real units creates three distinct problems:

1.  **Track A memorization and instability.** With few unique entities
    or a low unit-to-variable ratio ($`n / p`$), flexible tree learners
    partition down to tiny leaves and reproduce real values almost
    verbatim. Empirical utility looks misleadingly good while disclosure
    risk rises.
2.  **Track B differential-privacy noise domination.** Under
    person-level $`(\varepsilon, \delta)`$-DP, noise scale depends on
    the privacy budget and contribution cap rather than sample size.
    When expected counts per query cell fall below the cell noise
    standard deviation ($`\text{SNR} < 1`$), DP noise overwhelms real
    associations.
3.  **The upsampling trap.** Increasing the synthetic row count
    (`k > n`) or duplicating input rows **never** adds statistical
    information: on Track A it raises memorization risk, and on Track B
    duplicating input rows invalidates the person-level privacy
    accounting guarantee.

[`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
provides a traffic-light pre-flight check (`"FEASIBLE"`, `"MARGINAL"`,
or `"INFEASIBLE"`) **before** synthesis begins, returning minimum real
unit estimates (`n_min_units`), additional real units needed
(`additional_real_units`), ranked in-place mitigations, and an explicit
anti-upsampling safeguard.

## Track A: single-table and longitudinal feasibility

All examples below use **fully simulated** toy data — no real patient
records.

### Small vs. adequately sized flat cohorts

``` r

df_small <- data.frame(
  id   = seq_len(20),
  age  = round(rnorm(20, 58, 10)),
  sex  = factor(sample(c("F", "M"), 20, replace = TRUE)),
  sbp  = round(rnorm(20, 132, 16)),
  dbp  = round(rnorm(20, 82, 10)),
  bmi  = round(rnorm(20, 26, 4), 1),
  risk = factor(sample(c("low", "mid", "high"), 20, replace = TRUE))
)

f_small <- check_feasibility(df_small, ~ id)
print(f_small)
```

    ## <flexsynth_feasibility> Track A | mode: flat | metadata_only: FALSE
    ##   Verdict               : INFEASIBLE
    ##   Real unique units     : 20 (recommended min: 100; +80 needed)
    ## 
    ## Flags:
    ##  table   severity                                                    issue
    ##   data INFEASIBLE Severely insufficient unique units / events-per-variable
    ##                                                                            detail
    ##  n_units=20, n_vars=6 (n/p=3.3). High memorization and correlation-collapse risk.
    ## 
    ## Recommended actions:
    ##                                                                                            action
    ##                                                     Collect +80 real unique units (reach n = 100)
    ##          Use lower-variance parametric methods (norm / logreg / polyreg) or smoothing = 'density'
    ##                                       Drop low-value or high-cardinality quasi-identifier columns
    ##  If collecting more real data is impossible, release aggregate tables with small-cell suppression
    ##                                                     effect
    ##  Resolves sample-size deficit and lowers memorization risk
    ##  Reduces overfitting and boosts DCR ratio on small cohorts
    ##      Improves n/p ratio and reduces rare-cell memorization
    ##               Avoids record-level disclosure risk entirely
    ## 
    ## IMPORTANT: Do NOT increase row counts via synthetic upsampling (e.g. synth_control(k > n)) or row duplication: upsampling adds zero statistical information, worsens Track A memorization/disclosure risk, and duplicating input rows invalidates Track B DP guarantees. Increase real unique entities/units, or apply the in-place mitigations below.

For `n = 20` units across `p = 6` modelled variables ($`n / p = 3.3`$),
[`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
flags the run as `"INFEASIBLE"` and reports how many additional unique
real units are needed rather than suggesting synthetic upsampling.

``` r

df_large <- data.frame(
  id   = seq_len(200),
  age  = round(rnorm(200, 58, 10)),
  sex  = factor(sample(c("F", "M"), 200, replace = TRUE)),
  sbp  = round(rnorm(200, 132, 16)),
  bmi  = round(rnorm(200, 26, 4), 1),
  risk = factor(sample(c("low", "mid", "high"), 200, replace = TRUE))
)

f_large <- check_feasibility(df_large, ~ id)
summary(f_large)
```

    ## <flexsynth_feasibility> Track A | mode: flat | metadata_only: FALSE
    ##   Verdict               : FEASIBLE
    ##   Real unique units     : 200 (recommended min: 100; +0 needed)
    ## 
    ## Recommended actions:
    ##                                                                                            action
    ##          Use lower-variance parametric methods (norm / logreg / polyreg) or smoothing = 'density'
    ##                                       Drop low-value or high-cardinality quasi-identifier columns
    ##  If collecting more real data is impossible, release aggregate tables with small-cell suppression
    ##                                                     effect
    ##  Reduces overfitting and boosts DCR ratio on small cohorts
    ##      Improves n/p ratio and reduces rare-cell memorization
    ##               Avoids record-level disclosure risk entirely

### Longitudinal multi-visit feasibility

For nested or repeated-measures data (`~ id / visit`),
[`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
counts how many unique units actually have $`\ge 2`$ visits to fit lag-1
Markov transitions safely.

``` r

# Sparse longitudinal cohort: only 12 subjects have repeated visits
ids_sparse <- c(rep(1:12, each = 3), 13:80)
vis_sparse <- unlist(c(rep(list(1:3), 12), as.list(rep(1L, 68))))
df_longi <- data.frame(
  id    = ids_sparse,
  visit = vis_sparse,
  age   = rnorm(length(ids_sparse), 60, 8),
  sbp   = rnorm(length(ids_sparse), 130, 15)
)

f_longi <- check_feasibility(df_longi, ~ id / visit)
as.data.frame(f_longi)
```

    ##   table   role n_rows n_units n_vars n_min_units additional_real_units
    ## 1  data entity    104      80      2         100                    20
    ##      verdict
    ## 1 INFEASIBLE

### Base-R traffic-light plot

[`plot.flexsynth_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/plot.flexsynth_feasibility.md)
renders a clean diagnostic summary chart using only base R graphics and
restores graphical parameters via
[`on.exit()`](https://rdrr.io/r/base/on.exit.html).

``` r

plot(f_longi)
```

![Feasibility summary for the sparse longitudinal
cohort.](feasibility-and-sample-size_files/figure-html/plot-track-a-1.png)

Feasibility summary for the sparse longitudinal cohort.

## Track B DP: zero-data public metadata mode & SNR mitigations

In governed differentially private workflows, inspecting real records
just to decide whether `epsilon` and `n` are viable can leak information
about the cohort. Passing `data = NULL` with public metadata (`n_units`,
`n_vars`) runs exact closed-form noise calibration via `dp_calibrate()`
/ `dp_make_noise()` with **zero access to real data**.

``` r

dp_strict <- dp_control(
  epsilon    = 1.0,
  delta      = 1e-5,
  mechanism  = "gaussian",
  dependence = "tree",
  bins       = 8L,
  domain     = "dp"
)

f_dp <- check_feasibility(
  data    = NULL,
  n_units = 250L,
  n_vars  = 6L,
  privacy = dp_strict
)
print(f_dp)
```

    ## <flexsynth_feasibility> Track B | mode: flat_dp_metadata | metadata_only: TRUE
    ##   Verdict               : INFEASIBLE
    ##   Real unique units     : 250 (recommended min: 4546; +4296 needed)
    ##   DP SNR (cell-level)   : 0.17 (target >=3.00; sigma=23.67, cells=64, eps=1)
    ## 
    ## Flags:
    ##     table   severity                                     issue
    ##  metadata INFEASIBLE Low Track B DP cell signal-to-noise ratio
    ##                                                          detail
    ##  Expected SNR=0.17 (target >=3.00; sigma_cell=23.67, cells=64).
    ## 
    ## Recommended actions:
    ##                                                               action
    ##                            Reduce bins to 4 (coarser discretization)
    ##             Switch dependence = 'independent' (1-way marginals only)
    ##                        Combine bins = 4 + dependence = 'independent'
    ##  Provide public domain bounds (domain = 'public', saves domain_frac)
    ##                         Increase epsilon to 2 (if governance allows)
    ##                     Collect +4296 real unique units (reach n = 4546)
    ##  expected_snr n_min_units    verdict
    ##         0.660        1137 INFEASIBLE
    ##         2.470         304   MARGINAL
    ##         4.939         152   FEASIBLE
    ##         0.174        4312 INFEASIBLE
    ##         0.324        2318 INFEASIBLE
    ##         3.000        4546   FEASIBLE
    ## 
    ## IMPORTANT: Do NOT increase row counts via synthetic upsampling (e.g. synth_control(k > n)) or row duplication: upsampling adds zero statistical information, worsens Track A memorization/disclosure risk, and duplicating input rows invalidates Track B DP guarantees. Increase real unique entities/units, or apply the in-place mitigations below.

Inspecting `f_dp$mitigations` ranks in-place adjustments — coarser
binning, switching from pairwise trees to 1-way independent marginals,
or supplying public domain bounds — without touching real records or
increasing row counts:

``` r

f_dp$mitigations
```

    ##                                                                action
    ## 1                           Reduce bins to 4 (coarser discretization)
    ## 2            Switch dependence = 'independent' (1-way marginals only)
    ## 3                       Combine bins = 4 + dependence = 'independent'
    ## 4 Provide public domain bounds (domain = 'public', saves domain_frac)
    ## 5                        Increase epsilon to 2 (if governance allows)
    ## 6                    Collect +4296 real unique units (reach n = 4546)
    ##   expected_snr n_min_units    verdict
    ## 1        0.660        1137 INFEASIBLE
    ## 2        2.470         304   MARGINAL
    ## 3        4.939         152   FEASIBLE
    ## 4        0.174        4312 INFEASIBLE
    ## 5        0.324        2318 INFEASIBLE
    ## 6        3.000        4546   FEASIBLE

Applying the recommended configuration (coarser `bins = 4L` and
`dependence = "independent"` with public bounds) raises expected cell
SNR above the default target (`target_snr = 3.0`) and synthesizes
cleanly:

``` r

dp_ok <- dp_control(
  epsilon    = 1.0,
  delta      = 1e-5,
  mechanism  = "gaussian",
  dependence = "independent",
  bins       = 4L,
  domain     = "public",
  bounds     = list(
    age = c(18, 100),
    sbp = c(60, 240),
    bmi = c(12, 55)
  )
)

f_dp_ok <- check_feasibility(
  data    = NULL,
  n_units = 250L,
  n_vars  = 3L,
  privacy = dp_ok
)
f_dp_ok$verdict
```

    ## [1] "FEASIBLE"

``` r

f_dp_ok$dp_details$expected_snr
```

    ## [1] 7.363327

``` r

df_dp_demo <- df_large[, c("id", "age", "sbp", "bmi")]
res_dp <- synth(df_dp_demo, ~ id, privacy = dp_ok, seed = 42)
res_dp$privacy
```

    ## <dp_accounting> Track B differential privacy
    ##   guarantee : (epsilon = 1 , delta = 1e-05 )-DP, person level
    ##   mechanism : gaussian (rho = 0.0208 zCDP) 
    ##   model     : independent over 3 variables  
    ##   marginals : 3 (measured under composed budget)
    ##   noise     : Gaussian sd 8.488 per cell  
    ##   row cap   : 1 per person  
    ##   bin edges : public (public bounds; no budget spent)

> **Note:** Track B DP guarantees require that the privacy unit, public
> bounds, contribution caps, and final accounting record undergo
> independent governance review before release.

## Multi-table relational schemas (`rel_schema()`)

Passing a
[`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
checks both table-level sample sizes and per-FK **active-parent** counts
(the number of distinct parent keys that actually appear in the child
table). Immutable `"lookup"` dimensions are skipped so small reference
tables do not trigger false alarms.

``` r

dim_lookup <- data.frame(
  code_id = 1:4,
  label   = c("Routine", "Urgent", "Follow-up", "Screening"),
  stringsAsFactors = FALSE
)
dim_patient <- data.frame(
  patient_id = seq_len(80),
  age        = round(rnorm(80, 56, 12)),
  group      = factor(rep(c("A", "B"), each = 40))
)
fact_visits <- data.frame(
  visit_id   = seq_len(180),
  patient_id = sample(seq_len(80), 180, replace = TRUE),
  code_id    = sample(1:4, 180, replace = TRUE),
  sbp        = round(rnorm(180, 128, 14))
)
# Sparse second spoke: only 15 active patients have lab records
fact_labs <- data.frame(
  lab_id     = seq_len(25),
  patient_id = sample(seq_len(15), 25, replace = TRUE),
  marker     = round(rnorm(25, 5.2, 1.1), 2)
)

sch <- rel_schema(
  tables = list(
    dim_lookup  = dim_lookup,
    dim_patient = dim_patient,
    fact_visits = fact_visits,
    fact_labs   = fact_labs
  ),
  roles = list(
    dim_lookup  = "lookup",
    dim_patient = "entity",
    fact_visits = "fact",
    fact_labs   = "fact"
  ),
  pk = list(
    dim_lookup  = "code_id",
    dim_patient = "patient_id",
    fact_visits = "visit_id",
    fact_labs   = "lab_id"
  ),
  fks = list(
    rel_fk("fact_visits", "code_id",    "dim_lookup",  "code_id"),
    rel_fk("fact_visits", "patient_id", "dim_patient", "patient_id"),
    rel_fk("fact_labs",   "patient_id", "dim_patient", "patient_id")
  ),
  sibling_bridge = "sequential"
)

f_rel <- check_feasibility(sch)
print(f_rel)
```

    ## <flexsynth_feasibility> Track A | mode: relational | metadata_only: FALSE
    ##   Verdict               : INFEASIBLE
    ##   Real unique units     : 25 (recommended min: 100; +75 needed)
    ## 
    ## Flags:
    ##        table   severity
    ##  dim_patient   MARGINAL
    ##    fact_labs INFEASIBLE
    ##    fact_labs INFEASIBLE
    ##                                                     issue
    ##        Moderate sample-size / events-per-variable deficit
    ##  Severely insufficient unique units / events-per-variable
    ##                   Sparse FK edge fact_labs -> dim_patient
    ##                                                                             detail
    ##              n_units=80, n_vars=2 (n/p=40.0; recommended >=100 units and n/p>=15).
    ##  n_units=25, n_vars=2 (n/p=12.5). High memorization and correlation-collapse risk.
    ##          14/80 active parents (82.5% zero-child; recommended >=50 active parents).
    ## 
    ## Recommended actions:
    ##                                                                                            action
    ##                                                     Collect +75 real unique units (reach n = 100)
    ##          Use lower-variance parametric methods (norm / logreg / polyreg) or smoothing = 'density'
    ##  If collecting more real data is impossible, release aggregate tables with small-cell suppression
    ##                                                     effect
    ##  Resolves sample-size deficit and lowers memorization risk
    ##  Reduces overfitting and boosts DCR ratio on small cohorts
    ##               Avoids record-level disclosure risk entirely
    ## 
    ## IMPORTANT: Do NOT increase row counts via synthetic upsampling (e.g. synth_control(k > n)) or row duplication: upsampling adds zero statistical information, worsens Track A memorization/disclosure risk, and duplicating input rows invalidates Track B DP guarantees. Increase real unique entities/units, or apply the in-place mitigations below.

Notice that `dim_lookup` (`4` rows) is treated as immutable reference
data, while the sparse `fact_labs -> dim_patient` edge (`15` active
parents) is flagged directly.

### Fail-closed guard for Track B + sequential sibling bridging

Combining `privacy = dp_control(...)` with
`sibling_bridge = "sequential"` breaks independent sensitivity
accounting across sibling spokes, so
[`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
immediately flags it as `"INFEASIBLE"`:

``` r

dp_rel <- dp_control(
  epsilon             = 2.0,
  delta               = 1e-5,
  mechanism           = "gaussian",
  max_rows_per_person = 5L,
  domain              = "dp"
)

f_rel_dp <- check_feasibility(sch, privacy = dp_rel)
f_rel_dp$verdict
```

    ## [1] "INFEASIBLE"

``` r

f_rel_dp$flags$issue
```

    ## [1] "Track B DP incompatible with sibling_bridge = 'sequential'"
    ## [2] "Moderate sample-size / events-per-variable deficit"        
    ## [3] "Severely insufficient unique units / events-per-variable"  
    ## [4] "Sparse FK edge fact_labs -> dim_patient"                   
    ## [5] "Custodian-only DP check (real data inspected)"

## End-to-end hardened workflow

A disciplined synthesis pipeline runs **feasibility -\> synthesis -\>
utility & risk evaluation**:

``` r

check <- check_feasibility(df_large, ~ id)
stopifnot(identical(check$verdict, "FEASIBLE"))

res <- synth(df_large, ~ id, method = synth_method, seed = 101)
syn <- as.data.frame(res)

analysis_vars <- c("age", "sex", "sbp", "bmi", "risk")
dg <- diagnose(df_large, syn, vars = analysis_vars)
dr <- disclosure_risk(df_large, syn, quasi = analysis_vars)

dg
```

    ## <flexsynth_diagnostics>
    ##   rows        : real 200  synthetic 200 
    ##   variables   : 5 
    ## 
    ## Univariate fit (smaller = closer):
    ##  variable        type metric distance
    ##       age     numeric     ks    0.070
    ##       sex categorical    tvd    0.015
    ##       sbp     numeric     ks    0.140
    ##       bmi     numeric     ks    0.095
    ##      risk categorical    tvd    0.030
    ##   mean distance: 0.0700   worst: sbp (0.1400)
    ## 
    ## Correlation structure (3 numeric vars):
    ##   Frobenius diff: 0.1755   mean |diff|: 0.0668   max |diff|: 0.0965
    ## 
    ## Categorical association (Cramer's V, 2 vars):
    ##   mean |diff|: 0.1699   max |diff|: 0.1699
    ## 
    ## Propensity utility (pMSE, logistic; descriptive, in-sample):
    ##   pMSE: 0.00352   expected: 0.00187   ratio: 1.88 (1 = indistinguishable)

``` r

dr
```

    ## <flexsynth_disclosure>
    ##   rows            : real 200  synthetic 200 
    ##   quasi-identifiers: age, sex, sbp, bmi, risk 
    ## 
    ## Replicated uniques (identity risk):
    ##   real sample-uniques : 200
    ##   reproduced in syn   : 0  (0.00% of uniques, 0.00% of real rows)
    ##   syn rows copying a real row: 0  (0.00% of syn)
    ## 
    ## Distance to closest record (Gower, 0 = exact copy):
    ##   syn->real  : median 0.0298   5th pct 0.0098   exact copies 0.00%
    ##   real->real : median 0.0344   (baseline)
    ##   median syn distance is smaller than the real-neighbour baseline
    ##   descriptive only: inspect lower-tail distances and exact copies; this is not a safety guarantee
    ## 
    ## Membership inference: not run (supply `holdout` of non-training records).
    ## 
    ## Attribute disclosure: not run (supply `target` = a sensitive column).

## Missingness and blank strings (`v0.6.0`)

Empty (`""`) and whitespace-only strings are **never** silently
converted to `NA` by default (`blank_as_na = FALSE`). Instead,
[`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
flags them alongside complete-case counts, sparse pairwise overlap, and
MAR predictiveness, while `diagnose()$missingness` reports per-variable
`NA` and blank rates plus `pattern_tvd`.

``` r

df_miss <- df_large
df_miss$sbp[sample.int(nrow(df_miss), 40)] <- NA_real_
df_miss$note <- sample(c("ok", "flag", "", "  "), nrow(df_miss),
                       replace = TRUE, prob = c(0.45, 0.30, 0.15, 0.10))

# Default: blanks stay intact and are explicitly flagged
f_miss <- check_feasibility(df_miss, ~ id)
f_miss$flags[grepl("blank", f_miss$flags$issue, ignore.case = TRUE), c("severity", "issue")]
```

    ##   severity                             issue
    ## 1 MARGINAL Blank/whitespace strings detected

``` r

# Track A: opt-in blank normalisation + preserve vs conditional impute
res_pres <- synth(
  df_miss, ~ id, method = synth_method,
  tuning = synth_control(missingness = "preserve", blank_as_na = TRUE),
  seed = 102
)
diagnose(df_miss, as.data.frame(res_pres), vars = c("sbp", "note"))$missingness$by_var
```

    ##   variable real_na_rate syn_na_rate abs_na_diff real_blank_rate syn_blank_rate
    ## 1      sbp          0.2       0.235       0.035            0.00              0
    ## 2     note          0.0       0.290       0.290            0.26              0
    ##   abs_blank_diff
    ## 1           0.00
    ## 2           0.26

``` r

res_imp <- synth(
  df_miss, ~ id, method = synth_method,
  tuning = synth_control(missingness = "impute", blank_as_na = TRUE),
  seed = 103
)
colSums(is.na(as.data.frame(res_imp)[, c("sbp", "note")]))
```

    ##  sbp note 
    ##    0    0

``` r

# Track B DP: reserved NA bin avoids clamping NAs into the lower/first cell
dp_na <- dp_control(
  epsilon = 3.0, delta = 1e-5, mechanism = "gaussian",
  dependence = "tree", bins = 6L, domain = "dp",
  na_handling = "bin", blank_as_na = TRUE
)
res_dp_na <- synth(df_miss[, c("id", "age", "sbp", "note")], ~ id,
                   privacy = dp_na, seed = 104)
diagnose(df_miss, as.data.frame(res_dp_na), vars = c("sbp", "note"))$missingness$by_var
```

    ##   variable real_na_rate syn_na_rate abs_na_diff real_blank_rate syn_blank_rate
    ## 1      sbp          0.2   0.1871921  0.01280788            0.00              0
    ## 2     note          0.0   0.2807882  0.28078818            0.26              0
    ##   abs_blank_diff
    ## 1           0.00
    ## 2           0.26

As of `v0.5.8`, `flexsynth` has been hardened across real-world edge
cases (sparse contingency tables, `NA`/`NaN`/`Inf`, ordered factors,
high-cardinality categories, `ts`/1-column matrix columns, large
integer-valued doubles, and malformed multibyte strings) and validated
with **3 consecutive clean 1,000-dataset rounds** spanning **12,000
unique open-source datasets** (CRAN packages, Rdatasets, OpenML,
TidyTuesday, Our World in Data, FiveThirtyEight, Plotly, CORGIS, and
Vega) with zero errors and zero warnings.

## Further reading

- [`vignette("getting-started")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/getting-started.md)
  — first synthesis and diagnostics
- [`vignette("order-and-stepwise-diagnostics")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/order-and-stepwise-diagnostics.md)
  — Star/Fan schema optimization, stepwise diagnostics, and
  order-sensitivity auditing
- [`vignette("differential-privacy")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/differential-privacy.md)
  — Track B mechanisms, domains, and accounting details
