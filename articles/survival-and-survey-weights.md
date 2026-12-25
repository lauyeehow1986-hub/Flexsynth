# Native Survival (\`Surv\`) Outcomes and Survey Weight Calibration

## Overview

Version `0.7.0` adds two core biostatistics and official-statistics
capabilities while preserving `flexsynth`’s base-R `Imports` purity:

1.  **Native
    [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) codec
    (P2):** Pass right-, left-, interval-, counting-process, or
    competing-risks `Surv` columns directly to
    [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md),
    [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
    [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md),
    [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md),
    and
    [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
    with zero manual unpacking.
2.  **Survey weights & IPF raking (P3):** Use
    `synth_control(weights = ...)` for Track A weighted synthesis and
    `diagnose(..., weights = ...)` for weighted evaluation, or call the
    exported
    [`rake_weights()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rake_weights.md)
    to calibrate any Track A or Track B synthetic table to public
    population control totals.

All examples below use **fully simulated** data — no real patient
records.

## Native `survival::Surv` synthesis & pooled Cox inference

``` r

n <- 200L
trt <- rbinom(n, 1L, 0.5)
age <- round(rnorm(n, 62, 9))
t_ev <- pmax(1, round(rexp(n, rate = exp(-4.2 + 0.65 * trt + 0.02 * (age - 60)))))
ev   <- rbinom(n, 1L, 0.72)

df_surv <- data.frame(
  id   = seq_len(n),
  age  = age,
  trt  = factor(trt, levels = c(0, 1), labels = c("ctrl", "trt")),
  surv = survival::Surv(t_ev, ev)
)

# Check feasibility (flags < 10 events if too sparse)
check_feasibility(df_surv, ~ id)$verdict
```

    ## [1] "FEASIBLE"

``` r

# Synthesise m = 3 replicates natively preserving Surv class & attributes
res_m <- synth(df_surv, ~ id, method = synth_method, m = 3L, seed = 101)
syn1 <- res_m$syn[[1L]]
class(syn1$surv)
```

    ## [1] "Surv"

``` r

attr(syn1$surv, "type")
```

    ## [1] "right"

``` r

# Pool Cox regression estimates across synthetic replicates
cox_fn <- function(d) survival::coxph(surv ~ trt + age, data = d)
pl_syn <- pool_synth(res_m, cox_fn)
compare_estimates(df_surv, res_m, cox_fn)
```

    ## <flexsynth_utility> real-vs-synthetic estimate comparison (synthetic pooled) 
    ##   CI overlap (1 = identical, <0 = disjoint) at 95%; std_diff = |est_real - est_syn| / se_real
    ##    term est_real est_syn overlap std_diff
    ##  trttrt   0.8322  0.8040   0.918    0.161
    ##     age   0.0148  0.0298   0.661    1.474
    ##   mean overlap: 0.789

[`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md)
automatically evaluates right-censored `Surv` outcomes using the maximum
absolute difference between Kaplan–Meier survival curves
(`metric = "km"`) and plots overlaid step curves with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html):

``` r

dg <- diagnose(df_surv, syn1, vars = c("age", "trt", "surv"))
dg$univariate
```

    ##   variable        type real_mean syn_mean   real_sd    syn_sd   distance metric
    ## 1      age     numeric    62.075 61.69400  8.260786  8.825677 0.08500000     ks
    ## 2      trt categorical        NA       NA        NA        NA 0.06000000    tvd
    ## 3     surv    survival    46.360 47.03674 50.741639 50.752894 0.08729968     km

``` r

plot(dg, vars = "surv")
```

![Kaplan-Meier survival curve comparison (real vs
synthetic).](survival-and-survey-weights_files/figure-html/surv-diagnose-1.png)

Kaplan-Meier survival curve comparison (real vs synthetic).

### Track B differentially private `Surv` synthesis

Track B expands `Surv` columns into status factors and numeric
time/duration components, applying exact $`(\varepsilon, \delta)`$-DP
accounting and failing closed whenever `domain = "public"` omits bounds:

``` r

dp_surv <- dp_control(
  epsilon    = 3.0,
  delta      = 1e-5,
  mechanism  = "gaussian",
  dependence = "tree",
  bins       = 6L,
  domain     = "public",
  bounds     = list(age = c(30, 95), surv = c(0, 400))
)
res_dp_surv <- synth(df_surv, ~ id, privacy = dp_surv, seed = 202)
syn_dp_surv <- as.data.frame(res_dp_surv)
class(syn_dp_surv$surv)
```

    ## [1] "Surv"

``` r

res_dp_surv$privacy
```

    ## <dp_accounting> Track B differential privacy
    ##   guarantee : (epsilon = 3 , delta = 1e-05 )-DP, person level
    ##   mechanism : gaussian (rho = 0.173 zCDP) 
    ##   model     : tree over 3 variables  
    ##   marginals : 10 (measured under composed budget)
    ##   noise     : Gaussian sd 5.369 per cell  
    ##   row cap   : 1 per person  
    ##   bin edges : public (public bounds; no budget spent)

## Track A survey-weighted synthesis

When sampling weights represent a target population, pass a column name
or positive numeric vector via `synth_control(weights = ...)`. Weights
drive unit resampling, tree/GLM fitting, and leaf donor sampling:

``` r

nw <- 240L
stratum <- factor(rep(c("under", "over"), each = nw / 2L),
                  levels = c("under", "over"))
score <- ifelse(stratum == "under", rnorm(nw, 40, 8), rnorm(nw, 70, 8))
sw <- ifelse(stratum == "under", 4, 1)

df_w <- data.frame(id = seq_len(nw), stratum = stratum, score = score, sw = sw)

res_w <- synth(
  df_w, ~ id, method = synth_method,
  tuning = synth_control(weights = "sw"),
  seed = 303
)
syn_w <- as.data.frame(res_w)

# Compare unweighted vs weighted diagnostics against the weighted real target
diagnose(df_w, syn_w, vars = c("stratum", "score"))$univariate[, c("variable", "metric", "distance")]
```

    ##   variable metric  distance
    ## 1  stratum    tvd 0.3083333
    ## 2    score     ks 0.2958333

``` r

diagnose(df_w, syn_w, vars = c("stratum", "score"), weights = "sw")$univariate[, c("variable", "metric", "distance")]
```

    ##   variable metric    distance
    ## 1  stratum    tvd 0.008333333
    ## 2    score     ks 0.034166667

## Post-synthesis IPF raking with `rake_weights()`

For Track B DP synthetic data, **input weights are rejected**
(per-person weights would violate unweighted sensitivity accounting).
Instead, calibrate synthetic output post-hoc against **public**
population margins via
[`rake_weights()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rake_weights.md)
— pure budget-free post-processing:

``` r

n_r <- 300L
pop_df <- data.frame(
  id      = seq_len(n_r),
  sex     = factor(sample(c("F", "M"), n_r, TRUE, prob = c(0.40, 0.60)), levels = c("F", "M")),
  age_grp = factor(sample(c("18-39", "40-64", "65+"), n_r, TRUE, prob = c(0.25, 0.50, 0.25)),
                   levels = c("18-39", "40-64", "65+"))
)

dp_pop <- dp_control(epsilon = 3.0, delta = 1e-5, mechanism = "gaussian")
syn_dp <- synth(pop_df, ~ id, privacy = dp_pop, seed = 404)

# Public target control proportions
targets <- list(
  sex     = c(F = 0.52, M = 0.48),
  age_grp = c("18-39" = 0.30, "40-64" = 0.45, "65+" = 0.25)
)

rk <- rake_weights(syn_dp, targets, floor = 0.3, cap = 3.0)
summary(rk)
```

    ## <flexsynth_raked>
    ##   rows         : 298 (resampled: FALSE)
    ##   converged    : TRUE (3 iter, max rel err: 4.80e-07)
    ##   Kish n_eff   : 292.3 (DEFF: 1.02)
    ##   weight range : [0.820, 1.231] (sum: 298.0)
    ## 
    ## Margin: sex
    ##  cell target achieved    rel_error
    ##     F 154.96 154.9601 4.428984e-07
    ##     M 143.04 143.0399 4.798066e-07
    ## 
    ## Margin: age_grp
    ##   cell target achieved    rel_error
    ##  18-39   89.4     89.4 0.000000e+00
    ##  40-64  134.1    134.1 0.000000e+00
    ##    65+   74.5     74.5 1.907497e-16

``` r

# Produce an unweighted calibrated table via systematic PPS resampling
cal_df <- as.data.frame(rake_weights(syn_dp, targets, resample = TRUE, n = 300L, seed = 505))
prop.table(table(cal_df$sex))
```

    ## 
    ##    F    M 
    ## 0.52 0.48

## Further reading

- [`vignette("valid-inference")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/valid-inference.md)
  — pooled inference across `m` synthetic replicates
- [`vignette("feasibility-and-sample-size")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/feasibility-and-sample-size.md)
  — pre-synthesis feasibility, missingness, and blank strings
- [`vignette("differential-privacy")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/differential-privacy.md)
  — Track B mechanisms and exact budget accounting
