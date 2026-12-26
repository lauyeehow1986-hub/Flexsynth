# Changelog

## flexsynth 0.7.4

### Bug fixes

Hardening patch from the Round 23 1,000-dataset open-source validation
sweep (`999/1,000` passed across US/EU Socrata and OpenML datasets):

- **`logreg_draw()` / `polyreg_draw()` / `poisson_draw()`
  (`R/methods.R`):** Added `glm_safe_predict()` fallback computing
  `fit$family$linkinv(X %*% beta)` directly when IRLS leaves non-finite
  entries in `fit$qr$qr` on completely separated rank-deficient
  collinear factors (e.g. Socrata `data.bloomington.in.gov__t5xf-ggw6`),
  preventing
  [`stats::predict.glm()`](https://rdrr.io/r/stats/predict.glm.html)
  from aborting inside `qr.default(tR)` with
  `NA/NaN/Inf in foreign function call (arg 1)`.

## flexsynth 0.7.3

### Bug fixes

Hardening patch from the Round 21 1,000-dataset open-source validation
sweep (`999/1,000` passed across Socrata and OpenML `in_preparation`
datasets):

- **`ctree_fit()` / `ctree_draw()` (`R/methods.R`):** Added
  order-preserving affine rescaling (`scale_ctree_num()` /
  `apply_ctree_num_scale()`) for `double` predictors whose minimum
  magnitude causes
  [`inum::inum()`](https://rdrr.io/pkg/inum/man/inum.html)’s floor
  tolerance (`sqrt(.Machine$double.eps)`) to vanish into `xmin`
  (e.g. 2-value 12-digit numeric IDs in Socrata
  `www.datos.gov.co__scz9-f8ud`), preventing `interval.numeric()` from
  aborting with `'breaks' are not unique`.

## flexsynth 0.7.2

### Performance

Hardening patch from the Round 19 1,000-dataset open-source validation
sweep (`998/1,000` passed across Socrata and OpenML `in_preparation`
datasets; 2 `ctree` stalls `> 45s` on Socrata
`data.cityofnewyork.us__mdcw-n682` and `data.nola.gov__hp7u-i9hf`):

- **`ctree_fit()` (`R/methods.R`):** Tightened unordered response
  cardinality cap from `20L` to `12L` (top 11 + `".flexsynth_other"`)
  and adaptive predictor cap from `16L` to `8L` when
  `nlevels(resp) >= 8L` (else `12L`) during
  [`partykit::ctree()`](https://rdrr.io/pkg/partykit/man/ctree.html)
  fitting, eliminating `> 45s` `O((Ky * Kx)^3)` covariance pseudoinverse
  stalls on multi-column high-cardinality categorical tables while still
  sampling original uncollapsed values from terminal leaves.

## flexsynth 0.7.1

### Bug fixes

Hardening patch from the Round 17 1,000-dataset open-source validation
sweep (`998/1,000` passed across Socrata and OpenML `in_preparation`
datasets):

- **`nn_distance()` (`R/distance.R`):** Coerces `"numeric"` (including
  32-bit `integer`) columns to `double` via
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) before computing
  `abs(bv - av) / s$range`, preventing
  `NAs produced by integer overflow` warnings and silent
  DCR/membership-AUC distortion on wide-range 32-bit integer columns
  (e.g. signed hash IDs spanning `[-2.02e9, +1.59e9]` in Socrata
  `data.ny.gov__qwti-3ybe`).

## flexsynth 0.7.0

### New features

- **Native
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) codec
  (P2, zero non-base `Imports`):** Added internal `R/surv-codec.R`
  supporting right-, left-, counting-process (preserving strict
  `stop > start`), interval-censored, and competing-risks
  (`mstate`/`mright`/`mcounting`) `Surv` columns natively across Track A
  flat/longitudinal/linked synthesis,
  [`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md)
  with
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html),
  Track B DP (expanding `bounds[[surv]]` vectors or component lists
  while failing closed under `domain = "public"` when missing),
  `missingness = "preserve" | "impute"`,
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md)
  (base-R Kaplan–Meier `metric = "km"` and step KM plots),
  [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md),
  and
  [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
  (`< 10` observed events warning). Added `survival` to `Suggests`.
- **Track A survey weights & exported
  [`rake_weights()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rake_weights.md)
  IPF raking (P3):** Added `synth_control(weights = ...)` (column name
  or finite strictly positive numeric vector) wired through unit
  resampling, CART/forest/ctree weighted fitting and leaf donor draws,
  and weighted `norm`/`pmm`/`logreg`/`polyreg`/`poisson` models. Track B
  DP fails closed when `tuning$weights` is supplied. Exported
  [`rake_weights()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rake_weights.md)
  (with [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), and
  [`weights()`](https://rdrr.io/r/stats/weights.html) S3 methods) for
  Deming–Stephan iterative proportional fitting on 1-way
  proportions/counts and multi-way contingency targets, with
  `[floor, cap]` trimming, Kish `n_eff`/`DEFF`, and Kitagawa systematic
  PPS resampling (`resample = TRUE`) as budget-free post-processing for
  Track B. Added `weights` and `syn_weights` arguments to
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md).
- **New vignette:** Added `vignettes/survival-and-survey-weights.Rmd`
  ([`litedown::html_format`](https://rdrr.io/pkg/litedown/man/html_format.html))
  and updated `_pkgdown.yml` and `README.md`.

### Bug fixes

- **`forest_fit()` (`R/methods.R`):** Avoided double-weighting
  observations in the `rpart` fallback after weighted bootstrap
  resampling.
- **`norm_fit()` (`R/methods.R`) / `fill_columns()`
  (`R/engine-cart.R`):** Coerced
  [`tapply()`](https://rdrr.io/r/base/tapply.html) unit-weight summaries
  with [`as.numeric()`](https://rdrr.io/r/base/numeric.html) so 1D
  arrays never trigger `non-conformable arrays` in `Xc * sw`.

## flexsynth 0.6.0

### New features

- **Explicit blank-string handling (`blank_as_na = FALSE` default):**
  Added byte-safe internal helpers `is_blank_string()` and
  `normalise_blank_strings()` (`R/missingness.R`, `useBytes = TRUE` for
  malformed UTF-8 safety). Empty (`""`) and whitespace-only strings are
  never silently mutated by default; they are always reported by
  [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
  and `diagnose()$missingness`. Setting `blank_as_na = TRUE` in
  [`synth_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_control.md)
  or
  [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md)
  converts blank strings in plain character and factor
  (unordered/ordered) columns to typed `NA` (dropping blank factor
  levels) prior to modelling / DP domain discovery, without touching
  immutable `"lookup"` tables.
- **Track B DP reserved `NA` bin (`dp_control(na_handling = ...)`):**
  Added `na_handling = "clamp"` (default, backward-compatible), `"bin"`,
  or a character vector of column names (plus `blank_as_na = FALSE`)
  across flat (`laplace`/`gaussian`, `tree`/`independent`,
  `adaptive`/`aim`), longitudinal (`~ id / visit`), and linked DP
  ([`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)).
  Reserving `na_cell = n_obs + 1L` in `dp_domain_column()`,
  `dp_encode()`, and `dp_decode()` prevents `NA`s from spiking at `lo`
  or level `1L`, preserves `other_cell` for non-`NA` unseen strings
  under DP set-union, keeps fail-closed `domain = "public"` guards
  intact, and decodes back to typed `NA`s under exact `(epsilon, delta)`
  accounting.
- **Track A missingness mode (`synth_control(missingness = ...)`):**
  Added `missingness = c("preserve", "impute")` (plus
  `blank_as_na = FALSE`) wired through flat, longitudinal, and linked
  Track A synthesis. `"preserve"` retains companion-indicator
  missingness reproduction; `"impute"` draws conditional values fitted
  on observed rows only while keeping 100%-`NA` columns `NA`.
- **Single-table missingness diagnostics (`diagnose()$missingness`):**
  Added `missingness_diagnostics()` reporting `by_var` (`real_na_rate`,
  `syn_na_rate`, `abs_na_diff`, `real_blank_rate`, `syn_blank_rate`,
  `abs_blank_diff`), `mean_abs_na_diff`, `max_abs_na_diff`,
  `mean_abs_blank_diff`, `max_abs_blank_diff`, `real_complete_rate`,
  `syn_complete_rate`, and `pattern_tvd`, with a compact
  [`print()`](https://rdrr.io/r/base/print.html) summary when `NA`s or
  blanks are present.
- **Feasibility missingness & DP `NA`-bin checks
  ([`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)):**
  Added `$missingness_summary` (per-column `NA`/blank counts & rates,
  complete-case count/rate, minimum pairwise overlap, and
  MAR-predictiveness hints at association `>= 0.25`), blank-string / low
  complete-case / sparse pairwise-overlap flags, Track B
  `na_handling = "clamp"` warning when real `NA`s are present, and
  `effective_bins = bins + 1L` in `.feas_dp_metrics()` when
  `na_handling == "bin"`.

### Bug fixes

- **`cart_fit()` (`R/engine-cart.R`):** Aligned the stored training
  target vector `y` with `train_leaves(fit)` via `fit$na.action` when
  [`rpart::rpart()`](https://rdrr.io/pkg/rpart/man/rpart.html) drops
  rows with missing target or all-missing predictors, eliminating
  `data length is not a multiple of split variable` warnings inside
  `draw_from_leaves()`.

## flexsynth 0.5.9

### Documentation

- Added the CRAN-grade `litedown` vignette
  `vignettes/feasibility-and-sample-size.Rmd` covering
  [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
  across Track A flat and longitudinal cohorts, Track B DP zero-data
  public metadata mode (`data = NULL`) with ranked SNR mitigations,
  multi-table
  [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  active-parent and fail-closed DP checks, base-R traffic-light plots,
  and anti-upsampling safeguards.
- Updated `README.md` and `_pkgdown.yml` to highlight `v0.4.0`
  relational optimization/4-layer diagnostics, `v0.5.0` feasibility
  scanning, `v0.5.1`–`v0.5.8` hardening (validated across 12,000 unique
  open-source datasets), and link both
  [`vignette("feasibility-and-sample-size")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/feasibility-and-sample-size.md)
  and
  [`vignette("order-and-stepwise-diagnostics")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/order-and-stepwise-diagnostics.md).

## flexsynth 0.5.8

### Bug fixes

Hardening patches from the Round 9 1,000-dataset open-source validation
sweep (`998/1,000` passed, `0` warnings, `2` encoding errors on `v0.5.7`
across TidyTuesday CSVs):

- **`ctree_fit()` / `prune_linear_predictors()` (`R/methods.R`):** Uses
  byte-safe `nchar(..., type = "bytes", allowNA = TRUE)` with
  `na.rm = TRUE`, preventing `invalid multibyte string` errors on
  non-UTF-8/malformed categorical strings.
- **[`plot.flexsynth_diagnostics()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/plot.flexsynth_diagnostics.md)
  (`R/diagnose.R`):** Transliterates display labels safely via
  `iconv(..., to = "ASCII", sub = "?")` before
  `gsub(..., useBytes = TRUE)` and `nchar(..., type = "bytes")`,
  eliminating `input string ... is invalid` errors on raw non-UTF-8 CSV
  labels during PDF plotting.
- **`diagnose_relational.R`:** Adds `useBytes = TRUE` to
  [`gsub()`](https://rdrr.io/r/base/grep.html) when constructing safe
  categorical level indicator names.

## flexsynth 0.5.7

### Bug fixes

Hardening patch from the Round 8 1,000-dataset open-source validation
sweep (`998/1,000` passed, `1` CSV-truncation harness warning, `1`
package error on `v0.5.6` across OpenML and TidyTuesday):

- **`ctree_fit()` (`R/methods.R`):** Drops constant predictors (`< 2`
  unique finite/non-`NA` values) before calling
  [`partykit::ctree()`](https://rdrr.io/pkg/partykit/man/ctree.html),
  preventing
  [`inum::interval()`](https://rdrr.io/pkg/inum/man/interval.html)
  `'breaks' are not unique` errors on huge-magnitude constant doubles
  (e.g., `2.018e13` where `xmin - tol == xmin` in IEEE-754 arithmetic).

## flexsynth 0.5.6

### Bug fixes

Hardening patches from the Round 7 1,000-dataset open-source validation
sweep (`996/1,000` passed, `2` warnings, `2` failures on `v0.5.5` across
OpenML datasets):

- **`ctree_fit()` (`R/methods.R`):** Drops all-`NA` / non-finite-only
  predictor columns before calling
  [`partykit::ctree()`](https://rdrr.io/pkg/partykit/man/ctree.html)
  (preventing
  [`inum::interval()`](https://rdrr.io/pkg/inum/man/interval.html)
  `invalid number of intervals` errors), short-circuits all-singleton
  unordered categorical targets (`max(tab) <= 1L`) to marginal leaf
  sampling, and recodes ultra-long factor response labels
  (`nchar > 120`) to short internal tokens during fitting (preventing
  `model.matrix(~ response - 1)` `term names will be truncated` warnings
  while still drawing original uncollapsed values from leaves).
- **[`plot.flexsynth_diagnostics()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/plot.flexsynth_diagnostics.md)
  (`R/diagnose.R`):** Replaces control characters (`[[:cntrl:]]+`, e.g.,
  tabs/newlines) with spaces and truncates display labels at 40
  characters for
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html),
  preventing `font width unknown for character 0x09` warnings on
  PDF/cp1252 devices.

## flexsynth 0.5.5

### Bug fixes & performance

Performance hardening patch from the Round 6 1,000-dataset open-source
validation sweep (`v0.5.4` stalled inside C LAPACK `dqrls` on wide
OpenML tables with `> 4,600` combined categorical dummy levels):

- **`pmse_diagnostics()` (`R/diagnose.R`):** Collapses categorical
  columns with `> 32` combined levels to the top 31 most frequent levels
  plus `".flexsynth_other"` before fitting the propensity logistic/CART
  model, eliminating multi-minute LAPACK
  [`glm()`](https://rdrr.io/r/stats/glm.html) stalls on high-cardinality
  real datasets.
- **`norm_fit()` / `glm_prep_design()` / `prune_linear_predictors()`
  (`R/methods.R`):** Caps unordered categorical predictor cardinality at
  `max_levels = 32L` (top 31 + `".flexsynth_other"`) before
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  and [`stats::glm()`](https://rdrr.io/r/stats/glm.html), matching
  `prep_predictors()`’s unseen-level alignment sentinel while keeping
  original uncollapsed values intact in draws.

## flexsynth 0.5.4

### Bug fixes

Hardening patch from the Round 5 1,000-dataset open-source validation
sweep (`999/1,000` passed, `1` warning, `0` failures on `v0.5.3` across
local CRAN, Rdatasets, and OpenML):

- **`prune_linear_predictors()` (`R/methods.R`):** Drops categorical
  predictors whose observed levels include ultra-long free-text/blob
  strings (`nchar > 120`), preventing
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  `term names will be truncated` warning storms and excessive
  dummy-matrix expansion in linear/GLM synthesisers (`norm`, `normrank`,
  `pmm`, `logreg`, `polyreg`, `poisson`).

## flexsynth 0.5.3

### Bug fixes

Hardening patches from the Round 4 1,000-dataset open-source validation
sweep (`996/1,000` passed, `2` warnings, `2` failures on `v0.5.2`; Round
3 passed `1,000/1,000`):

- **`ctree_fit()` (`R/methods.R`):** Drops unused factor levels
  (`droplevels(x)`) before calling
  [`partykit::ctree()`](https://rdrr.io/pkg/partykit/man/ctree.html) so
  `model$xref` matches the levels kept in `fit$data`, eliminating
  `factor ... has new levels` errors when `proper = TRUE` bootstrap
  resampling omits a rare level.
- **`norm_fit()` / `norm_continuous()` / `pmm_fit()` / `pmm_draw()`
  (`R/methods.R`):** Filters to finite rows (`finite_rows()`) across
  numeric targets and predictors and clamps non-finite/negative residual
  variance `s2` to `0`, preventing
  [`qr()`](https://rdrr.io/r/base/qr.html)
  `NA/NaN/Inf in foreign function call` errors and
  [`rnorm()`](https://rdrr.io/r/stats/Normal.html) `NAs produced`
  warnings when data contains `Inf`/`-Inf`.
- **`dp_infer_domain()` / `dp_decode()` (`R/dp-domain.R`):** Bounds
  integer-type detection and `storage.mode(val) <- "integer"` coercion
  to the 32-bit signed integer range (`abs(x) <= .Machine$integer.max`),
  preventing `NAs introduced by coercion to integer range` warnings and
  silent `NA` corruption on large integer-valued doubles (e.g.,
  timestamp/ID integers).

## flexsynth 0.5.2

### Bug fixes

Hardening patches from the Round 2 1,000-dataset open-source validation
sweep (`998/1,000` passed on `v0.5.1`; both findings fixed):

- **[`plot.flexsynth_diagnostics()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/plot.flexsynth_diagnostics.md)
  (`R/diagnose.R`):** Returns invisibly when `vars` selects zero
  columns, filters numeric columns with
  [`is.finite()`](https://rdrr.io/r/base/is.finite.html), and renders a
  clean `"Insufficient non-NA values"` panel instead of crashing
  [`stats::density()`](https://rdrr.io/r/stats/density.html) when real
  or synthetic columns have `< 2` finite values (or empty categorical
  vectors).
- **`logreg_fit()` / `logreg_draw()` (`R/methods.R`):** Checks observed
  non-NA levels
  ([`droplevels()`](https://rdrr.io/r/base/droplevels.html)) instead of
  declared levels so subsetted binary factors with unused levels work
  seamlessly (preserving all declared levels and
  [`is.ordered()`](https://rdrr.io/r/base/factor.html) in draws), and
  gracefully falls back to `p_marg` when `proper = TRUE` bootstrap
  resampling yields a single class.

## flexsynth 0.5.1

### Bug fixes

Hardening patches from the Round 1 1,000-dataset open-source validation
sweep (`984/1,000` passed on `v0.5.0`; all 16 findings traced and
fixed):

- **`cramers_v()` (`R/diagnose.R`):** Filtered zero-sum rows and columns
  from contingency tables before
  [`stats::chisq.test()`](https://rdrr.io/r/stats/chisq.test.html) and
  guarded `nrow < 2`, `ncol < 2`, `n <= 1`, and non-finite
  statistics/denominators, preventing
  `at least one entry of 'x' must be positive` errors on sparse or
  disjoint categorical columns.
- **`smooth_draw()` (`R/methods.R`):** Filtered to finite entries
  (`is.finite(val)`) before calling
  [`stats::bw.nrd0()`](https://rdrr.io/r/stats/bandwidth.html), guarded
  `< 3` finite values and empty finite `yref`, and preserved `NA`/`NaN`
  slots and integer storage.
- **Ordered-factor preservation & high-cardinality `contr.poly` guard
  (`R/methods.R`, `R/engine-cart.R`):** Preserved
  `ordered = is.ordered(...)` in `logreg_draw()`, `polyreg_draw()`, and
  `prep_predictors(..., levels_from = ...)`, preventing `rpart`
  `.checkMFClasses` type-mismatch errors; demoted `> 12`-level ordered
  factors to unordered factors inside `prune_linear_predictors()` before
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  to prevent [`contr.poly()`](https://rdrr.io/r/stats/contrast.html)
  overflow.
- **1-column matrix & `ts` S3 column handling (`R/engine-cart.R`,
  `R/methods.R`, `R/diagnose.R`):** Coerced 1-column matrix/array
  columns (e.g. [`scale()`](https://rdrr.io/r/base/scale.html) /
  `nmatrix.1`) and [`stats::ts`](https://rdrr.io/r/stats/ts.html)
  columns to plain vectors in `prep_predictors()`, `fit_var()`,
  `univariate_diagnostics()`, and `pmse_diagnostics()`, preventing
  `rpart` `"nmatrix.1"` mismatches and `[<-.ts`
  `only replacement of elements is allowed` errors during
  [`rbind()`](https://rdrr.io/r/base/cbind.html).
- **High-cardinality categorical targets in `cart_fit()`
  (`R/engine-cart.R`):** Short-circuited all-singleton unordered targets
  (`max(tab) <= 1L`) to marginal leaf sampling, collapsed `> 20`-level
  unordered categorical targets to top 19 + `".flexsynth_other"` during
  tree fitting (matching `ctree_fit()`, while still drawing uncollapsed
  original values from leaves), and tightened multi-class predictor
  collapsing to `max_levels = 12L`, eliminating long `rpart`
  split-search stalls.
- **Explicit rejection of multi-column matrix/array columns
  (`R/utils.R`):** `validate_synth_inputs()` now stops with a clear,
  actionable message when `data` contains multi-column matrix/array
  columns (such as
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html)),
  instructing users to split them into atomic columns before calling
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md).

## flexsynth 0.5.0

### New features

- **Pre-synthesis feasibility & sample-size advisor
  ([`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)):**
  Adds a traffic-light pre-flight check (`"FEASIBLE"`, `"MARGINAL"`,
  `"INFEASIBLE"`) before calling
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  or
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
  with [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), and
  base-R [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  methods.
  - **Track A (flat, longitudinal, relational):** Flags small
    unique-unit counts (`n_units < 30` or `n/p < 5`), moderate deficits
    (`n_units < 100` or `n/p < 15`), missingness `> 30%`, rare
    categories (`< 5` rows), high cardinality, sparse longitudinal
    multi-visit counts (`< 20` / `< 50`), and sparse relational FK
    active-parent counts (`< 20` / `< 50`, skipping immutable `"lookup"`
    tables), returning `n_min_units` and `additional_real_units`.
  - **Track B DP closed-form SNR & zero-data metadata mode:** Reuses
    exact `dp_calibrate()` / `dp_make_noise()` scaling to compute
    per-cell `sigma_cell`, expected cell SNR, and `n_min_units` from
    public metadata
    (`data = NULL, n_units = ..., n_vars = ..., privacy = dp_control(...)`)
    with zero access to real records; emits a custodian-only notice when
    real data is passed, and flags
    `privacy + sibling_bridge = "sequential"` as `INFEASIBLE`.
  - **Anti-upsampling safeguard & quantified mitigations:** Explicitly
    warns against synthetic upsampling (`k > n`) or row duplication and
    proposes ranked in-place mitigations (coarser DP `bins`,
    `dependence = "independent"`, public bounds, lower contribution cap,
    parametric/smoothed Track A methods, or aggregate release).

### Bug fixes

- Fixed standalone [`source()`](https://rdrr.io/r/base/source.html)
  oracle generation inside `.default_flexsynth_oracle_generator()`
  (`R/diagnose_relational.R`) and updated
  `mcp/r_helpers/flexsynth_mcp_bridge.R` to prefer the installed
  `flexsynth` namespace before falling back to raw
  [`source()`](https://rdrr.io/r/base/source.html).
- Added workflow-level `concurrency` serialization (`pkgdown-gh-pages`)
  to `.github/workflows/pkgdown.yaml` and switched `R-CMD-check` macOS
  runner to `macos-15-intel`.

## flexsynth 0.4.0

### New features

- **4-layer relational diagnostics
  ([`diagnose_relational()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_relational.md)):**
  Adds null-calibrated per-table scorecards (marginal, association, pMSE
  ratio, C2ST AUC with Phipson-Smyth permutation p-values), per-FK
  `CardinalityShapeSimilarity` (with zero-child gap and orphan rate),
  multi-hop `C2ST-Agg` parent-vs-aggregated discrimination contrast, and
  oracle-parent vs. synthetic-parent error propagation decomposition
  (`UPSTREAM_PROPAGATION` vs. `CHILD_MODEL_BOTTLENECK`), plus
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), and
  4-panel base-R
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
- **Automatic driver scoring, CMI FK ordering & sequential
  sibling-summary conditioning (`rel_ordering.R`):** Adds
  [`sibling_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md),
  5-criterion
  [`score_driver_fks()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/score_driver_fks.md)
  (disqualifying `coherent_via` Diamond edges), greedy Miller-Madow
  conditional mutual-information FK ordering via
  [`order_fks_cmi()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/order_fks_cmi.md),
  and CMI-ordered sequential Fan sibling-spoke chains via
  [`order_siblings_cmi()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/order_siblings_cmi.md).
- **Upgraded
  [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md),
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
  and `synth_linked_result`:** Adds `auto_driver = TRUE`,
  `fk_order = "cmi"`, `sibling_bridge = "sequential"` (automatically
  enabling conditional count modeling on transient `..sib_*` summaries
  and stripping all helpers before return), fail-closed Track B DP guard
  for `sibling_bridge = "sequential"`, direct `synth_linked(schema)` /
  `synth_linked(schema = sch)` call support,
  [`as.list()`](https://rdrr.io/r/base/list.html) support for `m > 1`
  replicate collections, and full backward compatibility with v0.3.6
  schemas,
  [`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md),
  temporal types, and Track B DP.
- **High-level relational workflow wrappers (`rel_wrappers.R`):** Adds
  [`rel_optimize_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_optimize_schema.md),
  [`synth_linked_auto()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked_auto.md),
  [`diagnose_stepwise()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_stepwise.md)
  (stepwise prefix trajectory + DAG-admissible Priority-Aware Shapley
  Value drag with
  [`print()`](https://rdrr.io/r/base/print.html)/[`plot()`](https://rdrr.io/r/graphics/plot.default.html)),
  and
  [`compare_orders()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_orders.md)
  (topological linear extension comparison + Order-Sensitivity Variance
  Index `OSVI` with
  [`print()`](https://rdrr.io/r/base/print.html)/[`plot()`](https://rdrr.io/r/graphics/plot.default.html)).
- **Vignette & tests:** Adds
  `vignettes/order-and-stepwise-diagnostics.Rmd` (`litedown::vignette`)
  and 8 CRAN-safe `testthat` suites covering relational ordering,
  4-layer diagnostics, stepwise addition, order invariance, cross-spoke
  Star coupling, linked missingness parity, `dm` round-trips, and
  high-level wrappers.

## flexsynth 0.3.6

CRAN release: 2026-12-03

### Bug fixes

- Bounded unordered categorical response cardinality (`> 20` levels -\>
  top 19 + catch-all during tree construction only) in `ctree_fit()` to
  eliminate cubic $`O((K_y K_x)^3)`$ covariance hangs in
  [`partykit::ctree()`](https://rdrr.io/pkg/partykit/man/ctree.html) on
  high-cardinality targets (`vcd::Baseball` `name2`), while still
  sampling full uncollapsed original values from terminal leaves.
- Dropped unused factor response levels
  ([`droplevels()`](https://rdrr.io/r/base/droplevels.html)) and checked
  effective class count before setting predictor collapsing limits in
  `cart_fit()`, eliminating $`O(2^{K-1})`$`rpart()` C-level hangs when a
  3+ level factor target has only `<= 2` observed levels in a training
  subset (`caret::Sacramento` Star schema) while preserving all declared
  factor levels in synthetic draws.

## flexsynth 0.3.5

### Bug fixes

- Pruned 1-level / constant factor predictors (such as upstream
  missingness `.na_*` indicators on observed target rows or constant
  factors) via `prune_linear_predictors()` before
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) /
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  across `norm`, `normrank`, `pmm`, `logreg`, `polyreg`, and `poisson`
  (including clean intercept-only/marginal fallback and unseen-level
  pruning for GLMs), eliminating
  `contrasts can be applied only to factors with 2 or more levels`
  errors under mixed/parametric synthesis.
- Added `drop = TRUE` when grouping by unit/foreign-key identifiers in
  `synth_skeleton()`, `synthesise_once_conditional()`,
  `apply_constraints()`, `dp_contribution_bound()`,
  `reconcile_sum_rules()`, and `detect_monotone_temporal_cols()` so
  `factor` identifiers carrying unused levels never create phantom empty
  blocks (`replacement has 1 row, data has 0`).

## flexsynth 0.3.4

### Bug fixes & improvements

- Fixed `subscript out of bounds` crashes across all Track B DP engines
  (`dp_fit_model()`, adaptive/annealed, AIM, PGM reconciliation,
  GreedyBayes, longitudinal transitions/tensors, and cross-table linked
  fitters) whenever a child or constant/DP-set-union-collapsed column
  had a single bin (`nbin == 1L`): replaced
  `t(apply(..., 1L, dp_normalise))` dimension-dropping matrix transposes
  with a dimension-safe `dp_row_normalise()` helper.
- Extended DP set-union character category discovery (`domain = "dp"`,
  `delta > 0`) to longitudinal DP
  (`synth(..., structure = ~ id / visit, privacy = dp_control(...))`)
  with exact `(epsilon, delta)` composition accounting over shared
  `domain_frac`, matching flat DP while keeping fail-closed guards for
  `domain = "public"` and `delta = 0`.
- Fixed minor missing-space typography in `dp_classify_columns()`
  category/type error messages.

## flexsynth 0.3.3

### Bug Fixes & Stability Hardening

- Hardened `ctree_fit()` / `ctree_draw()` against
  [`partykit::ctree()`](https://rdrr.io/pkg/partykit/man/ctree.html)’s
  `>= 31`-level unordered split crash and combinatorial slowdown by
  collapsing high-cardinality unordered predictors via
  `prep_predictors(..., max_levels = 16L)`, dropping unused response
  factor levels before fitting, and adding a 1-class post-bootstrap
  short-circuit.

- Preserved the `"ordered"` S3 class for ordered factors (both modelled
  columns and longitudinal structural indices) across Track B
  differentially private synthesis (`dp_col_domain()`,
  `dp_decode_col()`, and `dp_index_as_position()`).

## flexsynth 0.3.2

### Bug Fixes & Edge-Case Hardening

- Enhanced `rel_fk(..., coherent_via = ...)` inside
  [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  to resolve either the intermediate parent table name or its
  foreign-key column name, and fail fast with an explicit error if an
  explicit `coherent_via` does not match any empirically consistent
  transitive Diamond path.

- Enabled Track B linked DP
  (`synth_linked(..., privacy = dp_control(...))`) when the root
  `"entity"` table references an immutable `"lookup"` dimension (e.g.,
  `dim_patient -> dim_center`) by promoting lookup-parented entity roots
  cleanly and preserving lookup key storage types.

- Silenced spurious
  `Dropped unused factor level(s) in dependent variable` warnings from
  [`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md)
  inside `forest_fit()` when fitting on subsampled factor targets, while
  retaining full factor levels on synthetic output.

## flexsynth 0.3.1

### Bug Fixes & Stability Hardening

- Fixed an `rpart` crash (`number of rows of matrices must match`) in
  `cart_fit()` and `fit_var()` whenever a target column (including
  1-level factors or longitudinal missingness indicators that are 100%
  observed at visit 1 and partially missing at follow-up visits, such as
  in [`survival::pbcseq`](https://rdrr.io/pkg/survival/man/pbcseq.html))
  has at most one unique non-missing value. Single-class targets now
  short-circuit cleanly without invoking classification tree splitting.

- Prevented exponential `2^(k - 1)` split hangs in `rpart` when
  high-cardinality unordered categorical columns are used as predictors
  (including cross-table predictors in linked Snowflake/Star/Bridge
  schemas) by lumping rare tail levels into `.flexsynth_other` inside
  `prep_predictors()` and mapping unseen levels consistently at
  `cart_apply()` time.

- Fixed a spurious `invalid factor level, NA generated` warning inside
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md)
  (`pmse_diagnostics()`) when stacking real and synthetic frames whose
  factor columns (such as regenerated `factor` unit IDs) carry distinct
  level sets; temporal columns are also normalised prior to
  [`rbind()`](https://rdrr.io/r/base/cbind.html).

## flexsynth 0.3.0

### Star, Fan, Snowflake, Bridge & Diamond Relational Schemas

- New declarative relational schema builder
  [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md),
  with
  [`rel_fk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_fk.md),
  [`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md),
  and
  [`as_rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/as_rel_schema.md)
  (supporting `dm` coercion when installed).
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  now supports 3NF surrogate primary keys, Star `N:1` multi-parent facts
  with immutable `"lookup"` dimensions and conditional assortative FK
  co-assignment, Snowflake multi-hop ancestor conditioning, associative
  `M:N` bridges, and deterministic Diamond foreign-key coherence.

- Fan schema chasm-trap fix
  (`rel_schema(..., sibling_bridge = "cluster")`): bottom-up per-parent
  sibling count and cluster summaries preserve cross-sibling
  correlations and correlated child counts.
  [`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md)
  enforces compositional parent-child sum conservation.

- Track B (DP)
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  now supports `rel_schema` with 0-sensitivity `"lookup"` dimensions,
  3NF surrogate primary keys, and Diamond FK coherence.

### Native Temporal & Chronological Synthesis

- Native zero-conversion support for `Date`, `POSIXct` (preserving
  `tzone`), `POSIXlt`, `difftime` (preserving `units`), `hms`, and
  `ITime` across Track A, Track B (DP),
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md),
  and
  [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md).

- New
  [`temporal_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/temporal_control.md)
  wired into
  [`synth_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_control.md)
  automatically detects intra-row chronological chains
  (`admit_date <= proc_date <= discharge_date`), longitudinal monotone
  waiting times, parent-interval bounds (`[0, 1]` containment), cyclical
  calendar predictors, and empirical resolution quantum snapping.

- Track B (DP) fail-closed domain enforcement:
  `Date`/`POSIXct`/`difftime`/`hms` columns are routed through accounted
  quantile/grid discretisation rather than unaccounted `character`
  fallback, and unrecognised S3 classes fail closed under
  `domain = "public"` / `"dp"`.

### Linked-Engine Parity, Methods & Multi-Table Inference

- [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  now supports MAR missingness indicators, `count_model = "conditional"`
  on child tables, auto-smoothing, and table-scoped
  `rule(..., table = )` constraints.

- `method = "forest"` now accelerates with `ranger` when installed
  (respecting `_R_CHECK_LIMIT_CORES_` thread caps) with bagged `rpart`
  fallback; added built-in `"pmm"`, `"logreg"`, `"polyreg"`, and
  `"poisson"` methods.

- [`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md)
  and
  [`compare_estimates()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_estimates.md)
  now support `synth_linked_result`,
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md)
  attaches `cross_table` child-count summaries, and
  [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md)
  supports `entity_join = TRUE`.

## flexsynth 0.2.1

CRAN release: 2026-09-02

### Statistical and disclosure-risk corrections

- Linked disclosure diagnostics now propagate a per-table holdout into
  each membership-inference analysis. Quasi-identifier row keys use
  collision-safe, length-prefixed encoding rather than delimiter
  concatenation.

- TCAP now compares key-conditioned attribution with the marginal
  attacker on the same covered records. The previous all-record marginal
  remains available as `baseline_unconditional`, and coverage / covered
  counts remain explicit.

- Logistic pMSE calibration now uses the fitted complete-case sample
  size and effective model rank. The correlation diagnostic now reports
  the true full-matrix Frobenius norm rather than the norm of one
  triangle.

- Custom pooled-analysis variances are aligned by term name.
  Non-numeric, non-finite, negative, duplicated or mismatched estimate /
  variance contracts now fail explicitly, as do estimate comparisons
  with no common terms.

### Documentation and release engineering

- README, package metadata, vignettes and help now distinguish
  descriptive diagnostics from safety guarantees and published pooling
  rules from universal inferential validity. The supported structural
  scope and external governance checks for a differentially private
  release are stated explicitly.

- Source builds exclude repository and check artifacts. Release metadata
  and CRAN helpers now target 0.2.1, and CI includes R-devel and
  oldrel-1 on Ubuntu in addition to release R on Ubuntu, macOS and
  Windows.

## flexsynth 0.2.0

### New features

- **Pooled inference from synthetic data.**
  [`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md)
  fits an analysis on each of the `m` synthetic datasets and combines
  the results with a standard error that accounts for between-synthesis
  variation, which an analysis of a single synthetic dataset cannot
  estimate. Two fully-synthetic combining rules are provided (`rule=`):
  the large-sample synthpop estimators of Raab, Nowok & Dibben (2016)
  (default, matching `synthpop::summary.fit.synds`) and the classic
  Reiter (2003) estimator. The analysis may be any model with
  [`coef()`](https://rdrr.io/r/stats/coef.html)/[`vcov()`](https://rdrr.io/r/stats/vcov.html)
  methods or a plain `list(estimate=, variance=)`.
  [`synth_glm()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_glm.md)
  is a convenience wrapper for the linear / generalised-linear case.
  `population_inference` toggles between population- and sample-level
  standard errors. Track B (DP) results are refused (DP inference must
  additionally account for the noise). The `synth_result` now records
  whether `proper` synthesis was used, which selects the correct
  variance formula.

- **Missing-data model.** A Track A variable that contains `NA`s is now
  split into a companion *missingness indicator* — a factor synthesised
  in sequence just before the variable — plus the value itself, whose
  model is fitted on the observed rows only. Missing entries are
  placeholder-imputed for the variable’s role as a *predictor* so
  missingness never cascades into fully-observed downstream variables,
  and the synthesised indicator drives which rows are set back to `NA`.
  This preserves both the missingness rate and its association with the
  other variables (e.g. values missing more often for older subjects).
  The indicator columns are stripped from the returned data. Applies to
  single-table \[synth()\]; linked children and Track B are unchanged
  for now.

- **Attribute-disclosure measure (TCAP).**
  `disclosure_risk(..., target = )` now reports the Target Correct
  Attribution Probability (Taub, Elliot et al.): how well an attacker
  who knows a record’s quasi-identifier keys can read a sensitive
  `target` off the synthetic data, against a marginal-only baseline
  (`lift` = the excess). This is the governance-facing complement to the
  existing identity and membership measures. For a linked input it is
  assessed on the table that holds the target.

- **Continuous variables are smoothed by default.**
  `synth_control(smoothing)` now defaults to **auto**: numeric variables
  that look continuous (more than 20 distinct values) are
  kernel-smoothed, so their CART draws are no longer confined to the
  observed values — improving marginal realism and reducing exact-value
  replication (an identity-disclosure vector). Low-cardinality numeric
  codes are left alone. This changes single-table \[synth()\] output
  versus 0.1.x; set `smoothing = FALSE` (now accepted, along with
  `"none"`) to restore the previous behaviour. `TRUE` / `"density"`
  still smooth every numeric column.

- **DP longitudinal noise guidance.**
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  with `dp_control(longitudinal = ...)` now warns when a child’s
  transition histogram will be swamped by the DP noise, so its
  within-unit autocorrelation would not survive. The transition
  sensitivity is `path_cap[parent] * (branching_cap - 1)`, so a deep
  hierarchy, a large branching cap, fine `bins`, or a small `epsilon`
  all inflate the noise; the warning names the table and points to the
  knobs (lower `max_rows_per_person`, raise `epsilon`, use fewer bins).
  The warning is a console diagnostic for the data holder and is never a
  released quantity.

- **Specific-utility comparison.**
  [`compare_estimates()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_estimates.md)
  fits the same analysis on the real and synthetic data and reports, per
  term, the confidence-interval overlap (Karr et al.) and the
  standardised difference of the estimates — the analysis-specific “does
  my regression come out the same?” utility, complementing the general
  marginal / pMSE views of
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md).
  Pools a multi-dataset result.

- **Categorical association view in
  [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md).**
  A Cramer’s V association-matrix comparison is now reported alongside
  the numeric correlation view, so dependence between factor variables
  is checked, not just numeric-numeric.

- **Covariate-conditional row counts.**
  `synth_control(count_model = "conditional")` synthesises subject-level
  covariates first and draws each unit’s number of rows from a CART
  model of size on those covariates, so a dependence such as “sicker
  patients have more visits” is preserved. `"marginal"` (default) keeps
  the previous covariate-independent size resampling. Takes effect only
  for nested data with subject-level covariates.

### Bug fixes

- **`method = "norm"` / `"normrank"` no longer crash on missing data.**
  The linear-model fit dropped `NA` rows via
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) while
  keeping the full-length response, causing
  `"'qr' and 'y' must have the same number of rows"`. The fit now uses
  complete cases, and prediction propagates a missing value where a
  synthetic predictor is itself missing rather than erroring. (A
  dedicated missingness *model* remains future work.)

## flexsynth 0.1.2

- Documentation:
  [`?synth_linked`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  previously stated, as flat limitations, that under differential
  privacy (Track B) cross-table statistical conditioning “is not
  preserved” and within-table longitudinal structure “is not modelled”.
  That text predated the `dp_control(cross_table = ...)` and
  `dp_control(longitudinal = ...)` opt-ins, which do model both
  (parent-conditioned child variables and a within-unit DP Markov
  trajectory over a child’s repeated rows), and so understated the
  package. The roxygen now documents the default (own within-table
  marginals; exchangeable rows) and both opt-ins accurately. Behaviour
  is unchanged.

## flexsynth 0.1.1

- **Bug fix: `method = "ctree"` on a bare `character` target.** The
  `partykit` conditional-inference-tree method fitted the tree with the
  raw response column, which tripped `partykit:::.y2infl()` with
  “unknown response class” whenever the synthesised column was a plain
  `character` vector (`rpart`-backed `cart` tolerated it, so this only
  surfaced under `ctree`). The response is now coerced to a factor for
  the fit while draws still return the original values. This was caught
  by win-builder R-devel, where `partykit` is available and the guarded
  test actually runs.
- Documentation: the README link to the roadmap now points at its GitHub
  URL (the `docs/` directory is not shipped in the package), and an
  `inst/WORDLIST` records the intentional British spellings used in the
  DESCRIPTION.

## flexsynth 0.1.0

First public release: a flexible sequential-synthesis engine for nested,
longitudinal and linked multi-table data (Track A, high-utility default)
with an opt-in differentially private track (Track B) providing a formal
person-level (, ) guarantee. The notes below summarise what shipped.

- **Track B: DP set-union discovers `character` category sets under
  `domain = "dp"`.** A bare `character` column no longer has to be
  pre-converted to a `factor`: under the default `domain = "dp"`, its
  present category set is discovered privately with a **stability
  histogram** — each present category’s count gets Laplace noise and is
  kept only if it clears a threshold that hides any category a single
  person could have created; rare/unique categories fold into an
  appended `"(other)"` catch-all. The cost is funded from the same
  `domain_frac` slice that numeric bin-edge estimation uses, and
  composes into the exact (, ). Because a threshold cannot hide a lone
  category’s presence at `delta = 0`, discovery **needs `delta > 0`**; a
  pure- release still refuses `character` (pointing to `delta > 0` or
  public `factor` levels). Flat
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  only (linked / longitudinal still require public levels). New internal
  `dp_discover_categories()`; releases with no `character` column are
  byte-identical to before.

- **Track B: model-projection candidate scoring is now the Full AIM
  default.** `dp_control(select = "aim")` now scores each candidate
  marginal in AIM’s exponential-mechanism rounds against the **current
  reconciled Private-PGM model’s own marginal** over that pair
  (`scoring = "model"`), rather than the product of its one-way
  marginals — completing AIM’s actual quality function as the faithful
  default. A loopy pair the model already explains through the marginals
  measured so far no longer looks surprising, so the budget is steered
  to the genuinely worst-fit interaction instead of re-selecting one the
  model already fits. The model reference is read from the
  **already-privatised** marginals (reconciled each round and projected
  onto the candidate — a not-yet-measured pair projects across cliques
  of the junction tree, via the internal `dp_pgm_project()`), so it is
  **pure post-processing**: the exponential mechanism’s sensitivity and
  the exact (, ) are unchanged; only which marginals get selected
  changes. It costs a reconciliation per selection round and composes
  with `anneal = TRUE`. **This can change the output of an existing
  `select = "aim"` release** (a different marginal set may be chosen);
  the previous one-way-product reference remains available as the
  cheaper opt-out via
  `dp_control(select = "aim", scoring = "independence")`. The new
  default is expressed through `scoring = "auto"` (model for `"aim"`,
  independence for every other selector). Flat-table only.

- **Track B: annealed Full AIM.**
  `dp_control(select = "aim", anneal = TRUE)` runs Full AIM on the same
  **data-adaptive -halving schedule** that `select = "adaptive"` already
  offers, instead of the fixed `min(d(d-1)/2, treewidth·(d-1))` rounds.
  The `d` one-way marginals take a fair fixed share; the pairwise
  measurements and their exponential-mechanism selections start at a
  small per-round quantum (large noise) and **double** whenever a
  round’s measured signal fails to beat its noise floor. A baseline of
  treewidth-capped *new* loopy pairs is selected first, then any
  **surplus** budget re-measures the worst-fit already-measured pair
  (inverse-variance combined). The measurement and selection pools stay
  strictly proportional through every doubling and reserve, so they
  deplete in lockstep and the final round absorbs the exact remainder —
  the total spend is still exactly (, ), now over a **variable** number
  of rounds chosen from the data. As in the fixed-round case the
  annealed set is triangulated and reconciled with **Private-PGM**, so
  refinement sharpens loopy marginals (not just tree cliques).
  Flat-table only.

- **Track B: Full AIM.** `dp_control(select = "aim")` lifts the
  running-intersection constraint on the `select = "adaptive"`
  junction-tree selector, so the exponential mechanism may pick *loopy*
  marginals — a pairwise marginal between two variables already in the
  model, the cycle a junction-tree selector structurally cannot close
  (and that no tree captures at any budget). Because a loopy set has no
  forward junction-tree sampler, AIM reconciles the whole measured set
  (the `d` one-way marginals plus the selected pairs) into one graphical
  model over a **triangulated** junction tree via **Private-PGM**
  (belief propagation + entropic mirror descent) and samples from that —
  following McKenna et al.’s *AIM*. It runs a data-independent
  `min(d(d-1)/2, treewidth·(d-1))` selection rounds, each rejecting any
  new pair whose triangulated clique would exceed `treewidth + 1` (so
  the model’s treewidth is bounded and the inference stays exact); at
  `treewidth = 1` no loop can close, so it reduces to an
  adaptively-selected tree. Selection and measurement compose into
  exactly the same (, ) as any other flat slice, and the reconciliation
  is budget-neutral. Like `"adaptive"` it uses `treewidth` /
  `select_frac` (not `structure_frac` / `degree` / `anneal`, which are
  refused), and is flat-table only (refused on longitudinal / linked
  releases).

- **Track B: Private-PGM inference step.**
  `dp_control(estimator = "pgm")` adds the reconciliation the other
  (PGM-free) Track B samplers deliberately omit. Instead of using each
  measured marginal *locally* (the tree takes each edge’s raw noisy
  2-way as and discards both the other one-way marginals and the
  disagreement between overlapping noisy marginals), it reconciles the
  *whole* measured set into the single graphical-model distribution that
  best fits all of it at once (least squares) — following McKenna et
  al.’s Private-PGM / MST — by belief propagation on a junction tree of
  the measured cliques plus **entropic mirror descent**, then samples
  from that. A tree (or the adaptive junction tree) has bounded
  treewidth, so the inference is exact and cheap. Reconciliation is
  **pure post-processing** of the already-privatised marginals, so it
  spends **no extra budget**: the (, ) is identical to the same release
  with `"local"`; only the fitted model changes. It denoises
  (overlapping marginals are made mutually consistent) and lets the
  otherwise-discarded one-way marginals constrain the model. Available
  for the flat `dependence = "tree"` release (degree-1) and for
  `select = "adaptive"`; an **alternative** to `structure_frac`,
  `degree > 1` and `anneal = TRUE`; refused on longitudinal / linked
  releases. `"local"` (default) leaves every existing path
  byte-identical.

- **Track B: PrivBayes degree\>1 Bayesian networks.**
  `dp_control(dependence = "tree", degree = k)` generalises the Chow-Liu
  tree (a degree-1 Bayesian network) to **GreedyBayes**: a degree-`k`
  network in which each variable may condition on up to `k` of the
  already-generated variables. Each parent set is chosen greedily with
  the **exponential mechanism**, scored by the parentsnode association
  only (so a near-duplicate parent pair is not preferred over the
  parents a node truly depends on). Because a tree gives a variable a
  single parent, it cannot represent a variable that depends on two
  otherwise-unrelated predecessors (a v-structure, e.g. `C` a noisy XOR
  of independent `A` and `B`); a degree-2 network takes both parents and
  recovers it. Construction measures the `d` one-way marginals plus one
  `(parents, node)` family joint per non-root node (`2d - 1` marginals)
  and spends a `select_frac` slice on the `d - 1` greedy picks; every
  slice composes into the same exact (, ) (zCDP for Gaussian, pure for
  Laplace). The network is forward-sampled ancestrally, so like the tree
  it needs no PGM inference. `degree` is capped to `d - 1`, shares the
  `bins^(degree + 1)` cell-count warning, is an **alternative** to
  `structure_frac` and `select = "adaptive"`, and is refused on
  longitudinal / linked releases. `degree = 1` (default) leaves the
  Chow-Liu path byte-identical.

- **Track B: AIM-style budget annealing and higher treewidth for
  adaptive selection.** `dp_control(select = "adaptive")` gains
  `anneal = TRUE`, a data-adaptive round schedule in place of the fixed
  `d - treewidth` rounds. The one-way marginals take a fair fixed share;
  the clique measurements and their exponential-mechanism selections
  start at a small per-round quantum (large noise) and **double**
  whenever a round’s measured signal fails to beat its noise floor
  (AIM’s -halving rule). After the mandatory `d - treewidth` spanning
  cliques (which keep every variable covered, so the sampler stays
  PGM-free) any **surplus** budget is spent on extra rounds that
  re-measure the worst-fit existing clique — inverse-variance combined,
  so / adds exactly. The final round absorbs the exact remainder, so the
  release is still exactly (, ) over a **variable** number of rounds.
  The accounting reports the realised schedule (rounds, spanning vs
  refinement, how often halved, and the noise range). The `treewidth`
  cap is also lifted: `treewidth = 3` now measures four-way cliques
  (interactions no three-way marginal can see, e.g. a 3-bit parity),
  with a warning when a clique’s cell count (`bins^(treewidth + 1)`)
  grows large enough that per-cell noise would dominate.
  `anneal = FALSE` (default) leaves the fixed-schedule adaptive path
  byte-identical.

- **Track B: AIM-style adaptive marginal selection.** New
  `dp_control(select = "adaptive", treewidth = w)` opts a flat
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  DP release out of measuring a predetermined marginal set. After the
  one-way marginals it grows the dependency model one marginal at a
  time, at each round using the **exponential mechanism** to privately
  pick the marginal the model-so-far fits worst, then measuring it. The
  selected cliques form a bounded-treewidth junction tree by
  construction, so the model is a rooted junction-tree sampler (no
  PGM/IPF inference): `treewidth = 1` is a spanning tree (equivalent
  model class to `dependence = "tree"`), `treewidth = 2` measures
  three-way marginals that capture interactions a Chow-Liu tree
  structurally cannot. Selection and measurement each spend budget and
  compose exactly into the same (, ) — zCDP for Gaussian, pure for
  Laplace — with a data-independent round count (`d - treewidth`);
  `select_frac` splits the marginal budget between the two. Unlike
  `structure_frac` (which picks a tree from one free noisy scan),
  adaptive selection is model-error-guided and, at `treewidth >= 2`,
  escapes the tree’s expressiveness ceiling. Flat-table only (refused on
  longitudinal / linked releases); `treewidth` shipped for 1 and 2. The
  default `select = "fixed"` leaves every existing path unchanged.

- **Track B: a linked longitudinal child’s transitions can now condition
  on the parent.** New `dp_control(transition_parent = p)` re-injects
  the synthetic parent’s (subject-invariant) attributes into a
  longitudinally-modelled child’s **transition** tensor at every step,
  not just its initial state. Until now `cross_table = TRUE`
  cross-conditioned only the child’s *initial state*; the parent’s
  influence then rode the own-lag chain and decayed. With
  `transition_parent = p`, each time-varying child column additionally
  conditions its next value on the `p` immediate-parent attributes most
  strongly associated with it, so parent → child dependence stays
  anchored across the whole trajectory. The parents are chosen
  automatically and **budget-neutrally** from the parent-by-child joints
  the cross-conditioned initial state already measures — so it adds no
  histogram and no sensitivity (a transition tuple still lands in one
  cell), and the (, ) accounting is unchanged. Because it reuses those
  joints, `transition_parent > 0` **requires `cross_table = TRUE`** for
  that child (an error is raised otherwise). It composes with
  `baseline`, `transition_order` and `transition_cross`. Linked-only (a
  flat longitudinal
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  has no parent); ignored by non-longitudinal children.

- **Track B: baseline columns and deeper transitions now apply to a
  linked longitudinal child.** The two within-unit transition controls
  of the flat DP Markov engine — `dp_control(baseline = ...)`
  (subject-invariant columns held exactly constant within a unit) and
  `dp_control(transition_order = k, transition_cross = m)` (each
  time-varying column steps on its own last `k` values plus the lag-1
  values of its `m` most associated companions) — are now honoured by
  any **longitudinally-modelled linked child**
  (`synth_linked(..., privacy = dp_control(longitudinal = ...))`),
  applied per table: a baseline name is matched against each such
  child’s own columns, and the order/cross settings apply uniformly to
  every longitudinal child. The budget stays exact — a baseline column
  drops its transition histogram (sharpening the rest),
  cross-conditioning is budget-neutral, and a higher order lowers the
  child’s transition sensitivity to
  `path_cap[parent] * (branching_cap - order)` (so the order must be at
  most one less than the child’s branching cap, validated per table).
  All three compose with the existing combined cross-table +
  longitudinal path (a cross-conditioned initial state can also hold
  baseline columns and step deepened transitions). Ignored by
  non-longitudinal linked children, exactly as before.

- **Track B: cross-table conditioning and longitudinal transitions now
  combine on the same linked child.** Previously a
  longitudinally-modelled child table (`dp_control(longitudinal = ...)`)
  could not also be cross-conditioned on its parent — `longitudinal`
  silently won. Now setting `cross_table = TRUE` alongside a
  longitudinal model on the same table cross-conditions that table’s
  **initial-state** model on the synthetic parent (the first row of each
  unit draws from a parent-conditioned Chow-Liu tree), and the
  within-unit transition chain then carries that parent dependence
  across the whole trajectory. The parent shapes where a trajectory
  starts; the transitions stay parent-free, so the only extra cost is
  the `nC * nP` parent-by-child initial-state joints, measured at the
  same first-row sensitivity as the initial marginals and folded into
  the same exact (, ) composition. A non-longitudinal child still
  cross-conditions all its rows exactly as before, and setting neither
  flag is unchanged.

- **Track B: higher-order and cross-variable DP transitions.** The flat
  DP Markov longitudinal engine can now condition a variable’s next
  value on more than its own single previous value.
  `dp_control(transition_order = k)` uses the last `k` of a variable’s
  **own** values (), and `dp_control(transition_cross = m)` additionally
  conditions on the lag-1 values of the `m` most strongly associated
  **other** variables, selected automatically and budget-neutrally from
  the pairwise marginals the Chow-Liu tree already measures (so
  `transition_cross > 0` requires `dependence = "tree"`). Each
  variable’s whole transition model is measured as one conditional
  tensor; early rows (before position `k + 1`) are generated by
  marginalising that same tensor, which is post-processing and costs no
  budget. Extra conditioning columns do **not** change the (, ) budget —
  a transition tuple still lands in one cell — while a higher order
  *lowers* the transition sensitivity to `cap - order` (a person
  contributes fewer, deeper tuples), so composition stays exact and the
  order must be at most `max_rows_per_person - 1`.
  `transition_order = 1`, `transition_cross = 0` (defaults) keep the
  first-order own-lag model unchanged. (These also apply to a
  longitudinal linked child — see the top entry.)

- **Track B: baseline columns held exactly constant.**
  `dp_control(baseline = c(...))` names subject-invariant columns in a
  longitudinal
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  release (a `structure` with a nesting index). Those columns are
  modelled once in the initial-state model — so their joint distribution
  and their correlation with the first visit are preserved — and then
  broadcast unchanged to every row of a synthetic unit, instead of being
  stepped through a transition matrix that would let a baseline
  covariate drift across visits. Because a baseline column carries no
  transition histogram, declaring it also **removes** that histogram
  from the release, so the remaining measurements are sharper at the
  same exact (, ). Declaring a column baseline is public schema
  knowledge and costs no budget; names that match no modelled column are
  ignored. `baseline = NULL` (default) treats every column as
  time-varying. (Also applies to a longitudinal linked child — see the
  top entry.)

- **Track B: budget-efficient structure learning.**
  `dp_control(structure_frac = f)` learns the flat `dependence = "tree"`
  Chow-Liu structure from a cheap all-pairs scan that spends only the
  fraction `f` of the marginal budget, then concentrates the remaining
  `1 - f` on re-measuring **only** the chosen tree’s edges (plus the `d`
  one-way marginals). The previous single-pass fitter measured all
  pairwise marginals at full fidelity and discarded all but the tree’s
  edges; because structure *selection* tolerates noise far better than
  the *parameters* do, moving the bulk of the budget onto the retained
  edges sharpens the conditionals — increasingly so as the number of
  variables grows. Both passes compose into the same exact (, ) budget
  (the cheap scan and the concentrated re-measurement are two sequential
  releases whose pure- adds / zCDP adds). `structure_frac = NULL`
  (default) keeps the single-pass behaviour; the knob is inert for
  `dependence = "independent"`, for fewer than three variables, and for
  longitudinal / linked DP releases.

- **Track B: linked + longitudinal DP.**
  `dp_control(longitudinal = TRUE)` — or a character vector of
  child-table names — makes a linked DP release model a child table’s
  repeated rows as a within-unit time series instead of exchangeable
  records. For such a table the children-per-parent count model doubles
  as a trajectory-length model, an initial-state model is measured over
  each parent unit’s first (temporally earliest) child row, and a
  first-order Markov transition matrix is measured per variable over
  consecutive within-unit rows (ordered by the child’s own key index).
  Their person-sensitivities differ — initial marginals at the parent’s
  path cap, transitions at `path_cap[parent] * (branching_cap - 1)` —
  and fold into the same exactly-composed (, ) budget as the rest of the
  release; over-cap units are prefix-truncated in temporal order so
  consecutive pairs stay intact. This recovers within-unit
  autocorrelation (a patient’s values trending across visits) that the
  exchangeable model drops. A longitudinally modelled table is not
  simultaneously `cross_table`-conditioned; `longitudinal = FALSE`
  (default) is unchanged, and the flag is inert for flat / longitudinal
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  releases (which pick the DP Markov engine from the `structure`
  formula).

- **Track B: cross-table conditioning under DP.**
  `dp_control(cross_table = TRUE)` makes a linked DP release model each
  child table’s variables on the **synthetic parent’s** attributes, not
  just link to it. For every child table with a modellable immediate
  parent, parent-by-child joint marginals are measured at the child
  grain — one observation per child row, at the parent’s value carried
  down the foreign key — so their person-sensitivity is the child’s
  per-entity *path cap*, identical to a child one-way marginal, and they
  fold into the same exactly-composed (, ) budget. The parent variables
  enter the child’s Chow-Liu structure as fixed context nodes (a seeded
  maximum-weight spanning tree), so each child variable’s single
  strongest predictor may be a parent variable or another child
  variable; under `dependence = "independent"` each child variable
  conditions on its single best parent variable only. At generation the
  synthetic parent’s already-drawn value conditions the child draw, and
  a three-level hierarchy chains it (a grandchild conditions on its
  already-conditioned parent). This preserves genuine cross-table
  statistical dependence — the association the first linked-DP release
  dropped — at the cost of the extra joints’ share of budget.
  `cross_table = FALSE` (default) is unchanged; the flag is inert for
  flat / longitudinal
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  releases, which have no parent table.

- **Track B: linked multi-table DP.**
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  now accepts a
  [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md),
  producing a differentially private release across a whole key
  hierarchy at once. The privacy unit is the **root entity**: adding or
  removing one individual — its root row and all the descendant rows
  that cascade from it — changes the release within a formal (, )
  budget. Contribution is bounded hierarchically; `max_rows_per_person`
  is reused as the maximum children kept per parent for each child table
  (a single integer for all child tables, or a named list keyed by table
  name), the root cap being 1. Capping top-down bounds each entity’s
  per-table row count to a *path cap* (the product of branching caps
  from the root). Each table’s variable marginals and a
  children-per-parent **count histogram** are measured under one
  exactly-composed budget: the summed L1 (Laplace) and summed squared L2
  (Gaussian zCDP) sensitivities add over every histogram, each scaled by
  its per-entity path cap (variable marginals) or the parent’s path cap
  (count histograms). Numeric bin edges are DP-estimated per table
  (`domain = "dp"`) at the same per-table sensitivity, sharing the
  `domain_frac` slice. Generation is parent-first and copies each
  synthetic parent’s surrogate key down as the foreign key, so
  referential integrity holds by construction
  ([`check_linkage()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_linkage.md)
  confirms it) at no privacy cost. First-version limitations: child
  variables are modelled by their own within-table marginals
  (cross-table statistical conditioning is not preserved under DP — only
  referential integrity), within-table longitudinal structure is not
  modelled for a linked table, and constraints / `unit = "row"` are
  refused. `dp_control(max_rows_per_person = ...)` now also accepts a
  named vector/list of per-table caps.

- **Track B: longitudinal DP (a DP Markov model).** When the `structure`
  declares a nesting index
  (`synth(data, ~ id / visit, privacy = dp_control(...))`), the
  differentially private engine now preserves within-unit temporal
  structure instead of flattening to a surrogate id. It is the private
  analogue of Track A’s initial-state + lag-1 transition model: under
  one composed budget it measures a **length histogram** (rows per
  person), the **initial-state** one-/two-way marginals (the `t = 1`
  row), and a **transition matrix** per variable, then draws a length,
  an initial row and steps the transitions — so autocorrelation across
  visits survives the noise. Because a person contributes a whole
  trajectory, `max_rows_per_person` must be set to the public maximum
  number of visits (`>= 2`); it caps each person’s effect on the
  transition histograms (a length- trajectory has at most consecutive
  pairs). The composition is exact: total L1 sensitivity (Laplace) and
  summed squared L2 (Gaussian zCDP), so the reported (, ) still holds
  end to end and the accounting print breaks the budget down (length +
  initial + transition). DP-estimated bin edges (`domain = "dp"`)
  compose in as before. The synthetic nesting index is regenerated as
  the within-person position. Two first-cut limitations: every non-index
  column is modelled as time-varying (a constant baseline may drift a
  little between a synthetic person’s visits) and transitions are
  per-variable. Flat `~ id` DP releases are unchanged.

- **Track B: rigorous, accounted discretisation.** DP bin edges are no
  longer read silently from the data range.
  [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md)
  gains a `domain` argument (default `"dp"`): numeric variables without
  a public range in `bounds` now have their edges **estimated under
  differential privacy** (a clamp-free exponential-mechanism quantile at
  each end), with the cost composed into the reported (, ) via a
  `domain_frac` budget slice (default 10%). `domain = "public"` requires
  `bounds` for every numeric variable and spends no budget on the
  domain; `domain = "data"` keeps the old, warned, unaccounted behaviour
  for benchmarking only. In the rigorous modes a bare `character` column
  is refused (pass categoricals as `factor`/`logical`, whose levels are
  public). The accounting record and its print method now report how the
  edges were chosen and what they cost. This closes the one
  data-dependent step previously excluded from the DP accounting.

- Phase 0 scaffold: package skeleton, MIT license, and CI
  (`R-CMD-check`).

- Public API with settled signatures and input validation:
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md),
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
  [`synth_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_control.md),
  [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md).

- Two-track privacy design documented: high-utility default (Track A)
  and an opt-in person-level differentially private track (Track B).

- Synthetic cardiac example-data generator
  (`data-raw/make_toy_cardiac.R`).

- **Phase 1 — single-table Track A engine.**
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  now returns real synthetic data (a `synth_result`) via sequential
  conditional synthesis: `method = "cart"` (leaf conditional bootstrap)
  and `method = "sample"`. The unit identifier is regenerated by subject
  bootstrap; subject-invariant baseline columns are synthesised once per
  unit and broadcast; `visit_sequence`, per-variable methods, and
  `proper` synthesis are honoured. Added
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) /
  [`print()`](https://rdrr.io/r/base/print.html) methods for
  `synth_result`.

- **Phase 2 — nested / longitudinal support.** The synthetic skeleton is
  now drawn from an explicit learned rows-per-unit count distribution
  (rather than copying whole real units). Time-varying columns are
  synthesised with an initial-state model plus a Markov transition model
  that conditions on the previous row within the unit (lag-1 predictors
  of every time-varying variable), so within-unit autocorrelation across
  visits is preserved. Units of unequal length are supported; the flat
  and subject-baseline behaviour from Phase 1 is unchanged.

- **Phase 3 — linked multi-table engine.**
  [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  now returns real synthetic tables (a `synth_linked_result`). The table
  hierarchy is read from the `keys`; root tables are synthesised with
  the single-table engine and each child table is generated from its
  synthetic parent. Foreign keys are copied from the parent so they
  always resolve (referential integrity); the number of child rows per
  parent is drawn from a learned count distribution that includes
  parents with no children; the child’s own index is regenerated; and
  child variables are conditioned on the parent’s synthesised attributes
  (cross-table predictors), the own index and earlier child variables.
  Added
  [`check_linkage()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_linkage.md)
  to verify key uniqueness and the absence of orphan child rows, plus
  [`as.list()`](https://rdrr.io/r/base/list.html) /
  [`print()`](https://rdrr.io/r/base/print.html) methods for
  `synth_linked_result`.

- **Phase 4 — methods, constraints and tuning.**

  - **Method registry.** Synthesis methods are now an extensible
    registry. Built-ins: `sample`, `cart`, `forest` (a bagged CART
    ensemble, no extra dependency), `ctree` (conditional-inference
    trees, via `partykit`), and the parametric numeric methods `norm`
    and `normrank` (rank-preserving).
    [`register_method()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/register_method.md)
    adds custom methods by name;
    [`list_methods()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/list_methods.md)
    lists them. Numeric-only / categorical-only methods are validated
    against the target type.
  - **Constraints / temporal logic.**
    [`rule()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule.md)
    declares a logical constraint, either row-wise (`rule(dbp <= sbp)`)
    or per unit for temporal logic
    (`rule(all(diff(los) >= 0), scope = "unit")`).
    [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
    enforces constraints by rejection sampling at the unit grain, so
    nested structure is preserved; `constraint_max_tries` bounds the
    effort.
  - **[`synth_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_control.md)
    wired end to end.** `smoothing` kernel-smooths numeric draws (all
    numeric, or named variables); `predictor_matrix` restricts which
    variables may predict each target; `forest` hyperparameters
    (`ntree`, `mtry`) are honoured.

- **Phase 5 — diagnostics, utility and disclosure risk.**

  - **[`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md).**
    Utility diagnostics comparing synthetic to real data: per-variable
    marginal fit (Kolmogorov-Smirnov for numeric, total-variation
    distance for categorical), the difference between the real and
    synthetic correlation matrices, and a general propensity-score
    utility (pMSE) with a null-expectation ratio (~1 when the two are
    indistinguishable). A base-graphics
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
    overlays each marginal, and both
    [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md)
    and
    [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md)
    dispatch over a named list of tables (or a `synth_linked_result`).
  - **[`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md).**
    Empirical privacy diagnostics: replicated uniques (real records
    unique on the quasi-identifiers and reproduced exactly), distance to
    closest record with a real-to-real baseline, and — given a `holdout`
    of non-training records — a membership-inference check reporting an
    AUC and attacker advantage. Synthetic data is not anonymisation;
    these make residual risk visible.
  - **Vignettes.** Three vignettes (getting started, nested /
    longitudinal, and multi-table linked cardiac), built pandoc-free
    with `litedown`.

- **Phase 6 — performance and extensibility.**

  - **data.table fast-path.** When the Suggested `data.table` package is
    installed, the synthetic skeleton and the constraint-filtered unit
    set are row-bound with
    [`data.table::rbindlist`](https://rdrr.io/pkg/data.table/man/rbindlist.html)
    instead of repeated `do.call(rbind, ...)`, avoiding the quadratic
    cost of assembling thousands of one-unit blocks. Behaviour is
    identical without `data.table`; only speed changes.
    Subject-invariant column detection is now a single vectorised pass
    rather than a per-column
    [`tapply()`](https://rdrr.io/r/base/tapply.html) loop.
  - **Parallel replicates.** `synth_control(parallel = ...)` is wired
    end to end: `TRUE` uses all available workers and a positive integer
    sets an explicit count. The `m` independent synthetic replicates are
    spread over a PSOCK cluster in both
    [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
    and
    [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
    with independent L’Ecuyer RNG streams so a parallel run is
    reproducible for a fixed (`seed`, worker count). Serial synthesis
    (the default) is unchanged, and the engine falls back to serial if a
    cluster cannot be started.

- **Phase 7 — Track B differential privacy.**
  `synth(privacy = dp_control(...))` now performs differentially private
  synthesis with a formal (, ) guarantee at **person level**. The engine
  is a marginal-based synthesiser in the PrivBayes / MST lineage: each
  person’s contribution is bounded (`max_rows_per_person`), numeric
  variables are discretised to a public grid, low-order marginals are
  measured under the chosen noise mechanism with correct budget
  composition, and synthetic records are drawn from the fitted model.

  - **Mechanisms and accounting.** `mechanism = "laplace"` gives pure
    -DP; `"gaussian"` gives approximate DP composed via
    zero-concentrated DP and calibrated to spend exactly (, ). Every
    result carries a `dp_accounting` record (mechanism, composed budget,
    per-cell noise, contribution bound) for the release file.
  - **Dependence structure.** `dependence = "tree"` (default) learns a
    Chow-Liu tree from the same noisy marginals (no extra budget),
    retaining pairwise correlations; `"independent"` keeps only one-way
    marginals.
  - **Honesty about scope.** DP mode is a flat / single-table release:
    it does not preserve within-unit longitudinal structure,
    [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
    DP is not available yet, and
    [`rule()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule.md)
    constraints are refused under DP (their data-dependent rejection
    would leak). Bin edges / category sets default to the data range
    with a warning unless supplied publicly via `bounds`; that step is
    excluded from the (, ) accounting. See
    [`vignette("differential-privacy")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/differential-privacy.md).

- **Phase 8 — polish.** Documentation and release preparation, no
  behaviour change. The README now reflects the finished engine (Phases
  1-7) with runnable examples and CI / lifecycle / license badges; a
  grouped `pkgdown` reference index (`_pkgdown.yml`) and
  `cran-comments.md` were added; the package-level help now points to
  [`vignette("differential-privacy")`](https://lauyeehow1986-hub.github.io/Flexsynth/articles/differential-privacy.md)
  instead of internal developer notes. Standard `R CMD check` is clean
  (0 errors / 0 warnings / 0 notes) with all four vignettes built.
