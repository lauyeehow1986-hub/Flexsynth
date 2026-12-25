# Calibrate synthetic data weights via iterative proportional fitting (raking)

Reweights (or systematically PPS-resamples) a synthetic `data.frame` or
[`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
result so weighted marginal or joint distributions match supplied
population control totals or proportions. Because raking uses only
**public** population margins, applying `rake_weights()` to a Track B
differentially private synthetic dataset is pure **budget-free
post-processing**.

## Usage

``` r
rake_weights(
  syn,
  targets,
  base_weights = NULL,
  max_iter = 50L,
  tol = 1e-06,
  cap = NULL,
  floor = NULL,
  resample = FALSE,
  n = NULL,
  seed = NULL
)
```

## Arguments

- syn:

  A synthetic `data.frame` or `synth_result` object.

- targets:

  Non-empty named list of target margins. Each entry may be a 1-way
  named numeric vector (proportions summing to 1, or population counts),
  a `table`/`array` with named `dimnames`, or a `data.frame` with
  variable columns plus a `Freq` column.

- base_weights:

  Optional positive numeric vector of starting weights (length
  `nrow(syn)`). Defaults to uniform weights of 1.

- max_iter:

  Maximum IPF iterations (default `50L`).

- tol:

  Convergence tolerance on maximum relative margin error (default
  `1e-6`).

- cap:

  Optional upper weight bound for trimming each iteration.

- floor:

  Optional lower weight bound for trimming each iteration.

- resample:

  Logical; if `TRUE`, draw an unweighted calibrated dataset via Kitagawa
  systematic PPS sampling (`n %||% nrow(syn)` rows).

- n:

  Optional resampled row count when `resample = TRUE`.

- seed:

  Optional integer seed for reproducible resampling.

## Value

An S3 object of class `"flexsynth_raked"` with components `data`,
`weights`, `converged`, `iterations`, `max_rel_error`, `n_eff`, `deff`,
`total_target`, `resampled`, and `margins`. Supports
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), and
[`stats::weights()`](https://rdrr.io/r/stats/weights.html).

## Examples

``` r
set.seed(1)
syn <- data.frame(
  sex = factor(sample(c("F", "M"), 100, TRUE, prob = c(0.4, 0.6))),
  x   = rnorm(100)
)
rk <- rake_weights(syn, list(sex = c(F = 0.52, M = 0.48)))
print(rk)
#> <flexsynth_raked>
#>   rows         : 100 (resampled: FALSE)
#>   converged    : TRUE (1 iter, max rel err: 0.00e+00)
#>   Kish n_eff   : 96.8 (DEFF: 1.03)
#>   weight range : [0.842, 1.209] (sum: 100.0)
head(weights(rk))
#> [1] 0.8421053 0.8421053 0.8421053 1.2093023 0.8421053 1.2093023
```
