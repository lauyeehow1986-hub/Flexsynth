# Pooled generalised-linear analysis of synthetic data

Convenience wrapper over
[`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md)
for the common case: fit the same
[`glm()`](https://rdrr.io/r/stats/glm.html) on each synthetic dataset
and combine. With the default `family = gaussian()` this is an ordinary
linear model.

## Usage

``` r
synth_glm(
  object,
  formula,
  family = stats::gaussian(),
  rule = c("synthpop", "reiter"),
  population_inference = TRUE,
  conf.level = 0.95,
  ...
)
```

## Arguments

- object:

  A `synth_result` from
  [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md).

- formula:

  A model formula (e.g. `y ~ x1 + x2`).

- family:

  A [`family()`](https://rdrr.io/r/stats/family.html) for
  [`glm()`](https://rdrr.io/r/stats/glm.html); default
  [`gaussian()`](https://rdrr.io/r/stats/family.html) (linear model).

- rule, population_inference, conf.level:

  Passed to
  [`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md).

- ...:

  Further arguments to [`glm()`](https://rdrr.io/r/stats/glm.html).

## Value

A `flexsynth_pool` object (see
[`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md)).

## Examples

``` r
d <- data.frame(id = 1:400, x = rnorm(400))
d$y <- rbinom(400, 1, plogis(-0.5 + d$x))
res <- synth(d, ~ id, m = 5, seed = 1)
synth_glm(res, y ~ x, family = binomial())
#> <flexsynth_pool> pooled inference from 5 synthetic dataset(s)
#>   rule: synthpop   population inference   (n = 400, k = 400)
#>         term estimate std.error statistic  p.value conf.low conf.high
#>  (Intercept) -0.54878   0.13455    -4.079 4.53e-05 -0.81249  -0.28508
#>            x  1.27192   0.15793     8.053 8.05e-16  0.96237   1.58146
```
