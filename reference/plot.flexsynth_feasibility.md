# Plot a pre-synthesis feasibility assessment

Renders a base-R horizontal bar chart comparing observed unique units
(or active parents per FK edge) against the recommended minimum
threshold.

## Usage

``` r
# S3 method for class 'flexsynth_feasibility'
plot(x, ...)
```

## Arguments

- x:

  A `flexsynth_feasibility` object from
  [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md).

- ...:

  Additional arguments passed to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html).

## Value

Invisibly returns `x`. Restores user
[`par()`](https://rdrr.io/r/graphics/par.html) settings on exit.

## Examples

``` r
df <- data.frame(id = 1:40, x1 = rnorm(40), x2 = rnorm(40))
f <- check_feasibility(df, ~ id)
plot(f)
```
