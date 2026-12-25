# Base-R Diagnostic Visuals for Relational Synthetic Data

Renders publication-ready base-R diagnostic graphics (using only
graphics and grDevices, with zero extra dependencies) for a
`"flexsynth_relational_diagnosis"` object:

- `"heatmap"`: Null-calibrated per-table fidelity heatmap
  (worst-to-best) across Marginal, Association, C2ST, Missingness,
  Coverage, and Composite Calibrated Utility.

- `"cardinality"`: Horizontal bar chart of `CardinalityShapeSimilarity`
  per FK edge with zero-child drift annotations and quality reference
  thresholds (0.70 / 0.85).

- `"c2st_agg"`: Paired dot/lollipop comparison of Parent-Only AUC vs.
  Multi-Table `C2ST-Agg` AUC showing \\\Delta\_{\mathrm{agg}}\\.

- `"propagation"`: Stacked horizontal bar chart decomposing each child
  table's total error into intrinsic oracle-parent error
  (\\E\_{\mathrm{oracle}}\\) and upstream propagated error
  (\\E\_{\mathrm{prop}}\\), annotated with propagation share
  \\\rho\_{\mathrm{prop}}\\ and root-cause class.

- `"all"`: Automatic multi-panel dashboard combining all available
  diagnostic panels.

## Usage

``` r
# S3 method for class 'flexsynth_relational_diagnosis'
plot(
  x,
  which = c("all", "heatmap", "cardinality", "c2st_agg", "propagation"),
  main = NULL,
  ...
)
```

## Arguments

- x:

  A `"flexsynth_relational_diagnosis"` object returned by
  [`diagnose_relational()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_relational.md).

- which:

  Character; one of `"all"`, `"heatmap"`, `"cardinality"`, `"c2st_agg"`,
  or `"propagation"`.

- main:

  Optional character main title override (single-panel mode) or outer
  dashboard title (`which = "all"`).

- ...:

  Additional graphical parameters passed invisibly.

## Value

Invisibly returns `x`. Restores user
[`par()`](https://rdrr.io/r/graphics/par.html) settings on exit.
