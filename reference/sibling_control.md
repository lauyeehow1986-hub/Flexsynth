# Control Parameters for Sequential Sibling-Summary Conditioning & CMI Scoring

Configures how compact parent-level summaries from earlier sibling
spokes are extracted and appended to parent conditioning tables when
`rel_schema(..., sibling_bridge = "sequential")` is active, and sets
discretization / subsampling bounds for Miller-Madow MI/CMI estimation.

## Usage

``` r
sibling_control(
  max_summary_cols = 8L,
  numeric_stats = c("mean", "max"),
  include_mode = TRUE,
  include_entropy = FALSE,
  n_bins = 8L,
  max_levels = 16L,
  max_rows = 5000L
)
```

## Arguments

- max_summary_cols:

  Positive integer; maximum number of feature-summary columns propagated
  per sibling spoke (in addition to count and presence indicators).
  Default `8L`.

- numeric_stats:

  Character vector of numeric/temporal summary statistics to compute per
  parent: subset of `c("mean", "max", "min", "sd", "sum")`. Default
  `c("mean", "max")`.

- include_mode:

  Logical; whether to include modal category summaries for
  character/factor child columns (with `"__NONE__"` for zero-child
  parents). Default `TRUE`.

- include_entropy:

  Logical; whether to include per-parent categorical Shannon entropy for
  child factor/character columns. Default `FALSE`.

- n_bins:

  Integer \\\ge 2\\; maximum equal-frequency quantile bins used by
  Miller-Madow mutual information / CMI estimation. Default `8L`.

- max_levels:

  Integer \\\ge 2\\; maximum distinct categorical levels retained before
  lumping rare levels into `"__OTHER__"` during MI/CMI estimation.
  Default `16L`.

- max_rows:

  Integer \\\ge 50\\; deterministic row subsampling cap when computing
  driver scores and CMI ordering on large tables. Default `5000L`.

## Value

An S3 list of class `"sibling_control"`.
