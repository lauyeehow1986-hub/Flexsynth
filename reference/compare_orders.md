# Audit Topological Synthesis-Order Sensitivity (`compare_orders`)

Evaluates multiple valid topological linear extensions of a
[`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
DAG (or user-supplied candidate orderings), computing per-order
referential integrity, joined utility, cardinality shape similarity,
cross-spoke preservation, the Order-Sensitivity Variance Index
(\\\mathrm{OSVI} = \mathrm{SD}(U) / \mathrm{Mean}(U)\\),
\\\mathrm{Order\text{-}Gain} = \max U - \min U\\, and the empirically
optimal ordering \\\pi^\*\\.

## Usage

``` r
compare_orders(
  schema,
  orders = NULL,
  max_orders = 6L,
  m = 1L,
  method = c("cart", "sample"),
  seed = NULL
)
```

## Arguments

- schema:

  A
  [`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  object.

- orders:

  Optional explicit list of valid topological character vectors to
  compare. If `NULL`, up to `max_orders` valid linear extensions of
  `schema` are automatically enumerated/sampled (always including
  `schema$topo_order`).

- max_orders:

  Positive integer; maximum candidate orderings evaluated when `orders`
  is `NULL` (default `6L`).

- m:

  Positive integer; synthetic replicates per candidate order (default
  `1L`; use `m >= 3L` for publication audits).

- method:

  Character; conditional learner (`"cart"` or `"sample"`).

- seed:

  Optional integer RNG seed (restores `.Random.seed` on exit).

## Value

An S3 object of class `"flexsynth_order_comparison"` with elements
`summary`, `order_table`, `recommended_order`, `osvi`, and `order_gain`.
