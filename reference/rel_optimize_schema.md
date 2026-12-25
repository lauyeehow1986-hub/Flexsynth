# Optimize an Existing `rel_schema` Object in One Pass

Rebuilds a
[`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
with automatic 5-criterion cardinality driver scoring
(`auto_driver = TRUE`), greedy Miller-Madow conditional
mutual-information foreign-key ordering (`fk_order = "cmi"`), and
CMI-ordered sequential sibling-summary conditioning
(`sibling_bridge = "sequential"`). Any explicit user-declared
`driver = TRUE` edges are preserved unless `reset_drivers = TRUE`.

## Usage

``` r
rel_optimize_schema(
  schema,
  auto_driver = TRUE,
  reset_drivers = FALSE,
  fk_order = "cmi",
  sibling_bridge = c("sequential", "cluster", "none"),
  sibling_order = "auto_cmi",
  sibling_ctrl = sibling_control(),
  cmi_alpha = 0.6
)
```

## Arguments

- schema:

  A
  [`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  object.

- auto_driver:

  Logical; enable automatic `driver = TRUE` scoring (default `TRUE`).

- reset_drivers:

  Logical; if `TRUE`, clears any pre-existing `driver = TRUE` flags
  before re-scoring (default `FALSE`).

- fk_order:

  Character (`"cmi"`, `"schema"`) or named list of explicit FK column
  orders per multi-parent table (default `"cmi"`).

- sibling_bridge:

  Character; one of `"sequential"`, `"cluster"`, or `"none"` (default
  `"sequential"`).

- sibling_order:

  Character (`"auto_cmi"`, `"schema"`) or named list mapping Fan hub
  table names to explicit spoke vectors.

- sibling_ctrl:

  A
  [`sibling_control`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md)
  object.

- cmi_alpha:

  Numeric in \\\[0, 1\]\\; attribute vs. cross-FK CMI weight passed to
  [`order_fks_cmi`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/order_fks_cmi.md)
  (default `0.6`).

## Value

An optimized
[`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
object with populated `driver_scores`, `fk_order`, `cmi_traces`,
`sibling_plans`, and `topo_order`.
