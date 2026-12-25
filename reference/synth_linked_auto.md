# One-Call Optimized Multi-Table Relational Synthesis

Automatically optimizes a
[`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
via
[`rel_optimize_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_optimize_schema.md),
generates `m` synthetic relational replicates via
[`synth_linked`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
and optionally verifies zero orphan foreign keys and primary-key
uniqueness via
[`check_linkage()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_linkage.md).
Enforces fail-closed Track B differential privacy semantics when
`privacy` is supplied.

## Usage

``` r
synth_linked_auto(
  schema,
  m = 1L,
  method = c("cart", "sample", "forest", "ctree", "norm", "normrank", "pmm", "logreg",
    "polyreg", "poisson"),
  auto_driver = TRUE,
  fk_order = "cmi",
  sibling_bridge = c("sequential", "cluster", "none"),
  sibling_order = "auto_cmi",
  sibling_ctrl = sibling_control(),
  cmi_alpha = 0.6,
  privacy = NULL,
  verify_linkage = TRUE,
  seed = NULL
)
```

## Arguments

- schema:

  A
  [`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  object.

- m:

  Positive integer; number of synthetic replicates (default `1L`).

- method:

  Character; conditional synthesis learner (`"cart"` or `"sample"`).

- auto_driver:

  Logical; enable automatic `driver = TRUE` scoring (default `TRUE`).

- fk_order:

  Character (`"cmi"`, `"schema"`) or named list.

- sibling_bridge:

  Character; one of `"sequential"`, `"cluster"`, or `"none"`. Defaults
  to `"sequential"` when `privacy` is `NULL`, or `"none"` if `privacy`
  is non-`NULL` and `sibling_bridge` was not explicitly forced.

- sibling_order:

  Character (`"auto_cmi"`, `"schema"`) or named list of explicit sibling
  chains per Fan hub.

- sibling_ctrl:

  A
  [`sibling_control`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md)
  object.

- cmi_alpha:

  Numeric in \\\[0, 1\]\\; CMI trade-off weight (default `0.6`).

- privacy:

  Optional Track B `dp_control` object.

- verify_linkage:

  Logical; if `TRUE` (default), checks primary-key uniqueness and zero
  orphan FKs on the synthesized output and stops if a linkage violation
  is detected.

- seed:

  Optional integer RNG seed (restores `.Random.seed` on exit).

## Value

A `"synth_linked_result"` object with attached `optimized_schema` and
`linkage_ok` metadata.
