# Order Non-Driver Foreign Keys via Greedy Conditional Mutual Information (CMI)

Order Non-Driver Foreign Keys via Greedy Conditional Mutual Information
(CMI)

## Usage

``` r
order_fks_cmi(
  child_name,
  tables,
  fks,
  pk,
  alpha = 0.6,
  control = sibling_control()
)
```

## Arguments

- child_name:

  Character; name of the child table.

- tables:

  Named list of `data.frame` tables.

- fks:

  List of incoming normalized
  [`rel_fk`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_fk.md)
  specs for `child_name` (with exactly one FK having `driver = TRUE`).

- pk:

  Named list of primary key column names per table.

- alpha:

  Numeric in \\\[0, 1\]\\; weight on CMI with child attributes (`alpha`)
  vs. CMI with remaining unsynthesized FKs (`1 - alpha`). Default `0.6`.

- control:

  A
  [`sibling_control`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md)
  object.

## Value

A list with `ordered_fks`, `fk_order`, and `cmi_trace`.
