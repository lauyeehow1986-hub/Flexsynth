# Order Sibling Spokes Under Shared Fan Hubs via Greedy CMI

Order Sibling Spokes Under Shared Fan Hubs via Greedy CMI

## Usage

``` r
order_siblings_cmi(tables, fks, pk, control = sibling_control())
```

## Arguments

- tables:

  Named list of real `data.frame` tables.

- fks:

  List of normalized
  [`rel_fk`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_fk.md)
  specs with `driver` resolved.

- pk:

  Named list of primary keys.

- control:

  A
  [`sibling_control`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md)
  object.

## Value

A named list keyed by hub table name containing `sibling_order` and
`cmi_trace`.
