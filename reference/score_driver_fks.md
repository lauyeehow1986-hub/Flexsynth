# Score Candidate Foreign Keys to Select the Cardinality Driver (`driver = TRUE`)

Score Candidate Foreign Keys to Select the Cardinality Driver
(`driver = TRUE`)

## Usage

``` r
score_driver_fks(
  child_name,
  tables,
  fks,
  roles,
  pk,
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
  specs for `child_name`.

- roles:

  Named list/character vector of table roles (`"entity"`, `"fact"`,
  `"bridge"`, `"lookup"`).

- pk:

  Named list of primary key column names per table.

- control:

  A
  [`sibling_control`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md)
  object.

## Value

A `data.frame` with one row per incoming FK, sorted descending by
`driver_score`, including logical `selected_driver` and `driver_source`.
