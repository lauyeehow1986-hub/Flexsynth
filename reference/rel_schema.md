# Build a multi-table relational schema for Star, Fan, Snowflake, and DAG synthesis

Declares primary keys, foreign-key edges
([`rel_fk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_fk.md)),
table roles (`"entity"`, `"fact"`, `"lookup"`, `"bridge"`), sibling
latent bridging for Fan schemas (`sibling_bridge`), and sum-conservation
rules
([`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md))
for
[`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md).

## Usage

``` r
rel_schema(
  tables,
  fks = list(),
  roles = NULL,
  pk = NULL,
  structures = NULL,
  privacy_root = NULL,
  sibling_bridge = c("none", "cluster", "summary", "sequential"),
  sum_rules = NULL,
  auto_driver = TRUE,
  fk_order = "cmi",
  sibling_order = "auto_cmi",
  sibling_ctrl = sibling_control(),
  cmi_alpha = 0.6,
  rules = NULL
)
```

## Arguments

- tables:

  Named list of input `data.frame`s.

- fks:

  List of
  [`rel_fk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_fk.md)
  edge objects.

- roles:

  Optional named list or character vector of table roles in
  `c("entity", "fact", "lookup", "bridge")`. Unspecified tables default
  to `"fact"` if they reference parents, else `"entity"`. `"lookup"`
  tables are kept immutable (copied verbatim) and carry sensitivity 0
  under Track B DP.

- pk:

  Named list of primary-key column vectors per table.

- structures:

  Optional named list of per-table `structure` formulas.

- privacy_root:

  Optional name of the root entity table used as the privacy unit in
  Track B DP releases.

- sibling_bridge:

  Strategy for preserving cross-sibling correlation in `1:N` + `1:M` Fan
  schemas (`"none"`, `"cluster"`, `"summary"`, or `"sequential"`).

- sum_rules:

  Optional list of
  [`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md)
  objects.

- auto_driver:

  Logical; if `TRUE` (default), automatically scores incoming FKs via
  [`score_driver_fks()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/score_driver_fks.md)
  whenever no explicit `driver = TRUE` is set on a multi-parent table.

- fk_order:

  Character (`"cmi"`, `"schema"`) or named list mapping child table
  names to explicit FK column vectors.

- sibling_order:

  Character (`"auto_cmi"`, `"schema"`) or named list mapping Fan hub
  table names to explicit spoke vectors.

- sibling_ctrl:

  A
  [`sibling_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md)
  object.

- cmi_alpha:

  Numeric in `[0, 1]`; attribute vs. cross-FK CMI trade-off for
  [`order_fks_cmi()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/order_fks_cmi.md)
  (default `0.6`).

- rules:

  Alias for `sum_rules` for compatibility with v0.4.0 helpers.

## Value

A `rel_schema` object.

## Examples

``` r
patients <- data.frame(patient_id = 1:10, age = 50:59)
adm <- data.frame(admission_id = 1:10, patient_id = 1:10, los = 2:11)
rel_schema(
  list(patients = patients, admissions = adm),
  pk = list(patients = "patient_id", admissions = "admission_id"),
  fks = list(rel_fk("admissions", "patient_id", "patients", "patient_id"))
)
#> <rel_schema> 2 table(s); sibling_bridge: none 
#>   - patients       pk=(patient_id)  [entity]
#>   - admissions     pk=(admission_id)  [fact] -> patients
```
