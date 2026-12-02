# Coerce an external schema object to a `rel_schema`

Coerce an external schema object to a `rel_schema`

## Usage

``` r
as_rel_schema(x, ...)
```

## Arguments

- x:

  Object to coerce (e.g. a `dm` object when the `dm` package is
  installed).

- ...:

  Additional arguments passed to
  [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md).

## Value

A `rel_schema` object.

## Examples

``` r
p <- data.frame(patient_id = 1:10, age = 41:50)
sch <- rel_schema(list(p = p), pk = list(p = "patient_id"))
inherits(as_rel_schema(sch), "rel_schema")
#> [1] TRUE
```
