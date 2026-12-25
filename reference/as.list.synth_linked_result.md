# Extract the synthetic tables from a synth_linked_result

Extract the synthetic tables from a synth_linked_result

## Usage

``` r
# S3 method for class 'synth_linked_result'
as.list(x, ...)
```

## Arguments

- x:

  A `synth_linked_result`.

- ...:

  Unused.

## Value

A named list of synthetic `data.frame`s (when `m == 1`), or a list of
`m` such named lists (when `m > 1`).

## Examples

``` r
p <- data.frame(id = 1:10, age = 41:50)
a <- data.frame(id = 1:10, admission_id = 1L, los = 1:10)
res <- synth_linked(list(p = p, a = a), list(p = ~ id, a = ~ id / admission_id),
                    list(p = "id", a = c("id", "admission_id")),
                    method = "sample", seed = 1)
names(as.list(res))
#> [1] "p" "a"
```
