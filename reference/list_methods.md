# List the available synthesis methods

Return the names of every method currently registered (built-in plus any
added with
[`register_method()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/register_method.md)).

## Usage

``` r
list_methods()
```

## Value

A character vector of method names.

## Examples

``` r
list_methods()
#>  [1] "cart"     "ctree"    "forest"   "logreg"   "norm"     "normrank"
#>  [7] "pmm"      "poisson"  "polyreg"  "sample"  
```
