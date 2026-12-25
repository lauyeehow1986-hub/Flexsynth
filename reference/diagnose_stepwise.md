# Measure Stepwise Multi-Table Addition Degradation and PASV Table Drag

Synthesizes prefix sub-schemas \\S_1(\pi) \subset \dots \subset
S_K(\pi)\\ along a valid topological order \\\pi\\ to measure marginal
stepwise utility change \\\Delta U_t(\pi) =
U\_{\mathrm{join}}(S_t(\pi)) - U\_{\mathrm{join}}(S\_{t-1}(\pi))\\. When
`compute_pasv = TRUE`, averages each table's marginal contribution
across valid DAG topological linear extensions \\\Pi\_{\preceq}\\ to
compute the precedence-constrained Priority-Aware Shapley Value
(\\\phi_i\\) and its order variability (`sd_across_orders`), cleanly
separating intrinsic table hardness from synthesis-order sensitivity.

## Usage

``` r
diagnose_stepwise(
  schema,
  order = NULL,
  m = 1L,
  method = c("cart", "sample"),
  compute_pasv = TRUE,
  n_perm = 8L,
  seed = NULL
)
```

## Arguments

- schema:

  A
  [`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  object.

- order:

  Optional valid topological character vector of table names; defaults
  to `schema$topo_order`.

- m:

  Positive integer; synthetic replicates per prefix evaluation (default
  `1L`; use `m >= 3L` for final audits).

- method:

  Character; conditional learner (`"cart"` or `"sample"`).

- compute_pasv:

  Logical; whether to compute DAG-admissible PASV table drag across
  `n_perm` valid linear extensions (default `TRUE`).

- n_perm:

  Positive integer; number of valid topological linear extensions for
  PASV estimation (default `8L`).

- seed:

  Optional integer RNG seed (restores `.Random.seed` on exit).

## Value

An S3 object of class `"flexsynth_stepwise_diagnosis"` with elements
`trajectory`, `pasv`, `order`, and `meta`.
