# Comprehensive Relational Diagnostics for Multi-Table Synthetic Data

Evaluates multi-table synthetic databases produced by
[`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
(or any relational synthesizer) across four orthogonal diagnostic
layers:

1.  **Null-calibrated per-table scores**: Marginal discrepancy (KS /
    TVD), missingness similarity, range/category coverage, pairwise
    association discrepancy (Pearson + Bergsma bias-corrected Cramer's
    V), and propensity `pMSE` / out-of-fold C2ST AUC, each calibrated
    against an empirical permutation or split-half null distribution.

2.  **CardinalityShapeSimilarity**: Per-edge KSComplement and degree PMF
    similarity over parent-to-child foreign-key counts (including
    parents with zero children), zero-inflation drift, orphan rate, and
    empirical null calibration.

3.  **C2ST-Agg (Classifier Two-Sample Test with Aggregation)**:
    Bottom-up multi-hop child-feature aggregation onto parent entities
    followed by leak-free stratified \\K\\-fold cross-validated
    discrimination, parent-only vs. parent+aggregated-child attribution
    (\\\Delta\_{\mathrm{agg}}\\), and empirical null calibration.

4.  **Oracle-Parent vs. Synthetic-Parent Error Propagation
    Decomposition**: Decomposes each child table's total error
    \\E\_{\mathrm{total}}\\ into intrinsic conditional-model error
    \\E\_{\mathrm{oracle}}\\ (conditioned on real parents) and upstream
    propagated error \\E\_{\mathrm{prop}} = E\_{\mathrm{total}} -
    E\_{\mathrm{oracle}}\\, alongside direct exposure shift
    \\E\_{\mathrm{shift}}\\, propagation share
    \\\rho\_{\mathrm{prop}}\\, amplification factor
    \\\alpha\_{\mathrm{amp}}\\, and root-cause class.

## Usage

``` r
diagnose_relational(
  real,
  syn,
  schema = NULL,
  syn_oracle = NULL,
  oracle_generator = NULL,
  auto_oracle = FALSE,
  classifier = c("auto", "ranger", "rpart", "glm"),
  n_null = 50L,
  null_mode = c("permutation", "split_half"),
  k_folds = 5L,
  max_hops = 2L,
  top_k_levels = 5L,
  assoc_threshold = 0,
  max_rows = 5000L,
  seed = NULL
)
```

## Arguments

- real:

  A named list of real `data.frame` tables, or a
  [`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  object (whose tables and key metadata are extracted automatically).

- syn:

  A named list of synthetic `data.frame` tables, or a
  `synth_linked_result` object (supporting both single replicate `m = 1`
  and multi-replicate `m > 1`).

- schema:

  Optional
  [`rel_schema`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  object or plain list with elements `pk` (named list/character vector
  of primary key columns) and `fks` (list of foreign-key specs with
  `child`, `child_col`, `parent`, `parent_col`). Required if `real` is
  not a `rel_schema` object.

- syn_oracle:

  Optional named list of oracle-parent synthetic child tables generated
  by conditioning the fitted child synthesizer on *real* parents.
  Supports a single replicate or a list of `m` replicates.

- oracle_generator:

  Optional function with signature
  `function(parent_tables, child_name, real_child, fks, pk, roles, seed)`
  returning a synthetic `data.frame` for `child_name` conditioned on
  real `parent_tables`. If `NULL`, `syn_oracle` is `NULL`, and
  `auto_oracle = TRUE`, uses the built-in
  [`flexsynth::synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  adapter holding parent tables fixed as `role = "lookup"`.

- auto_oracle:

  Logical; if `TRUE` and `syn_oracle` is `NULL`, synthesizes
  oracle-parent counterfactuals via `oracle_generator` (or the built-in
  `flexsynth` adapter). Default `FALSE`.

- classifier:

  Discriminator backend for propensity `pMSE` and `C2ST-Agg`: `"auto"`
  (uses ranger if installed, else rpart, else base-R
  [`stats::glm`](https://rdrr.io/r/stats/glm.html)), `"ranger"`,
  `"rpart"`, or `"glm"`.

- n_null:

  Non-negative integer; number of empirical null draws for null
  calibration (default `50L`). Set to `0L` to disable resampling
  calibration.

- null_mode:

  Character; `"permutation"` (label-permutation null on pooled
  real+synthetic rows, default) or `"split_half"` (random disjoint
  halves of real data).

- k_folds:

  Integer \\\ge 2\\; number of stratified cross-validation folds for
  C2ST and C2ST-Agg (default `5L`).

- max_hops:

  Integer \\\ge 1\\; maximum bottom-up foreign-key hops to aggregate in
  `C2ST-Agg` (default `2L`).

- top_k_levels:

  Integer; maximum top categorical levels per child column encoded as
  parent-level proportions in `C2ST-Agg` (default `5L`).

- assoc_threshold:

  Numeric in \\\[0, 1)\\; optional real-data strength filter for
  pairwise associations (default `0`; set to `0.3` to restrict to strong
  real-data trends).

- max_rows:

  Integer; row subsampling cap per table for classifier and
  null-resampling loops (default `5000L`).

- seed:

  Optional integer RNG seed. Global `.Random.seed` is restored on exit
  per CRAN policy.

## Value

An S3 object of class `"flexsynth_relational_diagnosis"` with elements
`per_table`, `cardinality`, `c2st_agg`, `error_propagation`, `summary`,
`replicates`, and `meta`.

## References

Snoke, J., Raab, G. M., Nowok, B., Dibben, C., & Slavkovic, A. (2018).
General and specific utility measures for synthetic data. *Journal of
the Royal Statistical Society: Series A*, 181(3), 663-688.

Phipson, B., & Smyth, G. K. (2010). Permutation P-values should never be
zero: calculating exact P-values when permutations are randomly drawn.
*Statistical Applications in Genetics and Molecular Biology*, 9(1).

Bergsma, W. (2013). A bias-correction for Cramer's V and Tschuprow's T.
*Journal of the Korean Statistical Society*, 42(3), 323-328.

Lopez-Paz, D., & Oquab, M. (2017). Revisiting classifier two-sample
tests. *ICLR*.

Hudovernik, V., Jurkovic, M., et al. (2025). SyntheRela & RelDiff
(arXiv:2506.00710).
