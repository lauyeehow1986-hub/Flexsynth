# Pre-synthesis feasibility and sample-size advisor

Diagnoses whether a proposed synthesis run is statistically and
structurally feasible *before* calling
[`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
or
[`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md),
returning a traffic-light verdict (`"FEASIBLE"`, `"MARGINAL"`, or
`"INFEASIBLE"`), estimated minimum unique real units (`n_min_units`),
relational active-parent checks, Track B closed-form
differential-privacy SNR calculations, concrete in-place mitigations,
and an explicit anti-upsampling warning.

## Usage

``` r
check_feasibility(
  data = NULL,
  structure = NULL,
  privacy = NULL,
  n_units = NULL,
  n_vars = NULL,
  target_snr = 3,
  min_unit_per_var = 15,
  min_active_parents = 50L,
  min_multi_visit = 50L
)
```

## Arguments

- data:

  A `data.frame`, a
  [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  object, or `NULL` when running Track B DP in zero-data public metadata
  mode.

- structure:

  Optional one-sided formula for single-table checks (e.g. `~ id` or
  `~ id / visit`).

- privacy:

  `NULL` for Track A, or a
  [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md)
  object for Track B.

- n_units:

  Optional positive integer unique privacy-unit count (required when
  `data = NULL`).

- n_vars:

  Optional positive integer count of modelled columns (required when
  `data = NULL`).

- target_snr:

  Numeric target per-cell signal-to-noise ratio for Track B DP
  feasibility (default `3.0`, calibrated against pairwise tree
  fidelity).

- min_unit_per_var:

  Numeric target ratio of unique units per modelled variable for Track A
  (default `15`).

- min_active_parents:

  Integer target active parents per non-lookup FK edge in relational
  schemas (default `50L`).

- min_multi_visit:

  Integer target units with `>= 2` visits for longitudinal tables
  (default `50L`).

## Value

An S3 object of class `"flexsynth_feasibility"` containing `verdict`,
`track`, `mode`, `metadata_only`, `n_units`, `n_rows`, `n_vars`,
`n_multi_visit`, `n_min_units`, `additional_real_units`, `dp_details`,
`tables`, `edges`, `flags`, `mitigations`, and `anti_upsampling_note`.

## Details

For Track B (`privacy = dp_control(...)`), passing `data = NULL` with
public metadata (`n_units`, `n_vars`) computes exact noise scale and SNR
with **zero access to real records**, avoiding data-dependent budget
leakage.

## Examples

``` r
df <- data.frame(id = 1:30, age = rnorm(30, 55, 10), sbp = rnorm(30, 130, 15))
check_feasibility(df, ~ id)
#> <flexsynth_feasibility> Track A | mode: flat | metadata_only: FALSE
#>   Verdict               : MARGINAL
#>   Real unique units     : 30 (recommended min: 100; +70 needed)
#> 
#> Flags:
#>  table severity                                              issue
#>   data MARGINAL Moderate sample-size / events-per-variable deficit
#>                                                                 detail
#>  n_units=30, n_vars=2 (n/p=15.0; recommended >=100 units and n/p>=15).
#> 
#> Recommended actions:
#>                                                                                            action
#>                                                     Collect +70 real unique units (reach n = 100)
#>          Use lower-variance parametric methods (norm / logreg / polyreg) or smoothing = 'density'
#>  If collecting more real data is impossible, release aggregate tables with small-cell suppression
#>                                                     effect
#>  Resolves sample-size deficit and lowers memorization risk
#>  Reduces overfitting and boosts DCR ratio on small cohorts
#>               Avoids record-level disclosure risk entirely
#> 
#> IMPORTANT: Do NOT increase row counts via synthetic upsampling (e.g. synth_control(k > n)) or row duplication: upsampling adds zero statistical information, worsens Track A memorization/disclosure risk, and duplicating input rows invalidates Track B DP guarantees. Increase real unique entities/units, or apply the in-place mitigations below.

dp <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian", bins = 8,
                 domain = "public")
check_feasibility(data = NULL, n_units = 80, n_vars = 4, privacy = dp)
#> <flexsynth_feasibility> Track B | mode: flat_dp_metadata | metadata_only: TRUE
#>   Verdict               : INFEASIBLE
#>   Real unique units     : 80 (recommended min: 2976; +2896 needed)
#>   DP SNR (cell-level)   : 0.08 (target >=3.00; sigma=15.50, cells=64, eps=1)
#> 
#> Flags:
#>     table   severity                                     issue
#>  metadata INFEASIBLE Low Track B DP cell signal-to-noise ratio
#>                                                          detail
#>  Expected SNR=0.08 (target >=3.00; sigma_cell=15.50, cells=64).
#> 
#> Recommended actions:
#>                                                    action expected_snr
#>                 Reduce bins to 4 (coarser discretization)        0.323
#>  Switch dependence = 'independent' (1-way marginals only)        1.020
#>             Combine bins = 4 + dependence = 'independent'        2.041
#>              Increase epsilon to 2 (if governance allows)        0.158
#>          Collect +2896 real unique units (reach n = 2976)        3.000
#>  n_min_units    verdict
#>          744 INFEASIBLE
#>          236   MARGINAL
#>          118   MARGINAL
#>         1518 INFEASIBLE
#>         2976   FEASIBLE
#> 
#> IMPORTANT: Do NOT increase row counts via synthetic upsampling (e.g. synth_control(k > n)) or row duplication: upsampling adds zero statistical information, worsens Track A memorization/disclosure risk, and duplicating input rows invalidates Track B DP guarantees. Increase real unique entities/units, or apply the in-place mitigations below.
```
