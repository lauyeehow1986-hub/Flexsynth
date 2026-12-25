## Submission

Update release of `flexsynth` (version 0.5.1) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.1 hardens edge cases uncovered by Round 1 of the 1,000-dataset open-source validation sweep (`984/1,000` passed on `v0.5.0`; `16/16` rerun passed on `v0.5.1`):
- `cramers_v()` guards zero-row/zero-col/empty contingency tables and non-finite statistics (`R/diagnose.R`).
- `smooth_draw()` filters finite values before `stats::bw.nrd0()` and preserves `NA`/`NaN` slots and integer storage (`R/methods.R`).
- `logreg_draw()`, `polyreg_draw()`, and `prep_predictors()` preserve `ordered` factor class; `prune_linear_predictors()` demotes `> 12`-level ordered factors to avoid `contr.poly()` overflow (`R/methods.R`, `R/engine-cart.R`).
- 1-column matrix/array columns (`nmatrix.1`) and `stats::ts` columns are normalized to plain vectors across `prep_predictors()`, `fit_var()`, `univariate_diagnostics()`, and `pmse_diagnostics()`.
- `cart_fit()` short-circuits all-singleton unordered categorical targets and collapses `> 20`-level unordered categorical targets during tree fitting while sampling uncollapsed values from leaves (`R/engine-cart.R`).
- `validate_synth_inputs()` explicitly rejects multi-column matrix/array columns (e.g., `survival::Surv`) with an actionable message (`R/utils.R`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.1.tar.gz` (590,110 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (61 files): 1,406 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
