## Submission

Update release of `flexsynth` (version 0.5.5) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.5 eliminates high-cardinality C LAPACK `glm()` stalls uncovered by Round 6 of the 1,000-dataset open-source validation sweep (`openml::46657_google_qa_answer_type_reason_explanation` dropped from `> 803s` hung to `1.73s`):
- `pmse_diagnostics()` collapses categorical columns with `> 32` combined levels to top 31 + `".flexsynth_other"` before fitting the propensity model (`R/diagnose.R`).
- `norm_fit()`, `glm_prep_design()`, and `prune_linear_predictors()` cap unordered categorical predictor cardinality at `max_levels = 32L` (top 31 + `".flexsynth_other"`) while keeping uncollapsed original values in draws (`R/methods.R`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.5.tar.gz` (594,359 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (65 files): 1,453 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
