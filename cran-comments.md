## Submission

Update release of `flexsynth` (version 0.7.2) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.7.2 fixes a high-cardinality performance/timeout bug in `ctree_fit()` (`R/methods.R`) caught during Round 19 of the 1,000-dataset open-source validation sweep (`socrata::data.cityofnewyork.us__mdcw-n682` 586x16 and `socrata::data.nola.gov__hp7u-i9hf` 600x16), tightening the unordered response cap from `20L` to `12L` and moving `prep_predictors()` after response recoding with `max_x_lv = 8L` (when `n_cls >= 8L`) or `12L` to bound `partykit::ctree()`'s covariance pseudoinverse.

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.7.2.tar.gz` (653,787 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* All 9 `litedown` vignettes built and re-built cleanly (`[260s] OK`).
* `testthat` full suite (73 files, 1,683 passed, 0 failed, 0 warnings, 2 skipped): passed cleanly (`[364s] OK`).

## Downstream dependencies

None.
