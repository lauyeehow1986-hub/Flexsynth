## Submission

Update release of `flexsynth` (version 0.5.4) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.4 hardens the single warning uncovered by Round 5 of the 1,000-dataset open-source validation sweep (`999/1,000` passed, `1` warning, `0` failures on `v0.5.3` across local CRAN, Rdatasets, and OpenML; Round 5 rerun passed `1/1` on `v0.5.4`):
- `prune_linear_predictors()` drops categorical predictors containing ultra-long free-text/blob strings (`nchar > 120`) before `stats::model.matrix()`, eliminating `term names will be truncated` warning storms and excessive dummy-matrix expansion in linear/GLM synthesisers (`R/methods.R`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.4.tar.gz` (593,445 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (64 files): 1,444 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
