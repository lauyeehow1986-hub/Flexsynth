## Submission

Update release of `flexsynth` (version 0.7.4) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.7.4 fixes a GLM QR prediction crash in `logreg_draw()` / `polyreg_draw()` / `poisson_draw()` (`R/methods.R`) caught during Round 23 of the 1,000-dataset open-source validation sweep (`socrata::data.bloomington.in.gov__t5xf-ggw6`, 600x8): collinear 32-level factors caused `stats::glm()` to leave 1,097 non-finite entries in `fit$qr$qr` even with finite coefficients, crashing `stats::predict.glm()` inside `qr.default(tR)` with `NA/NaN/Inf in foreign function call (arg 1)`. Added `glm_safe_predict()` fallback computing `fit$family$linkinv(X %*% beta)` directly.

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.7.4.tar.gz` (656,072 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* All 9 `litedown` vignettes built and re-built cleanly (`[43s] OK`).
* `testthat` full suite (75 files, 1,699 passed, 0 failed, 0 warnings, 2 skipped): passed cleanly (`[62s] OK`).

## Downstream dependencies

None.
