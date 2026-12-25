## Submission

Update release of `flexsynth` (version 0.6.0) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.6.0 adds explicit blank-string detection/normalisation (`blank_as_na = FALSE` default across `synth_control()` and `dp_control()`), Track B DP reserved `NA` bin handling (`dp_control(na_handling = "clamp" | "bin" | <col_names>)`), Track A missingness mode (`synth_control(missingness = "preserve" | "impute")`), single-table `diagnose()$missingness` (`NA`/blank rates, complete-case rates, `pattern_tvd`), enhanced `check_feasibility()` missingness/blank/complete-case/overlap/MAR/DP-clamp diagnostics (with `bins + 1L` SNR accounting under `na_handling = "bin"`), and fixes `cart_fit()` target alignment when `rpart::rpart()` drops rows via `na.action`.

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.6.0.tar.gz` (626,042 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* All 8 `litedown` vignettes built and re-built cleanly (`[41s] OK`).
* `testthat` full suite (69 files): 1,566 passed | 0 failed | 0 warnings | 2 skipped (`[61s] OK`).

## Downstream dependencies

None.
