## Submission

Update release of `flexsynth` (version 0.5.8) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.8 hardens invalid multibyte string handling uncovered by Round 9 of the 1,000-dataset open-source validation sweep (`998/1,000` passed, `0` warnings, `2` encoding errors on `v0.5.7` across TidyTuesday CSVs; Round 9 rerun passed `2/2` on `v0.5.8`):
- `ctree_fit()` and `prune_linear_predictors()` use byte-safe `nchar(..., type = "bytes", allowNA = TRUE)` with `na.rm = TRUE`, preventing `invalid multibyte string` errors (`R/methods.R`).
- `plot.flexsynth_diagnostics()` transliterates display labels safely via `iconv(..., to = "ASCII", sub = "?")` before `gsub(..., useBytes = TRUE)` and `nchar(..., type = "bytes")` (`R/diagnose.R`).
- `diagnose_relational.R` adds `useBytes = TRUE` to safe level indicator sanitization.

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.8.tar.gz` (596,470 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (68 files): 1,471 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
