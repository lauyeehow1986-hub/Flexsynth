## Submission

Update release of `flexsynth` (version 0.5.2) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.2 hardens two edge cases uncovered by Round 2 of the 1,000-dataset open-source validation sweep (`998/1,000` passed on `v0.5.1`; `2/2` rerun passed on `v0.5.2`):
- `plot.flexsynth_diagnostics()` returns invisibly on empty `vars`, filters non-finite numeric values, and renders an `"Insufficient non-NA values"` panel instead of calling `stats::density()` on `< 2` finite points (`R/diagnose.R`).
- `logreg_fit()` / `logreg_draw()` check observed non-NA factor levels (`droplevels()`) while preserving all declared levels and `is.ordered()` in draws, and fall back cleanly to `p_marg` when `proper = TRUE` bootstrap resampling yields a single class (`R/methods.R`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.2.tar.gz` (591,312 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (62 files): 1,416 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
