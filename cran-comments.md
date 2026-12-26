## Submission

Update release of `flexsynth` (version 0.7.1) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.7.1 fixes a 32-bit integer overflow warning/distortion in `nn_distance()` (`R/distance.R`) caught during Round 17 of the 1,000-dataset open-source validation sweep (`socrata::data.ny.gov__qwti-3ybe`, signed hash IDs spanning `[-2.02e9, +1.59e9]`), coercing `"numeric"`/`integer` columns to `double` before computing `abs(bv - av) / s$range`.

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.7.1.tar.gz` (653,402 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* All 9 `litedown` vignettes built and re-built cleanly (`[45s] OK`).
* `testthat` full suite (72 files): passed cleanly (`[65s] OK`).

## Downstream dependencies

None.
