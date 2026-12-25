## Submission

Update release of `flexsynth` (version 0.5.9) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.9 adds the CRAN-grade `litedown` vignette `vignettes/feasibility-and-sample-size.Rmd` (demonstrating `check_feasibility()` across Track A flat/longitudinal cohorts, Track B DP zero-data public metadata mode `data = NULL`, ranked SNR mitigations, multi-table `rel_schema()` active-parent and fail-closed DP checks, base-R traffic-light plots, and anti-upsampling safeguards) and refreshes `README.md` and `_pkgdown.yml` to cover `v0.4.0`–`v0.5.8` (validated across 12,000 unique open-source datasets with 3 consecutive clean 1,000-dataset rounds on `v0.5.8`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.9.tar.gz` (613,474 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* All 8 `litedown` vignettes built and re-built cleanly (`[44s] OK`).
* `testthat` full suite (68 files): 1,471 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
