## Submission

Update release of `flexsynth` (version 0.5.7) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.7 hardens the final issue uncovered by Round 8 of the 1,000-dataset open-source validation sweep (`998/1,000` passed, `1` CSV-truncation harness warning, `1` package error on `v0.5.6`; Round 8 rerun passed `2/2` on `v0.5.7`):
- `ctree_fit()` drops constant predictors (`< 2` unique finite/non-`NA` values) before calling `partykit::ctree()`, preventing `inum::interval()` `'breaks' are not unique` errors on huge-magnitude constant doubles (`2.018e13`) where `xmin - tol == xmin` in IEEE-754 floating point (`R/methods.R`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.7.tar.gz` (595,805 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (67 files): 1,466 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
