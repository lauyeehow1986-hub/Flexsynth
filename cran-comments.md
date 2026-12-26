## Submission

Update release of `flexsynth` (version 0.7.3) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.7.3 fixes an IEEE-754 break-collision bug in `ctree_fit()` / `ctree_draw()` (`R/methods.R`) caught during Round 21 of the 1,000-dataset open-source validation sweep (`socrata::www.datos.gov.co__scz9-f8ud`, 108x8): 2-value 12-digit numeric IDs (`1.76834e11`, `2.76834e11`) caused `inum::inum()`'s floor tolerance (`sqrt(.Machine$double.eps)`) to vanish into `xmin`, crashing `interval.numeric()` with `'breaks' are not unique`. Added order-preserving affine rescaling (`scale_ctree_num()` / `apply_ctree_num_scale()`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.7.3.tar.gz` (654,734 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* All 9 `litedown` vignettes built and re-built cleanly (`[43s] OK`).
* `testthat` full suite (74 files, 1,690 passed, 0 failed, 0 warnings, 2 skipped): passed cleanly (`[61s] OK`).

## Downstream dependencies

None.
