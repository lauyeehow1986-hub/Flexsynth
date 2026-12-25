## Submission

Update submission of `flexsynth` (version 0.5.0).

Version 0.5.0 adds `check_feasibility()` (with `print()`, `summary()`,
`as.data.frame()`, and base-R `plot()` methods) — a pre-synthesis feasibility
and sample-size advisor covering Track A flat, longitudinal, and relational
schemas (active-parent zero-inflation, multi-visit counts, rare/high-cardinality
categories, and missingness), Track B closed-form DP cell SNR & zero-data public
metadata mode (`data = NULL`), anti-upsampling safeguards, and ranked in-place
mitigations. Also fixes standalone `source()` oracle resolution in
`R/diagnose_relational.R`.

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.0.tar.gz` (586,600 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE` after CRAN mirror timeout on `PACKAGES.in`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (60 files): 1,375 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
