## Submission

Update release of `flexsynth` (version 0.7.0) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.7.0 adds a native pure-base-R `survival::Surv` codec (P2: right, left, counting-process, interval, and competing-risks `Surv` columns across Track A, Track B DP with fail-closed public bounds, `diagnose()` Kaplan–Meier `metric = "km"` and step KM plots, `disclosure_risk()`, and `check_feasibility()` `< 10` events checks; `survival` added to `Suggests`), Track A survey weights (`synth_control(weights = ...)` and weighted `diagnose()`), exported `rake_weights()` Deming–Stephan IPF raking with trimming and systematic PPS resampling (budget-free post-processing for Track B), and the new `litedown` vignette `vignettes/survival-and-survey-weights.Rmd`.

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.7.0.tar.gz` (652,863 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* All 9 `litedown` vignettes built and re-built cleanly (`[42s] OK`).
* `testthat` full suite (71 files): 1,675 passed | 0 failed | 0 warnings | 2 skipped (`[60s] OK`).

## Downstream dependencies

None.
