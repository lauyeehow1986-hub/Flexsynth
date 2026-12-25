## Submission

Update release of `flexsynth` (version 0.5.3) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.3 hardens three edge cases uncovered by Round 4 of the 1,000-dataset open-source validation sweep (`996/1,000` passed, `2` warnings, `2` failures on `v0.5.2`; Round 3 passed `1,000/1,000`; Round 4 rerun passed `4/4` on `v0.5.3`):
- `ctree_fit()` drops unused factor levels (`droplevels(x)`) before `partykit::ctree()` so `model$xref` matches `fit$data` under `proper = TRUE` bootstrap resampling (`R/methods.R`).
- `norm_fit()`, `norm_continuous()`, `pmm_fit()`, and `pmm_draw()` filter to finite rows (`finite_rows()`) and clamp non-finite/negative `s2` to `0`, preventing `qr()` errors and `rnorm()` `NAs produced` warnings when data contains `Inf`/`-Inf` (`R/methods.R`).
- `dp_infer_domain()` and `dp_decode()` guard integer-type detection and `storage.mode(val) <- "integer"` coercion to the 32-bit signed integer range (`abs(x) <= .Machine$integer.max`), eliminating integer overflow warnings and silent `NA` corruption on large integer-valued doubles (`R/dp-domain.R`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.3.tar.gz` (592,869 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (63 files): 1,440 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
