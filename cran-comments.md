## Submission

Update release of `flexsynth` (version 0.5.6) — held locally / on GitHub (not submitted to CRAN yet).

Version 0.5.6 hardens edge cases uncovered by Round 7 of the 1,000-dataset open-source validation sweep (`996/1,000` passed, `2` warnings, `2` failures on `v0.5.5` across OpenML datasets; Round 6 passed `1,000/1,000`; Round 7 rerun passed `4/4` on `v0.5.6`):
- `ctree_fit()` drops all-`NA` / non-finite-only predictor columns before `partykit::ctree()`, short-circuits all-singleton unordered categorical targets, and recodes ultra-long factor response labels (`nchar > 120`) to short internal tokens during tree fitting while drawing uncollapsed original values from leaves (`R/methods.R`).
- `plot.flexsynth_diagnostics()` replaces control characters (`[[:cntrl:]]+`) with spaces and truncates display labels at 40 characters for `graphics::barplot()`, eliminating `font width unknown for character 0x09` warnings on PDF/cp1252 devices (`R/diagnose.R`).

See `NEWS.md` for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.5.6.tar.gz` (595,374 bytes;
`_R_CHECK_CRAN_INCOMING_=FALSE`):
* 0 errors | 0 warnings | 1 note
* Note: Windows check-directory artifact `''NULL''` (no package-code notes).
* `testthat` full suite (66 files): 1,462 passed | 0 failed | 0 warnings | 2 skipped.

## Downstream dependencies

None.
