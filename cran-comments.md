## Submission

Update submission of `flexsynth` (version 0.3.6).

Since version 0.3.0, versions 0.3.1–0.3.6 harden relational DAG synthesis
(`coherent_via` diamond resolution, lookup-parented entity roots under Track B
differential privacy, and safe `drop = TRUE` grouping on factor keys), Track B
differentially private synthesis (ordered factor preservation, single-bin
`dp_row_normalise()` stability, and longitudinal DP character set-union
discovery with exact composition accounting), and tree/parametric synthesis
engines (`prune_linear_predictors()` across `norm`/`normrank`/`pmm`/`logreg`/
`polyreg`/`poisson`, `ctree_fit()` high-cardinality response bounding and
predictor lumping, and `cart_fit()` target level pruning). See `NEWS.md` for
full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.2 via
`R CMD check --as-cran --no-manual flexsynth_0.3.6.tar.gz` (0 errors,
0 warnings, 0 package-code notes; only local TLS proxy URL/CRAN-incoming notes
and a Windows `NULL` check-directory note).

Verified via GitHub Actions `R-CMD-check` across:
* `ubuntu-latest` (R release, devel, oldrel-1)
* `windows-latest` (R release)
* `macos-latest` (R release)

## Downstream dependencies

None.
