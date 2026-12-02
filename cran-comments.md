## Submission

Update submission of `flexsynth` (version 0.3.0).

Version 0.3.0 introduces `rel_schema()` / `rel_fk()` / `rule_sum()` for Star,
Fan, Snowflake, Associative Bridge, 3NF surrogate primary key, and Diamond
foreign-key DAG synthesis; native zero-conversion `Date`, `POSIXct`,
`POSIXlt`, `difftime`, `hms`, and `ITime` support (including Track B fail-closed
differential privacy domain accounting and continuous diagnostics/DCR);
linked-engine parity (MAR missingness, conditional counts, table-scoped
`rule()` constraints, multi-table `pool_synth()`); and `ranger`-accelerated
forests plus `pmm`, `logreg`, `polyreg`, and `poisson` methods. See `NEWS.md`
for full details.

## R CMD check results

Checked locally on Windows 11 x64 with R 4.5.1 via
`R CMD check --as-cran --no-manual flexsynth_0.3.0.tar.gz` (0 errors,
0 warnings, 0 notes beyond new-submission/local-check notes), and under
`_R_CHECK_DEPENDS_ONLY_=true` for no-Suggests resilience.

## Downstream dependencies

None.
