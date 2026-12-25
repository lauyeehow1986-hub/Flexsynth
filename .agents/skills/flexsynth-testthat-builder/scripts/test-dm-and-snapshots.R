test_that("dm round-trip into rel_schema preserves constraints and linkage", {
  skip_if_not_installed("dm")
  skip_if_not_installed("rpart")
  set.seed(2031)

  dim_p <- data.frame(pid = 1:40, grp = sample(c("A", "B"), 40, TRUE), stringsAsFactors = FALSE)
  fact_v <- data.frame(vid = 1:80, pid = rep(1:40, each = 2), val = stats::rnorm(80, 10, 2))

  dm_obj <- dm::dm(dim_p = dim_p, fact_v = fact_v) |>
    dm::dm_add_pk(dim_p, pid) |>
    dm::dm_add_pk(fact_v, vid) |>
    dm::dm_add_fk(fact_v, pid, dim_p)

  chk <- dm::dm_examine_constraints(dm_obj)
  expect_true(all(chk$is_key))

  sch <- as_rel_schema(dm_obj)
  res <- synth_linked(sch, m = 1, seed = 505)
  expect_true(isTRUE(attr(check_linkage(res, verbose = FALSE), "ok")))
})
