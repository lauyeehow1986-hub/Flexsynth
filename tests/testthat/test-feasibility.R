test_that("check_feasibility classifies Track A flat sample sizes and flags sparsity", {
  set.seed(5001)
  mk_df <- function(n, p = 4L) {
    df <- data.frame(id = seq_len(n))
    for (j in seq_len(p)) df[[paste0("x", j)]] <- stats::rnorm(n, 50, 10)
    df
  }

  f_inf <- check_feasibility(mk_df(15L, 4L), ~ id)
  expect_s3_class(f_inf, "flexsynth_feasibility")
  expect_equal(f_inf$verdict, "INFEASIBLE")
  expect_equal(f_inf$n_units, 15L)
  expect_gte(f_inf$n_min_units, 100L)
  expect_equal(f_inf$additional_real_units, f_inf$n_min_units - 15L)
  expect_true(nzchar(f_inf$anti_upsampling_note))
  expect_match(f_inf$anti_upsampling_note, "upsampl", ignore.case = TRUE)
  expect_true(is.data.frame(f_inf$mitigations) && nrow(f_inf$mitigations) >= 1L)

  f_mar <- check_feasibility(mk_df(60L, 6L), ~ id)
  expect_equal(f_mar$verdict, "MARGINAL")
  expect_gt(f_mar$additional_real_units, 0L)
  expect_true(nzchar(f_mar$anti_upsampling_note))

  f_ok <- check_feasibility(mk_df(250L, 4L), ~ id)
  expect_equal(f_ok$verdict, "FEASIBLE")
  expect_equal(f_ok$additional_real_units, 0L)

  # Rare category, high cardinality, and heavy missingness flags
  df_sp <- mk_df(180L, 3L)
  df_sp$x1[seq_len(75L)] <- NA_real_ # >30% missing
  df_sp$rare_cat <- factor(c(rep("A", 177L), "B", "C", "D"))
  df_sp$hi_card <- factor(paste0("L", seq_len(180L) %% 45L))
  f_sp <- check_feasibility(df_sp, ~ id)
  expect_equal(f_sp$verdict, "MARGINAL")
  expect_true(any(grepl("missing|NA", f_sp$flags$issue, ignore.case = TRUE)))
  expect_true(any(grepl("rare", f_sp$flags$issue, ignore.case = TRUE)))
  expect_true(any(grepl("cardinality", f_sp$flags$issue, ignore.case = TRUE)))
})

test_that("check_feasibility checks longitudinal multi-visit units", {
  set.seed(5002)
  df_lo <- data.frame(
    id = rep(1:10, each = 3L),
    visit = rep(1:3, times = 10L),
    y = stats::rnorm(30L)
  )
  f_lo <- check_feasibility(df_lo, ~ id / visit)
  expect_equal(f_lo$verdict, "INFEASIBLE")
  expect_equal(f_lo$n_multi_visit, 10L)

  df_hi <- data.frame(
    id = rep(1:120, each = 3L),
    visit = rep(1:3, times = 120L),
    y = stats::rnorm(360L)
  )
  f_hi <- check_feasibility(df_hi, ~ id / visit)
  expect_equal(f_hi$verdict, "FEASIBLE")
  expect_equal(f_hi$n_multi_visit, 120L)
})

test_that("check_feasibility Track B DP metadata mode is exact and monotonic without real data", {
  dp_g_tree <- dp_control(epsilon = 1.0, delta = 1e-5, mechanism = "gaussian",
                          dependence = "tree", bins = 8L, domain = "public",
                          max_rows_per_person = 1L)
  f_base <- check_feasibility(data = NULL, n_units = 80L, n_vars = 4L, privacy = dp_g_tree)
  expect_s3_class(f_base, "flexsynth_feasibility")
  expect_true(isTRUE(f_base$metadata_only))
  expect_equal(f_base$track, "B")
  expect_equal(f_base$verdict, "INFEASIBLE")
  expect_true(is.finite(f_base$dp_details$sigma_cell) && f_base$dp_details$sigma_cell > 0)
  expect_true(is.finite(f_base$dp_details$expected_snr) && f_base$dp_details$expected_snr < 1.0)
  expect_gt(f_base$n_min_units, 80L)
  expect_true(is.data.frame(f_base$mitigations) && nrow(f_base$mitigations) >= 1L)

  # Higher epsilon -> strictly lower n_min_units
  f_eps <- check_feasibility(
    data = NULL, n_units = 80L, n_vars = 4L,
    privacy = dp_control(epsilon = 3.0, delta = 1e-5, mechanism = "gaussian",
                         dependence = "tree", bins = 8L, domain = "public", max_rows_per_person = 1L)
  )
  expect_lt(f_eps$n_min_units, f_base$n_min_units)

  # Fewer bins -> strictly lower n_min_units
  f_bins <- check_feasibility(
    data = NULL, n_units = 80L, n_vars = 4L,
    privacy = dp_control(epsilon = 1.0, delta = 1e-5, mechanism = "gaussian",
                         dependence = "tree", bins = 4L, domain = "public", max_rows_per_person = 1L)
  )
  expect_lt(f_bins$n_min_units, f_base$n_min_units)

  # independent dependence -> strictly lower n_min_units
  f_ind <- check_feasibility(
    data = NULL, n_units = 80L, n_vars = 4L,
    privacy = dp_control(epsilon = 1.0, delta = 1e-5, mechanism = "gaussian",
                         dependence = "independent", bins = 8L, domain = "public", max_rows_per_person = 1L)
  )
  expect_lt(f_ind$n_min_units, f_base$n_min_units)

  # Higher contribution cap -> strictly higher n_min_units
  f_cap <- check_feasibility(
    data = NULL, n_units = 80L, n_vars = 4L,
    privacy = dp_control(epsilon = 1.0, delta = 1e-5, mechanism = "gaussian",
                         dependence = "tree", bins = 8L, domain = "public", max_rows_per_person = 3L)
  )
  expect_gt(f_cap$n_min_units, f_base$n_min_units)

  # domain = "dp" reserves domain_frac -> strictly higher n_min_units than domain = "public"
  f_dom <- check_feasibility(
    data = NULL, n_units = 80L, n_vars = 4L,
    privacy = dp_control(epsilon = 1.0, delta = 1e-5, mechanism = "gaussian",
                         dependence = "tree", bins = 8L, domain = "dp", domain_frac = 0.2,
                         max_rows_per_person = 1L)
  )
  expect_gt(f_dom$n_min_units, f_base$n_min_units)

  # Laplace (delta = 0) works
  f_lap <- check_feasibility(
    data = NULL, n_units = 500L, n_vars = 3L,
    privacy = dp_control(epsilon = 2.0, delta = 0, mechanism = "laplace",
                         dependence = "independent", bins = 4L, domain = "public", max_rows_per_person = 1L)
  )
  expect_true(is.finite(f_lap$dp_details$sigma_cell) && f_lap$dp_details$sigma_cell > 0)

  # Supplying real data under Track B marks metadata_only = FALSE and emits custodian note
  df_tmp <- data.frame(id = 1:80, x1 = rnorm(80), x2 = rnorm(80), x3 = rnorm(80), x4 = rnorm(80))
  f_cust <- check_feasibility(df_tmp, ~ id, privacy = dp_g_tree)
  expect_false(isTRUE(f_cust$metadata_only))
  expect_true(any(grepl("custodian", f_cust$flags$issue, ignore.case = TRUE)))
})

test_that("check_feasibility audits rel_schema tables, active-parent sparsity, and DP sequential guard", {
  set.seed(5003)
  dim_lk <- data.frame(lk_id = 1:4, lbl = c("A", "B", "C", "D"), stringsAsFactors = FALSE)
  dim_p <- data.frame(pid = 1:120, age = sample(25:75, 120L, TRUE))
  # Only 10 active parents (>90% zero-inflation)
  c_sparse <- data.frame(cid = 1:30, pid = rep(1:10, each = 3L), lk_id = sample(1:4, 30L, TRUE),
                         val = stats::rnorm(30L, 10, 2))
  sch <- rel_schema(
    tables = list(dim_lk = dim_lk, dim_p = dim_p, c_sparse = c_sparse),
    roles = list(dim_lk = "lookup", dim_p = "entity", c_sparse = "fact"),
    pk = list(dim_lk = "lk_id", dim_p = "pid", c_sparse = "cid"),
    fks = list(rel_fk("c_sparse", "pid", "dim_p", "pid"),
               rel_fk("c_sparse", "lk_id", "dim_lk", "lk_id")),
    sibling_bridge = "sequential"
  )

  f_rel <- check_feasibility(sch)
  expect_s3_class(f_rel, "flexsynth_feasibility")
  expect_equal(f_rel$verdict, "INFEASIBLE")
  expect_false("dim_lk" %in% f_rel$tables$table[f_rel$tables$role == "entity"])
  expect_true(any(f_rel$edges$child == "c_sparse" & f_rel$edges$verdict == "INFEASIBLE"))

  dp_cfg <- dp_control(epsilon = 2.0, delta = 1e-5, mechanism = "gaussian",
                       max_rows_per_person = 3L, domain = "dp")
  f_rel_dp <- check_feasibility(sch, privacy = dp_cfg)
  expect_equal(f_rel_dp$verdict, "INFEASIBLE")
  expect_true(any(grepl("sequential", f_rel_dp$flags$issue, ignore.case = TRUE)))
})

test_that("check_feasibility S3 methods print/summary/as.data.frame/plot are CRAN-hygienic", {
  set.seed(5004)
  df <- data.frame(id = 1:40, x1 = rnorm(40), x2 = rnorm(40), x3 = rnorm(40), x4 = rnorm(40))
  f <- check_feasibility(df, ~ id)
  out_p <- paste(utils::capture.output(print(f)), collapse = "\n")
  expect_match(out_p, "MARGINAL|INFEASIBLE")
  expect_match(out_p, "upsampl", ignore.case = TRUE)
  expect_true(length(utils::capture.output(summary(f))) >= 1L)
  expect_true(is.data.frame(as.data.frame(f)) && nrow(as.data.frame(f)) >= 1L)

  seed_ref <- .Random.seed
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  pb <- graphics::par(c("mfrow", "mar", "oma"))
  expect_invisible(plot(f))
  pa <- graphics::par(c("mfrow", "mar", "oma"))
  expect_identical(pb, pa)
  expect_identical(.Random.seed, seed_ref)
})
