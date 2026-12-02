test_that("linear and GLM methods handle upstream NAs, 1-level factors, and unseen complete-case levels", {
  set.seed(5004)
  n <- 240L
  reg <- factor(sample(c("N", "C", "S"), n, TRUE))
  edu <- factor(sample(c("P", "S", "U"), n, TRUE))
  lvl_rare <- factor(sample(c("A", "B", "RARE_NA_ONLY"), n, TRUE, prob = c(0.45, 0.45, 0.10)))
  const_f <- factor(rep("ONLY", n))
  x_num <- round(stats::rnorm(n, 40, 12), 1)
  bin_y <- factor(sample(c("no", "yes"), n, TRUE))
  mul_y <- factor(sample(c("c1", "c2", "c3"), n, TRUE))
  cnt_y <- stats::rpois(n, 3.5)
  num_y <- round(20 + 0.5 * x_num + stats::rnorm(n, 0, 4), 2)

  # Introduce NAs on predictors AND ensure RARE_NA_ONLY only exists when target is NA
  reg[1:12] <- NA
  edu[10:25] <- NA
  x_num[5:18] <- NA
  na_rows <- lvl_rare == "RARE_NA_ONLY"
  mul_y[na_rows] <- NA
  bin_y[na_rows] <- NA
  cnt_y[na_rows] <- NA
  num_y[na_rows] <- NA
  # Make lvl_rare == "RARE_NA_ONLY" guarantee NA in targets so complete-case training lacks that level
  mul_y[1:10] <- NA; bin_y[1:10] <- NA; cnt_y[1:10] <- NA; num_y[1:10] <- NA
  edu[1:10] <- NA

  df <- data.frame(
    id = seq_len(n),
    reg = reg, edu = edu, lvl_rare = lvl_rare, const_f = const_f, x_num = x_num,
    bin_y = bin_y, mul_y = mul_y, cnt_y = cnt_y, num_y = num_y
  )

  for (prop_flag in c(FALSE, TRUE)) {
    res <- expect_no_error(
      synth(df, ~ id,
            tuning = synth_control(
              proper = prop_flag,
              method = c(reg = "polyreg", edu = "polyreg", lvl_rare = "cart",
                         const_f = "sample", x_num = "pmm",
                         bin_y = "logreg", mul_y = "polyreg",
                         cnt_y = "poisson", num_y = "norm")
            ),
            seed = 5004)
    )
    syn <- as.data.frame(res)
    expect_identical(nrow(syn), n)
    expect_identical(levels(syn$mul_y), levels(df$mul_y))
    expect_identical(levels(syn$bin_y), levels(df$bin_y))
    expect_true(all(syn$cnt_y[!is.na(syn$cnt_y)] >= 0))

    r_nr <- expect_no_error(
      synth(df, ~ id,
            tuning = synth_control(
              proper = prop_flag,
              method = c(reg = "sample", edu = "sample", lvl_rare = "sample",
                         const_f = "sample", x_num = "sample",
                         bin_y = "sample", mul_y = "sample",
                         cnt_y = "normrank", num_y = "pmm")
            ),
            seed = 5005)
    )
    expect_identical(nrow(as.data.frame(r_nr)), n)
  }

  # Degenerate all-constant-factor predictors: clean marginal fallback across all 6 methods
  deg <- data.frame(
    id = 1:60,
    c1 = factor(rep("A", 60)),
    c2 = factor(c(rep("X", 55), rep(NA_character_, 5))),
    num_y = stats::rnorm(60, 10, 2),
    rnk_y = stats::rnorm(60, 5, 1),
    pmm_y = stats::rnorm(60, 3, 1),
    bin_y = factor(sample(c("N", "Y"), 60, TRUE)),
    mul_y = factor(sample(c("P", "Q", "R"), 60, TRUE)),
    cnt_y = stats::rpois(60, 2)
  )
  deg$num_y[56:60] <- NA
  r_deg <- expect_no_error(
    synth(deg, ~ id,
          tuning = synth_control(
            method = c(c1 = "sample", c2 = "sample", num_y = "norm",
                       rnk_y = "normrank", pmm_y = "pmm",
                       bin_y = "logreg", mul_y = "polyreg", cnt_y = "poisson")
          ),
          seed = 5006)
  )
  expect_identical(nrow(as.data.frame(r_deg)), 60L)
})

test_that("factor unit IDs with unused levels work in longitudinal, 3-level nested, constrained, and DP modes", {
  set.seed(5030)
  df <- data.frame(
    id  = factor(rep(c("S1", "S2", "S3", "S4"), each = 6L),
                 levels = c("UNUSED_0", "S1", "S2", "S3", "S4", "UNUSED_Z")),
    yr  = rep(c(2020L, 2020L, 2020L, 2021L, 2021L, 2021L), times = 4L),
    wk  = rep(1:3, times = 8L),
    val = round(stats::rnorm(24L, 100, 15), 1),
    grp = factor(rep(c("G1", "G2"), each = 12L))
  )

  for (cm in c("marginal", "conditional")) {
    res <- expect_no_error(
      synth(df, ~ id / yr / wk, method = "cart",
            tuning = synth_control(count_model = cm),
            constraints = list(rule(val > 0)),
            seed = 5030)
    )
    syn <- as.data.frame(res)
    expect_gt(nrow(syn), 0L)
    expect_true(all(syn$val > 0))
  }

  # Also test unused factor ID levels in Track B flat DP (dp_contribution_bound)
  df_flat <- data.frame(
    id = factor(c("A", "B", "C", "D"), levels = c("UNUSED", "A", "B", "C", "D")),
    x  = c(10, 20, 30, 40),
    y  = factor(c("u", "v", "u", "v"))
  )
  r_dp <- expect_no_error(
    synth(df_flat, ~ id,
          privacy = dp_control(epsilon = 3, delta = 1e-5, mechanism = "gaussian", domain = "dp"),
          seed = 5031)
  )
  expect_gt(nrow(as.data.frame(r_dp)), 0L)
})
