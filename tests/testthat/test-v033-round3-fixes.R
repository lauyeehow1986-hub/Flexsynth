# Regression tests for the 2 genuine bugs uncovered in Round 3 (v0.3.3).

test_that("ctree_fit handles >=31-level unordered predictors and 1-class targets cleanly", {
  skip_if_not_installed("partykit")
  set.seed(1101)

  # >=31-level unordered predictors (mirroring MASS::Cars93 Model & Manufacturer)
  df <- data.frame(
    id    = 1:93,
    model = factor(sprintf("m_%02d", 1:93)),
    mfr   = factor(rep(sprintf("mk_%02d", 1:35), length.out = 93)),
    x     = rnorm(93),
    type  = factor(sample(c("Small", "Midsize", "Large"), 93, replace = TRUE))
  )
  setTimeLimit(elapsed = 10, transient = TRUE)
  on.exit(setTimeLimit(cpu = Inf, elapsed = Inf), add = TRUE)
  res <- synth(df, ~ id, method = "ctree", seed = 1102)
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), 93L)

  # Rare binary target with proper = TRUE (bootstrap may draw 1 class)
  df_rare <- data.frame(
    id = 1:40,
    x  = rnorm(40),
    y  = factor(c("rare", rep("common", 39)))
  )
  for (s in 1:5) {
    r_rare <- synth(df_rare, ~ id, method = "ctree",
                    tuning = synth_control(proper = TRUE), seed = s)
    expect_equal(nrow(as.data.frame(r_rare)), 40L)
  }
})

test_that("Track B DP preserves ordered S3 factor class across flat and longitudinal modes", {
  set.seed(1103)

  df_flat <- data.frame(
    id      = 1:80,
    ord_col = ordered(sample(c("low", "med", "high"), 80, replace = TRUE),
                      levels = c("low", "med", "high")),
    grp     = factor(sample(c("A", "B"), 80, replace = TRUE)),
    val     = rnorm(80, 10, 2)
  )
  res_flat <- synth(df_flat, ~ id,
                    privacy = dp_control(epsilon = 2.5, delta = 1e-5,
                                         mechanism = "gaussian", domain = "dp"),
                    seed = 1104)
  syn_flat <- as.data.frame(res_flat)
  expect_true(is.ordered(syn_flat$ord_col))
  expect_identical(levels(syn_flat$ord_col), levels(df_flat$ord_col))
  expect_false(is.ordered(syn_flat$grp))

  # Longitudinal DP with ordered structural index and ordered time-varying column
  df_long <- data.frame(
    id       = rep(1:30, each = 3),
    occasion = ordered(rep(c("T1", "T2", "T3"), times = 30), levels = c("T1", "T2", "T3")),
    sev      = ordered(sample(c("mild", "mod", "sev"), 90, replace = TRUE),
                       levels = c("mild", "mod", "sev")),
    score    = rnorm(90, 50, 10)
  )
  res_long <- synth(df_long, ~ id / occasion,
                    privacy = dp_control(epsilon = 3.0, delta = 1e-5,
                                         mechanism = "gaussian", longitudinal = TRUE,
                                         max_rows_per_person = 3L, domain = "dp"),
                    seed = 1105)
  syn_long <- as.data.frame(res_long)
  expect_true(is.ordered(syn_long$occasion))
  expect_true(is.ordered(syn_long$sev))
})
