test_that("synth_control validates weights and Track B fails closed on weights", {
  expect_null(synth_control()$weights)
  expect_identical(synth_control(weights = "sw")$weights, "sw")
  expect_equal(synth_control(weights = c(1, 2, 3))$weights, c(1, 2, 3))

  expect_error(synth_control(weights = c(1, 0, 2)))
  expect_error(synth_control(weights = c(1, -2, 3)))
  expect_error(synth_control(weights = c(1, NA, 3)))
  expect_error(synth_control(weights = c(1, Inf, 3)))
  expect_error(synth_control(weights = ""))
  expect_error(synth_control(weights = c("a", "b")))

  df <- data.frame(id = 1:30, x = stats::rnorm(30))
  dp <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian", domain = "dp")
  expect_error(
    synth(df, ~ id, tuning = synth_control(weights = rep(1, 30)), privacy = dp),
    "rake_weights|weights", ignore.case = TRUE
  )
})

test_that("Track A weighted synthesis shifts synthetic distributions toward weighted target", {
  set.seed(7101)
  n <- 300L
  grp <- factor(rep(c("A", "B"), each = n / 2L), levels = c("A", "B"))
  x <- ifelse(grp == "A", stats::rnorm(n, 10, 2), stats::rnorm(n, 30, 2))
  y <- factor(ifelse(grp == "A",
                     sample(c("no", "yes"), n, TRUE, prob = c(0.85, 0.15)),
                     sample(c("no", "yes"), n, TRUE, prob = c(0.15, 0.85))),
              levels = c("no", "yes"))
  sw <- ifelse(grp == "B", 10, 1)
  df <- data.frame(id = seq_len(n), grp = grp, x = x, y = y, sw = sw)

  # Weighted by column name preserves column order and total weight sum
  res_cart <- synth(df, ~ id, method = "cart", tuning = synth_control(weights = "sw"), seed = 1)
  sc <- as.data.frame(res_cart)
  expect_equal(names(sc), names(df))
  expect_equal(sum(sc$sw), sum(sw), tolerance = 1e-6)
  expect_gt(mean(sc$grp == "B"), 0.80)
  expect_gt(mean(sc$x), 24)

  # Weighted parametric methods (norm, logreg) + numeric vector weights
  res_par <- synth(
    df[c("id", "grp", "x", "y")], ~ id,
    tuning = synth_control(weights = sw, method = c(grp = "sample", x = "norm", y = "logreg")),
    seed = 2
  )
  sp <- as.data.frame(res_par)
  expect_gt(mean(sp$grp == "B"), 0.80)
  expect_gt(mean(sp$x), 24)
  expect_gt(mean(sp$y == "yes"), 0.70)

  # Weighted forest
  res_for <- synth(df[c("id", "grp", "x")], ~ id, method = "forest",
                   tuning = synth_control(weights = sw, forest = list(ntree = 10L)),
                   seed = 3)
  expect_gt(mean(as.data.frame(res_for)$grp == "B"), 0.80)

  # Longitudinal unit weights
  n_u <- 80L
  ug <- rep(c("A", "B"), each = n_u / 2L)
  df_lg <- data.frame(
    id = rep(seq_len(n_u), each = 2L),
    visit = rep(1:2, times = n_u),
    grp = factor(rep(ug, each = 2L), levels = c("A", "B")),
    val = rep(ifelse(ug == "B", 50, 10), each = 2L) + stats::rnorm(2L * n_u, 0, 2)
  )
  wl <- ifelse(df_lg$grp == "B", 10, 1)
  syn_lg <- as.data.frame(synth(df_lg, ~ id / visit, tuning = synth_control(weights = wl), seed = 4))
  expect_gt(mean(syn_lg$grp == "B"), 0.80)
})

test_that("rake_weights converges on 1-way and multi-way margins, trims, resamples, and works on Track B", {
  set.seed(7102)
  n <- 400L
  syn <- data.frame(
    sex = factor(sample(c("F", "M"), n, TRUE, prob = c(0.35, 0.65)), levels = c("F", "M")),
    age_grp = factor(sample(c("18-39", "40-64", "65+"), n, TRUE, prob = c(0.25, 0.50, 0.25)),
                     levels = c("18-39", "40-64", "65+")),
    score = stats::rnorm(n, 50, 10)
  )

  # 1-way proportions summing to 1
  targets_p <- list(
    sex = c(F = 0.55, M = 0.45),
    age_grp = c("18-39" = 0.30, "40-64" = 0.45, "65+" = 0.25)
  )
  rk_p <- rake_weights(syn, targets_p)
  expect_s3_class(rk_p, "flexsynth_raked")
  expect_true(isTRUE(rk_p$converged))
  expect_lt(rk_p$max_rel_error, 1e-5)
  w <- weights(rk_p)
  expect_equal(length(w), n)
  expect_equal(sum(w), n, tolerance = 1e-4)
  expect_equal(sum(w[syn$sex == "F"]) / sum(w), 0.55, tolerance = 1e-5)
  expect_equal(sum(w[syn$age_grp == "18-39"]) / sum(w), 0.30, tolerance = 1e-5)
  expect_equal(rk_p$n_eff, sum(w)^2 / sum(w^2), tolerance = 1e-6)
  expect_equal(rk_p$deff, n / rk_p$n_eff, tolerance = 1e-6)

  # 1-way population counts
  targets_cnt <- list(sex = c(F = 5500, M = 4500))
  rk_c <- rake_weights(syn, targets_cnt)
  expect_equal(sum(weights(rk_c)), 10000, tolerance = 1e-4)
  expect_equal(sum(weights(rk_c)[syn$sex == "F"]), 5500, tolerance = 1e-3)

  # Multi-way contingency data.frame (with Freq column)
  joint_df <- expand.grid(sex = c("F", "M"), age_grp = c("18-39", "40-64", "65+"),
                          stringsAsFactors = FALSE)
  joint_df$Freq <- c(150, 120, 220, 210, 160, 140)
  rk_j <- rake_weights(syn, list(joint = joint_df))
  expect_true(isTRUE(rk_j$converged))
  wj <- weights(rk_j)
  expect_equal(sum(wj[syn$sex == "F" & syn$age_grp == "18-39"]), 150, tolerance = 1e-3)

  # Weight trimming cap & floor
  rk_t <- rake_weights(syn, targets_p, floor = 0.5, cap = 2.0)
  wt <- weights(rk_t)
  expect_gte(min(wt), 0.5 - 1e-8)
  expect_lte(max(wt), 2.0 + 1e-8)

  # Resample = TRUE returns unweighted calibrated data.frame
  rk_rs <- rake_weights(syn, targets_p, resample = TRUE, n = 600L, seed = 99)
  df_rs <- as.data.frame(rk_rs)
  expect_equal(nrow(df_rs), 600L)
  expect_lt(abs(mean(df_rs$sex == "F") - 0.55), 0.03)
  expect_lt(abs(mean(df_rs$age_grp == "18-39") - 0.30), 0.03)

  # S3 print / summary / Track B DP post-processing
  expect_true(length(utils::capture.output(print(rk_p))) >= 1L)
  expect_true(length(utils::capture.output(summary(rk_p))) >= 1L)

  dp_df <- data.frame(id = seq_len(n), sex = syn$sex, age_grp = syn$age_grp)
  res_dp <- synth(dp_df, ~ id, privacy = dp_control(epsilon = 3, delta = 1e-5, mechanism = "gaussian"), seed = 5)
  rk_dp <- rake_weights(res_dp, targets_p)
  expect_true(isTRUE(rk_dp$converged))
})

test_that("diagnose supports survey weights and syn_weights accurately", {
  set.seed(7103)
  n <- 300L
  grp <- factor(rep(c("A", "B"), each = n / 2L), levels = c("A", "B"))
  x <- ifelse(grp == "A", stats::rnorm(n, 10, 2), stats::rnorm(n, 30, 2))
  sw <- ifelse(grp == "B", 10, 1)
  real <- data.frame(id = seq_len(n), grp = grp, x = x)

  res_w <- synth(real, ~ id, tuning = synth_control(weights = sw), seed = 10)
  syn_w <- as.data.frame(res_w)

  d_unw <- diagnose(real, syn_w, vars = c("grp", "x"))
  d_w   <- diagnose(real, syn_w, vars = c("grp", "x"), weights = sw)
  expect_lt(d_w$univariate$distance[d_w$univariate$variable == "grp"],
            d_unw$univariate$distance[d_unw$univariate$variable == "grp"])
  expect_lt(d_w$univariate$distance[d_w$univariate$variable == "x"],
            d_unw$univariate$distance[d_unw$univariate$variable == "x"])

  # syn_weights with rake_weights yields near-zero TVD on raked margins
  rk <- rake_weights(syn_w, list(grp = c(A = 0.5, B = 0.5)))
  d_rk <- diagnose(real, syn_w, vars = c("grp", "x"), syn_weights = weights(rk))
  expect_lt(d_rk$univariate$distance[d_rk$univariate$variable == "grp"], 1e-4)

  # Default weights = NULL unchanged
  expect_identical(d_unw$univariate$distance,
                   diagnose(real, syn_w, vars = c("grp", "x"), weights = NULL)$univariate$distance)
})
