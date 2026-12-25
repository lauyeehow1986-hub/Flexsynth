# Regression tests for v0.5.2 (Round 2 1,000-dataset validation fixes)

test_that("plot.flexsynth_diagnostics() handles all-NA, single-point, temporal NA, and empty vars", {
  real <- data.frame(
    id = 1:40,
    all_na = rep(NA_real_, 40),
    one_pt = c(3.5, rep(NA_real_, 39)),
    dt_na = as.Date(rep(NA_character_, 40)),
    good = rnorm(40)
  )
  syn <- real
  dg <- diagnose(real, syn, vars = c("all_na", "one_pt", "dt_na", "good"))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  pb <- graphics::par(c("mfrow", "mar", "oma"))
  expect_no_error(plot(dg))
  pa <- graphics::par(c("mfrow", "mar", "oma"))
  expect_identical(pb, pa)

  # Empty vars selection returns invisibly without error
  expect_no_error(plot(dg, vars = character(0)))
})

test_that("logreg_fit() supports binary factors with unused declared levels (unordered and ordered)", {
  set.seed(123)
  n <- 100L
  df <- data.frame(
    id = seq_len(n),
    x = rnorm(n),
    y_unord = factor(sample(c("1", "2"), n, replace = TRUE), levels = c("1", "2", "3", "4")),
    y_ord = ordered(sample(c("low", "mid"), n, replace = TRUE), levels = c("low", "mid", "high"))
  )

  res <- synth(
    df, ~ id, method = "sample",
    tuning = synth_control(method = list(x = "sample", y_unord = "logreg", y_ord = "logreg")),
    seed = 123
  )
  s <- as.data.frame(res)
  expect_identical(levels(s$y_unord), c("1", "2", "3", "4"))
  expect_true(all(as.character(s$y_unord) %in% c("1", "2")))
  expect_true(is.ordered(s$y_ord))
  expect_identical(levels(s$y_ord), c("low", "mid", "high"))
  expect_true(all(as.character(s$y_ord) %in% c("low", "mid")))

  # Rare binary factor under proper = TRUE (bootstrap may drop one class)
  df_rare <- data.frame(
    id = seq_len(40L),
    x = rnorm(40L),
    y_bin = factor(c("yes", rep("no", 39L)), levels = c("yes", "no", "unknown"))
  )
  expect_no_error(
    synth(df_rare, ~ id, method = "sample",
          tuning = synth_control(proper = TRUE, method = list(x = "sample", y_bin = "logreg")),
          seed = 7)
  )

  # Truly 3-observed-level factor still fails cleanly
  df3 <- data.frame(
    id = seq_len(60L),
    x = rnorm(60L),
    y3 = factor(sample(c("A", "B", "C"), 60L, replace = TRUE))
  )
  expect_error(
    synth(df3, ~ id, method = "sample",
          tuning = synth_control(method = list(x = "sample", y3 = "logreg")),
          seed = 1),
    "needs a binary \\(2-level\\) categorical or logical target"
  )
})
