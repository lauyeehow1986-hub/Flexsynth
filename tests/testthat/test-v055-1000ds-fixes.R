# Regression tests for v0.5.5 (Round 6 high-cardinality pMSE & linear predictor bounding)

test_that("diagnose() completes quickly on high-cardinality categorical columns", {
  set.seed(606)
  n <- 600L
  df <- data.frame(
    id = seq_len(n),
    c1 = sprintf("A_%03d", seq_len(n) %% 300L),
    c2 = sprintf("B_%03d", (seq_len(n) * 7L) %% 300L),
    c3 = sprintf("C_%03d", (seq_len(n) * 13L) %% 300L),
    c4 = sprintf("D_%03d", (seq_len(n) * 19L) %% 300L),
    x1 = rnorm(n),
    x2 = rnorm(n),
    stringsAsFactors = FALSE
  )
  t0 <- proc.time()[["elapsed"]]
  dg <- diagnose(df, df, vars = c("c1", "c2", "c3", "c4", "x1", "x2"))
  dt <- proc.time()[["elapsed"]] - t0

  expect_s3_class(dg, "flexsynth_diagnostics")
  expect_false(is.null(dg$pmse))
  expect_true(is.finite(dg$pmse$pmse))
  expect_lt(dt, 3)
})

test_that("norm, logreg, and polyreg cap high-cardinality categorical predictors cleanly", {
  set.seed(607)
  n <- 250L
  df <- data.frame(
    id = seq_len(n),
    c1 = sprintf("A_%03d", seq_len(n) %% 180L),
    c2 = sprintf("B_%03d", (seq_len(n) * 3L) %% 180L),
    y_num = rnorm(n),
    y_bin = factor(sample(c("yes", "no"), n, replace = TRUE)),
    y_tri = factor(sample(c("r", "g", "b"), n, replace = TRUE)),
    stringsAsFactors = FALSE
  )
  t0 <- proc.time()[["elapsed"]]
  expect_no_warning({
    res <- synth(
      df, ~ id, method = "sample",
      tuning = synth_control(method = list(
        c1 = "sample", c2 = "sample", y_num = "norm", y_bin = "logreg", y_tri = "polyreg"
      )),
      seed = 607
    )
    syn <- as.data.frame(res)
    expect_equal(nrow(syn), n)
    expect_true(all(syn$c1 %in% df$c1))
    expect_true(all(syn$c2 %in% df$c2))
  })
  dt <- proc.time()[["elapsed"]] - t0
  expect_lt(dt, 3)
})
