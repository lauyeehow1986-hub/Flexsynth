# Regression tests for v0.5.4 (Round 5 1,000-dataset validation fix)

test_that("prune_linear_predictors() drops ultra-long free-text blob predictors to avoid truncated term names", {
  set.seed(505)
  n <- 60L
  long_vals <- vapply(seq_len(n), function(i) {
    paste(c(sprintf("id%03d", i), rep("abcdefghij", 700L)), collapse = "_")
  }, character(1L))
  expect_gt(max(nchar(long_vals)), 7000L)

  df <- data.frame(
    id = seq_len(n),
    blob = long_vals,
    x = rnorm(n),
    y = rnorm(n),
    y_bin = factor(sample(c("A", "B"), n, replace = TRUE)),
    stringsAsFactors = FALSE
  )

  expect_no_warning({
    res <- synth(
      df, ~ id, method = "sample",
      tuning = synth_control(method = list(blob = "sample", x = "sample", y = "norm", y_bin = "logreg")),
      seed = 505
    )
    syn <- as.data.frame(res)
    expect_equal(nrow(syn), n)
    expect_true(all(syn$blob %in% df$blob))
  })
})
