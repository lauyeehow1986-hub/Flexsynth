# Regression tests for v0.5.6 (Round 7 1,000-dataset validation fixes)

test_that("ctree_fit() handles all-NA predictor columns without inum interval error", {
  skip_if_not_installed("partykit")
  set.seed(707)
  n <- 60L
  df <- data.frame(
    id = seq_len(n),
    all_na = rep(NA_real_, n),
    x = rnorm(n),
    y = rnorm(n)
  )
  expect_no_error({
    res <- synth(df, ~ id, method = "ctree", seed = 707)
    expect_equal(nrow(as.data.frame(res)), n)
  })
})

test_that("ctree_fit() handles singleton and ultra-long string responses without truncated term warnings", {
  skip_if_not_installed("partykit")
  set.seed(708)
  n <- 60L
  long_resp <- vapply(seq_len(n), function(i) {
    paste(c(sprintf("R%03d", i), rep("xyz1234567", 600L)), collapse = "_")
  }, character(1L))
  long_rep <- rep(long_resp[1:3], length.out = n)
  df <- data.frame(
    id = seq_len(n),
    x = rnorm(n),
    resp_sing = long_resp,
    resp_rep = long_rep,
    stringsAsFactors = FALSE
  )
  expect_no_warning(expect_no_error({
    res <- synth(df, ~ id, method = "ctree", seed = 708)
    syn <- as.data.frame(res)
    expect_equal(nrow(syn), n)
    expect_true(all(syn$resp_sing %in% df$resp_sing))
    expect_true(all(syn$resp_rep %in% df$resp_rep))
  }))
})

test_that("plot.flexsynth_diagnostics() sanitizes tab/control characters in categorical labels", {
  set.seed(709)
  real <- data.frame(
    id = 1:30,
    cat = rep(c("alpha\tbeta", "gamma\ndelta", "ok"), length.out = 30L),
    stringsAsFactors = FALSE
  )
  dg <- diagnose(real, real, vars = "cat")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(expect_no_error(plot(dg)))
})
