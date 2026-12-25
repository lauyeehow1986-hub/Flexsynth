# Regression tests for v0.5.8 (Round 9 invalid multibyte string safety)

test_that("ctree, norm, logreg, diagnose, and plot handle invalid multibyte byte strings", {
  skip_if_not_installed("partykit")
  set.seed(909)
  bad1 <- rawToChar(as.raw(c(0x61, 0xff, 0xfe, 0x62)))
  bad2 <- rawToChar(as.raw(c(0x63, 0x80, 0x92, 0x64)))
  Encoding(bad1) <- "UTF-8"
  Encoding(bad2) <- "UTF-8"

  n <- 60L
  df <- data.frame(
    id = seq_len(n),
    bad_cat = rep(c(bad1, bad2, "ok"), length.out = n),
    x = rnorm(n),
    y_bin = factor(rep(c("A", "B"), length.out = n)),
    stringsAsFactors = FALSE
  )

  # ctree
  expect_no_error({
    rc <- synth(df, ~ id, method = "ctree", seed = 909)
    expect_equal(nrow(as.data.frame(rc)), n)
  })

  # norm + logreg with bad_cat predictor
  expect_no_error({
    rp <- synth(
      df, ~ id, method = "sample",
      tuning = synth_control(method = list(bad_cat = "sample", x = "norm", y_bin = "logreg")),
      seed = 909
    )
    expect_equal(nrow(as.data.frame(rp)), n)
  })

  # diagnose + plot
  dg <- diagnose(df, df, vars = c("bad_cat", "x"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(dg))
})
