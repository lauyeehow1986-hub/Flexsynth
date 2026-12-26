test_that("ctree_fit finishes quickly on multiple high-cardinality unordered categoricals", {
  skip_if_not_installed("partykit")
  set.seed(7201)
  n <- 240L
  df <- data.frame(
    id = seq_len(n),
    c1 = factor(sample(paste0("A", seq_len(60L)), n, TRUE)),
    c2 = factor(sample(paste0("B", seq_len(55L)), n, TRUE)),
    c3 = factor(sample(paste0("C", seq_len(45L)), n, TRUE)),
    c4 = factor(sample(paste0("D", seq_len(50L)), n, TRUE)),
    c5 = factor(sample(paste0("E", seq_len(35L)), n, TRUE)),
    c6 = factor(sample(paste0("F", seq_len(40L)), n, TRUE))
  )
  t0 <- proc.time()[["elapsed"]]
  res <- synth(df, ~ id, method = "ctree", tuning = synth_control(proper = TRUE), seed = 1)
  dt <- proc.time()[["elapsed"]] - t0
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)
  expect_lt(dt, 10)
  expect_true(all(levels(syn$c1) %in% levels(df$c1)))
})
