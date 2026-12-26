test_that("ctree_fit handles large-magnitude numeric predictors without inum breaks collision", {
  skip_if_not_installed("partykit")
  set.seed(7301)
  n <- 108L
  df <- data.frame(
    id = seq_len(n),
    code_a = sample(c(1.76834e11, 2.76834e11), n, TRUE),
    code_b = sample(c(-3.5e10, -2.5e10), n, TRUE),
    grp = factor(sample(c("G1", "G2", "G3"), n, TRUE)),
    val = rnorm(n, 10, 2)
  )
  res <- expect_no_error(synth(df, ~ id, method = "ctree", seed = 1))
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)
  expect_true(all(syn$code_a %in% unique(df$code_a)))
  expect_true(all(syn$code_b %in% unique(df$code_b)))
})

test_that("ctree_fit handles extreme-range double predictors with infinite span", {
  skip_if_not_installed("partykit")
  set.seed(7302)
  n <- 60L
  df <- data.frame(
    id = seq_len(n),
    huge = sample(c(-1e308, 1e308), n, TRUE),
    grp = factor(sample(c("A", "B"), n, TRUE))
  )
  res <- expect_no_error(synth(df, ~ id, method = "ctree", seed = 2))
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)
  expect_true(all(syn$huge %in% c(-1e308, 1e308)))
})
