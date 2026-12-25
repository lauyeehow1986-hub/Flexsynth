# Regression tests for v0.5.7 (Round 8 1,000-dataset validation fix)

test_that("ctree_fit() drops constant huge-magnitude numeric predictors to avoid inum non-unique breaks", {
  skip_if_not_installed("partykit")
  set.seed(808)
  n <- 60L
  df <- data.frame(
    id = seq_len(n),
    scrape_id = rep(2.0181206123456e13, n),
    const_cat = rep("same", n),
    x = rnorm(n),
    y = rnorm(n),
    stringsAsFactors = FALSE
  )
  expect_no_error({
    res <- synth(df, ~ id, method = "ctree", seed = 808)
    syn <- as.data.frame(res)
    expect_equal(nrow(syn), n)
    expect_true(all(syn$scrape_id == df$scrape_id[1L]))
    expect_true(all(syn$const_cat == "same"))
  })
})
