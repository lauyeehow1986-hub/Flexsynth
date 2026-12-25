# Regression tests for v0.5.3 (Round 4 1,000-dataset validation fixes)

test_that("ctree_fit(proper = TRUE) drops unused factor levels so predict.party never sees new levels", {
  skip_if_not_installed("partykit")
  set.seed(404)
  n <- 120L
  rare_levs <- c(rep("A", 50), rep("B", 40), rep("C", 29), "RARE_ONE")
  f_col <- factor(rare_levs, levels = c("A", "B", "C", "RARE_ONE", "UNUSED_FIVE"))
  df <- data.frame(
    id = seq_len(n),
    grp = f_col,
    y = rnorm(n, mean = as.numeric(f_col))
  )
  for (s in 1:12) {
    res <- synth(df, ~ id, method = "ctree",
                 tuning = synth_control(proper = TRUE,
                                        method = list(grp = "sample", y = "ctree")),
                 seed = s)
    expect_equal(nrow(as.data.frame(res)), n)
  }
})

test_that("norm, normrank, and pmm handle Inf/-Inf values without qr() or rnorm() errors", {
  set.seed(17)
  n <- 40L
  df <- data.frame(
    id = seq_len(n),
    start = seq(0, 280, length.out = n),
    end = c(seq(12, 290, length.out = n - 1L), Inf),
    count = c(rep(0, 25), seq_len(15))
  )
  for (m_nm in c("norm", "normrank", "pmm")) {
    expect_no_warning(expect_no_error({
      res <- synth(df, ~ id, method = "sample",
                   tuning = synth_control(method = list(start = m_nm, end = m_nm, count = m_nm)),
                   seed = 17)
      expect_equal(nrow(as.data.frame(res)), n)
    }))
  }
})

test_that("dp_decode() avoids 32-bit integer overflow warning on large integer-valued doubles", {
  set.seed(99)
  n <- 60L
  big_ids <- rep(c(3887201482, 3887201495, 3887201510), length.out = n)
  df <- data.frame(
    uid = rep(seq_len(20L), each = 3L),
    vis = rep(1:3, times = 20L),
    big_val = big_ids,
    grp = factor(rep(c("a", "b"), length.out = n))
  )
  dp <- dp_control(epsilon = 4.0, delta = 1e-5, mechanism = "gaussian",
                   max_rows_per_person = 3L, bins = 4L, domain = "dp")
  expect_no_warning({
    res <- synth(df, ~ uid / vis, privacy = dp, seed = 99)
    syn <- as.data.frame(res)
    expect_true(is.numeric(syn$big_val))
    expect_true(all(!is.na(syn$big_val)))
  })
})
