# Regression tests for v0.5.1 (Round 1 1,000-dataset validation fixes)

test_that("cramers_v() and diagnose() handle zero-row/zero-col/empty contingency tables", {
  # Unused levels with only 1 observed level per variable
  a <- factor(rep("x", 10), levels = c("x", "y"))
  b <- factor(rep("p", 10), levels = c("p", "q"))
  expect_true(is.na(flexsynth:::cramers_v(a, b)))

  # Disjoint non-NA rows: every complete pair is empty
  a2 <- factor(c(rep("x", 5), rep("y", 5), rep(NA, 10)), levels = c("x", "y"))
  b2 <- factor(c(rep(NA, 10), rep("p", 5), rep("q", 5)), levels = c("p", "q"))
  expect_true(is.na(flexsynth:::cramers_v(a2, b2)))

  # Empty vectors
  expect_true(is.na(flexsynth:::cramers_v(factor(character(0)), factor(character(0)))))

  # End-to-end diagnose() on disjoint categoricals
  real <- data.frame(id = 1:20, a = a2, b = b2)
  syn  <- data.frame(id = 1:20, a = a2, b = b2)
  dg <- diagnose(real, syn, vars = c("a", "b"))
  expect_s3_class(dg, "flexsynth_diagnostics")
})

test_that("smooth_draw() handles NA/NaN, few finite values, integer yref, and all-NA yref", {
  set.seed(1)
  val_na <- c(1.0, 2.0, 3.0, 4.0, NA_real_, NaN, 5.0)
  out <- flexsynth:::smooth_draw(val_na, c(1.0, 2.0, 3.0, 4.0, 5.0))
  expect_equal(length(out), length(val_na))
  expect_true(is.na(out[5L]))
  expect_true(is.nan(out[6L]) || is.na(out[6L]))
  expect_true(all(is.finite(out[c(1:4, 7)])))

  # Fewer than 3 finite values -> returned unchanged
  val_few <- c(1.0, 2.0, NA_real_, NaN)
  expect_identical(flexsynth:::smooth_draw(val_few, c(1.0, 2.0)), val_few)

  # Integer yref stays integer
  val_int <- c(1, 2, 3, 4, 5, NA_real_)
  out_int <- flexsynth:::smooth_draw(val_int, c(1L, 2L, 3L, 4L, 5L))
  expect_type(out_int, "integer")
  expect_true(is.na(out_int[6L]))

  # All-NA yref -> returned unchanged
  expect_identical(flexsynth:::smooth_draw(c(1.0, 2.0, 3.0, 4.0), c(NA_real_, NA_real_)),
                   c(1.0, 2.0, 3.0, 4.0))
})

test_that("logreg and polyreg preserve ordered factor class for downstream cart predictors", {
  set.seed(42)
  n <- 120L
  ord2 <- ordered(sample(c("low", "high"), n, replace = TRUE), levels = c("low", "high"))
  ord3 <- ordered(sample(c("s", "m", "l"), n, replace = TRUE), levels = c("s", "m", "l"))
  y <- rnorm(n, mean = as.numeric(ord2) + as.numeric(ord3))
  df <- data.frame(id = seq_len(n), x = rnorm(n), ord2 = ord2, ord3 = ord3, y = y)

  res <- synth(
    df, ~ id, method = "cart",
    tuning = synth_control(method = list(x = "sample", ord2 = "logreg", ord3 = "polyreg", y = "cart")),
    seed = 42
  )
  s <- as.data.frame(res)
  expect_true(is.ordered(s$ord2))
  expect_true(is.ordered(s$ord3))
  expect_identical(levels(s$ord2), c("low", "high"))
  expect_identical(levels(s$ord3), c("s", "m", "l"))
})

test_that("prune_linear_predictors() demotes >12-level ordered factors to avoid contr.poly overflow", {
  set.seed(7)
  n <- 300L
  hi_ord <- ordered(sample(paste0("L", seq_len(135L)), n, replace = TRUE),
                    levels = paste0("L", seq_len(135L)))
  df <- data.frame(
    id = seq_len(n),
    hi_ord = hi_ord,
    y_num = rnorm(n),
    y_bin = factor(sample(c("A", "B"), n, replace = TRUE))
  )

  for (m_num in c("norm", "pmm")) {
    res <- synth(
      df, ~ id, method = "sample",
      tuning = synth_control(method = list(hi_ord = "sample", y_num = m_num, y_bin = "logreg")),
      seed = 7
    )
    expect_equal(nrow(as.data.frame(res)), n)
  }
})

test_that("synth() and diagnose() handle 1-column matrix columns without nmatrix.1 mismatch", {
  set.seed(11)
  n <- 80L
  df <- data.frame(
    id = seq_len(n),
    x = rnorm(n)
  )
  df$y <- scale(rnorm(n))
  df$z <- matrix(rnorm(n), ncol = 1L)
  expect_true(is.matrix(df$y))
  expect_true(is.matrix(df$z))

  res <- synth(df, ~ id, method = "cart", seed = 11)
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)
  dg <- diagnose(df, syn, vars = c("x", "y", "z"))
  expect_s3_class(dg, "flexsynth_diagnostics")
})

test_that("synth() and diagnose() handle stats::ts columns without [<-.ts errors", {
  set.seed(19)
  n <- 60L
  df <- data.frame(
    id = seq_len(n),
    a = stats::ts(rnorm(n), start = c(2000, 1), frequency = 4),
    b = stats::ts(cumsum(rnorm(n)), start = c(2000, 1), frequency = 4),
    c = rnorm(n)
  )
  res <- synth(df, ~ id, method = "cart", seed = 19)
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)
  dg <- diagnose(df, syn, vars = c("a", "b", "c"))
  expect_s3_class(dg, "flexsynth_diagnostics")
  expect_false(is.null(dg$pmse))
})

test_that("cart_fit() handles high-cardinality singleton and 250-level character targets quickly", {
  set.seed(23)
  n <- 300L
  df <- data.frame(
    id = seq_len(n),
    uid_str = sprintf("P%04d", seq_len(n)),
    city = sample(sprintf("C%03d", seq_len(250L)), n, replace = TRUE),
    x = rnorm(n),
    y = sample(letters[1:4], n, replace = TRUE),
    stringsAsFactors = FALSE
  )
  t0 <- proc.time()[["elapsed"]]
  res <- synth(df, ~ id, method = "cart", seed = 23)
  dt <- proc.time()[["elapsed"]] - t0
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)
  expect_lt(dt, 5)
  expect_true(all(syn$uid_str %in% df$uid_str))
  expect_true(all(syn$city %in% df$city))
})

test_that("validate_synth_inputs() rejects multi-column matrix/array columns with clear message", {
  df_mat <- data.frame(id = 1:20, x = rnorm(20))
  df_mat$m2 <- matrix(1:40, ncol = 2L)
  expect_error(
    synth(df_mat, ~ id, method = "cart"),
    "multi-column matrix/array"
  )

  # Surv-like 2-column matrix column is now natively supported (v0.7.0)
  s_like <- matrix(c(1:20, rep(c(0, 1), 10L)), ncol = 2L, dimnames = list(NULL, c("time", "status")))
  class(s_like) <- "Surv"
  df_surv <- data.frame(id = 1:20, x = rnorm(20))
  df_surv$surv_obj <- I(s_like)
  res_surv <- synth(df_surv, ~ id, method = "cart", seed = 1)
  expect_true(inherits(as.data.frame(res_surv)$surv_obj, "Surv"))
})
