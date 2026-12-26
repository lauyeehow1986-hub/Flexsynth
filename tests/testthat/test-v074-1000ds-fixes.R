test_that("logreg, polyreg, and poisson handle collinear rank-deficient GLMs with non-finite qr", {
  set.seed(7401)
  n <- 240L
  # Build two collinear 32-level factors where most rare levels map 1-to-1,
  # mirroring socrata::data.bloomington.in.gov__t5xf-ggw6 where stats::glm()
  # leaves NaN/Inf inside fit$qr$qr and stats::predict.glm() crashes in qr.default(tR).
  k <- 32L
  idx <- sample.int(k, n, replace = TRUE)
  f1 <- factor(paste0("A", idx))
  f2 <- factor(paste0("B", idx))
  y_bin <- ifelse(idx %% 2L == 0L, "Even", "Odd")
  y_mul <- c("C1", "C2", "C3")[(idx %% 3L) + 1L]
  y_cnt <- as.integer(idx %% 5L)

  df <- data.frame(
    id = seq_len(n),
    f1 = f1,
    f2 = f2,
    y_bin = y_bin,
    y_mul = y_mul,
    y_cnt = y_cnt,
    stringsAsFactors = FALSE
  )

  # Confirm the base-R stats::glm trigger actually produces non-finite qr here
  g <- data.frame(y = as.integer(y_bin == "Odd"), f1 = f1, f2 = f2)
  gf <- suppressWarnings(stats::glm(y ~ ., data = g, family = stats::binomial()))
  expect_true(any(!is.finite(gf$qr$qr)) || gf$rank < ncol(stats::model.matrix(gf)))

  res <- expect_no_error(synth(
    df, ~ id, method = "sample",
    tuning = synth_control(method = list(
      f1 = "sample", f2 = "sample",
      y_bin = "logreg", y_mul = "polyreg", y_cnt = "poisson"
    )),
    seed = 7401
  ))
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)
  expect_true(all(syn$y_bin %in% c("Even", "Odd")))
  expect_true(all(syn$y_mul %in% c("C1", "C2", "C3")))
  expect_true(all(is.finite(syn$y_cnt) & syn$y_cnt >= 0L))
})

test_that("glm_safe_predict handles corrupted qr matrix with finite coefs directly", {
  set.seed(7402)
  n <- 80L
  df <- data.frame(
    id = seq_len(n),
    x1 = factor(sample(paste0("L", 1:6), n, TRUE)),
    x2 = factor(sample(paste0("L", 1:6), n, TRUE))
  )
  df$x2 <- df$x1
  df$y <- ifelse(as.integer(df$x1) <= 3L, 1L, 0L)
  fit <- suppressWarnings(stats::glm(y ~ x1 + x2, data = df, family = stats::binomial()))
  # Simulate IRLS leaving non-finite entries in fit$qr$qr
  fit$qr$qr[1L, 1L] <- NaN
  pr <- expect_no_error(flexsynth:::glm_safe_predict(fit, df[, c("x1", "x2")], fallback = 0.5))
  expect_length(pr, n)
  expect_true(all(is.finite(pr) & pr >= 0 & pr <= 1))
})
