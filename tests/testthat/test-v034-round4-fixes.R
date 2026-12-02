test_that("dp_row_normalise preserves matrix dimensions even with 1 column or 1 row", {
  m12x1 <- matrix(c(2, 0, 5, rep(1, 9)), nrow = 12L, ncol = 1L)
  r12x1 <- flexsynth:::dp_row_normalise(m12x1)
  expect_true(is.matrix(r12x1))
  expect_identical(dim(r12x1), c(12L, 1L))
  expect_equal(rowSums(r12x1), rep(1, 12L))

  m1x12 <- matrix(1:12, nrow = 1L, ncol = 12L)
  r1x12 <- flexsynth:::dp_row_normalise(m1x12)
  expect_true(is.matrix(r1x12))
  expect_identical(dim(r1x12), c(1L, 12L))
  expect_equal(rowSums(r1x12), 1)

  m1x1 <- matrix(0, nrow = 1L, ncol = 1L)
  r1x1 <- flexsynth:::dp_row_normalise(m1x1)
  expect_identical(dim(r1x1), c(1L, 1L))
  expect_equal(r1x1[1L, 1L], 1)

  m3x4 <- matrix(c(2, 0, 1,
                   2, 0, 3,
                   0, 0, 0,
                   4, 0, 4), nrow = 3L, ncol = 4L)
  r3x4 <- flexsynth:::dp_row_normalise(m3x4)
  expect_identical(dim(r3x4), c(3L, 4L))
  expect_equal(rowSums(r3x4), c(1, 1, 1))
  expect_equal(r3x4[2L, ], rep(0.25, 4L))
})

test_that("flat DP handles 1-bin character set-union collapse and constant columns across all engines", {
  set.seed(4051)
  n <- 250L
  df <- data.frame(
    id     = seq_len(n),
    age    = round(stats::rnorm(n, 68, 9)),
    sex    = sample(c("F", "M"), n, TRUE),
    race   = sample(c("WHITE", "BLACK", "ASIAN"), n, TRUE, prob = c(0.6, 0.25, 0.15)),
    trtp   = sample(c("Placebo", "LowDose", "HighDose"), n, TRUE),
    aval   = round(stats::rexp(n, 0.015), 1),
    cnsr   = stats::rbinom(n, 1L, 0.4),
    trtsdt = as.Date("2020-01-01") + sample(0:120, n, TRUE),
    const_f = factor(rep("ONLY", n)),
    const_n = rep(42, n),
    stringsAsFactors = FALSE
  )

  cfgs <- list(
    dp_control(epsilon = 3, delta = 1e-5, mechanism = "gaussian", domain = "dp"),
    dp_control(epsilon = 3, delta = 1e-5, mechanism = "gaussian",
               structure_frac = 0.2, domain = "dp"),
    dp_control(epsilon = 3, delta = 1e-5, mechanism = "gaussian",
               estimator = "pgm", domain = "dp"),
    dp_control(epsilon = 3, delta = 1e-5, mechanism = "gaussian",
               select = "adaptive", domain = "dp"),
    dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
               select = "adaptive", anneal = TRUE, domain = "dp"),
    dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
               select = "aim", estimator = "pgm", domain = "dp"),
    dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
               select = "aim", anneal = TRUE, domain = "dp"),
    dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
               degree = 2L, domain = "dp")
  )

  for (dp in cfgs) {
    res <- expect_no_error(synth(df, ~ id, privacy = dp, seed = 4051))
    syn <- as.data.frame(res)
    expect_gt(nrow(syn), 0L)
    expect_identical(names(syn), names(df))
    expect_s3_class(syn$trtsdt, "Date")
    expect_false(anyNA(syn))
  }
})

test_that("longitudinal DP discovers bare character categories with exact accounting and keeps fail-closed guards", {
  set.seed(4056)
  n_id <- 180L
  ids  <- rep(seq_len(n_id), each = 6L)
  visit <- rep(1:6, times = n_id)
  sex_u <- sample(c("F", "M"), n_id, TRUE)
  sex   <- rep(sex_u, each = 6L)
  status <- sample(c("STABLE", "IMPROVED", "WORSE"), length(ids), TRUE,
                   prob = c(0.6, 0.25, 0.15))
  status[seq_len(8L)] <- paste0("RARE_", seq_len(8L))
  rare_only <- paste0("UNIQ_", seq_len(length(ids)))

  df <- data.frame(
    id = ids, visit = visit,
    age = rep(round(stats::rnorm(n_id, 55, 10)), each = 6L),
    sex = sex, status = status, rare_only = rare_only,
    val = round(stats::rnorm(length(ids), 40, 12), 1),
    stringsAsFactors = FALSE
  )

  dp_ok <- dp_control(
    epsilon = 6, delta = 1e-5, mechanism = "gaussian",
    longitudinal = TRUE, max_rows_per_person = 6L,
    baseline = "sex", transition_order = 2L, transition_cross = 1L,
    domain = "dp"
  )
  res <- expect_no_error(synth(df, ~ id / visit, privacy = dp_ok, seed = 101))
  syn <- as.data.frame(res)
  expect_gt(nrow(syn), 0L)
  expect_false(anyNA(syn))
  expect_equal(res$privacy$epsilon, 6)
  expect_equal(res$privacy$delta, 1e-5)
  expect_false(is.null(res$privacy$domain$categorical))
  expect_true(all(c("sex", "status", "rare_only") %in% res$privacy$domain$categorical$vars))
  expect_true(all(unique(syn$status) %in% c("STABLE", "IMPROVED", "WORSE", "(other)")))
  expect_false(any(grepl("^RARE_", syn$status)))
  expect_true(all(syn$rare_only == "(other)"))

  # Baseline bare character column remains constant within each synthetic unit
  nuniq_sex <- tapply(syn$sex, syn$id, function(z) length(unique(z)))
  expect_true(all(nuniq_sex == 1L))

  # Fail-closed: domain = "public" refuses bare character cleanly with proper spacing
  err_pub <- tryCatch(
    synth(df, ~ id / visit,
          privacy = dp_control(epsilon = 4, domain = "public",
                               max_rows_per_person = 6L,
                               bounds = list(age = c(18, 90), val = c(0, 100))),
          seed = 1),
    error = function(e) conditionMessage(e)
  )
  expect_match(err_pub, 'domain = "public" needs a public category set')

  # Formatting check on disallowed character set-union error message (linked DP table prefix)
  expect_error(
    flexsynth:::dp_classify_columns(
      data.frame(c = c("a", "b"), stringsAsFactors = FALSE),
      "c", dp_control(epsilon = 2, domain = "dp", delta = 1e-5, mechanism = "gaussian"),
      table = "patients", allow_char_setunion = FALSE
    ),
    "\\(table 'patients':\\) needs a public category set"
  )

  # Fail-closed: pure-eps laplace (delta = 0) refuses bare character cleanly
  expect_error(
    synth(df, ~ id / visit,
          privacy = dp_control(epsilon = 4, mechanism = "laplace",
                               max_rows_per_person = 6L, domain = "dp"),
          seed = 1),
    "delta > 0"
  )
})
