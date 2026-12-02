test_that("ctree_fit bounds high-cardinality unordered response levels while preserving original draws", {
  set.seed(6001)
  n <- 240L
  df <- data.frame(
    id    = seq_len(n),
    name1 = sprintf("p_%03d", sample(120L, n, TRUE)),
    name2 = sprintf("q_%03d", sample(200L, n, TRUE)),
    grp   = factor(sample(c("A", "B", "C", "D"), n, TRUE)),
    ord   = ordered(sample(c("low", "med", "high"), n, TRUE),
                    levels = c("low", "med", "high")),
    x     = round(stats::rnorm(n, 50, 10), 1),
    stringsAsFactors = FALSE
  )

  t0 <- proc.time()[["elapsed"]]
  res <- expect_no_error(synth(df, ~ id, method = "ctree", seed = 6001))
  elapsed <- proc.time()[["elapsed"]] - t0
  expect_lt(elapsed, 10)

  syn <- as.data.frame(res)
  expect_identical(nrow(syn), n)
  expect_true(is.character(syn$name1))
  expect_true(is.character(syn$name2))
  expect_gt(length(unique(syn$name2)), 40L)
  expect_false(any(syn$name2 == ".flexsynth_other", na.rm = TRUE))
  expect_false(any(syn$name1 == ".flexsynth_other", na.rm = TRUE))
  expect_true(is.ordered(syn$ord))
  expect_identical(levels(syn$ord), c("low", "med", "high"))

  res_prop <- expect_no_error(
    synth(df, ~ id, method = "ctree", tuning = synth_control(proper = TRUE), seed = 6002)
  )
  expect_identical(nrow(as.data.frame(res_prop)), n)
})

test_that("cart_fit drops unused response factor levels and collapses high-cardinality predictors", {
  set.seed(6040)
  n <- 37L
  cities <- sprintf("City_%02d", seq_len(n))
  df <- data.frame(
    id        = seq_len(n),
    city_name = cities,
    beds      = sample(1:5, n, TRUE),
    type      = factor(sample(c("Condo", "Residential"), n, TRUE),
                       levels = c("Condo", "Multi_Family", "Residential")),
    price     = round(stats::rnorm(n, 350000, 80000)),
    stringsAsFactors = FALSE
  )

  mod <- flexsynth:::cart_fit(df$type, df[, c("city_name", "beds")], synth_control())
  # Unused class "Multi_Family" must not stay in rpart ylevels (avoids 2^(37-1) search)
  expect_identical(attr(mod$fit, "ylevels"), c("Condo", "Residential"))
  # Full declared factor levels must still be preserved in synthetic draws
  expect_identical(levels(mod$y), c("Condo", "Multi_Family", "Residential"))

  t0 <- proc.time()[["elapsed"]]
  res <- expect_no_error(synth(df, ~ id, method = "cart", seed = 6040))
  elapsed <- proc.time()[["elapsed"]] - t0
  expect_lt(elapsed, 5)
  syn <- as.data.frame(res)
  expect_identical(nrow(syn), n)
  expect_identical(levels(syn$type), c("Condo", "Multi_Family", "Residential"))
  expect_true(all(syn$type %in% c("Condo", "Residential")))
})
