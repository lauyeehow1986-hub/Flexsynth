# Phase 4: Linked-engine parity (missingness, conditional counts, constraints),
# ranger forest / pmm / logreg / polyreg / poisson methods, and multi-table pooling/diagnostics.

test_that("synth_linked() preserves MAR missingness in root and child tables without cascade", {
  skip_if_not_installed("rpart")
  set.seed(401)
  pat <- data.frame(
    id  = 1:200,
    age = round(rnorm(200, 62, 10)),
    bmi = round(rnorm(200, 26, 4), 1)
  )
  pat$bmi[sample(200, 50)] <- NA

  adm <- data.frame(
    id = rep(1:200, each = 2),
    admission_id = rep(1:2, times = 200),
    los = 1L + rpois(400, 3),
    sbp = round(rnorm(400, 130, 15))
  )
  adm$sbp[sample(400, 120)] <- NA

  res <- expect_no_warning(
    synth_linked(
      list(patients = pat, admissions = adm),
      list(patients = ~ id, admissions = ~ id / admission_id),
      list(patients = "id", admissions = c("id", "admission_id")),
      seed = 41
    )
  )
  syn <- as.list(res)
  expect_false(anyNA(syn$patients$age))
  expect_lt(abs(mean(is.na(syn$patients$bmi)) - 0.25), 0.06)
  expect_false(anyNA(syn$admissions$los))
  expect_lt(abs(mean(is.na(syn$admissions$sbp)) - 0.30), 0.06)
})

test_that("synth_linked() honours count_model = 'conditional' on child tables", {
  skip_if_not_installed("rpart")
  set.seed(402)
  n <- 200
  pat <- data.frame(id = seq_len(n), sick = rep(c(FALSE, TRUE), each = n / 2))
  adm <- do.call(rbind, lapply(seq_len(n), function(i) {
    k <- if (pat$sick[i]) 4L else 1L
    data.frame(id = i, admission_id = seq_len(k), los = 1L + rpois(k, 2))
  }))
  res <- synth_linked(
    list(patients = pat, admissions = adm),
    list(patients = ~ id, admissions = ~ id / admission_id),
    list(patients = "id", admissions = c("id", "admission_id")),
    tuning = synth_control(count_model = "conditional"),
    seed = 42
  )
  syn <- as.list(res)
  cnts <- tabulate(syn$admissions$id, nrow(syn$patients))
  expect_gt(mean(cnts[syn$patients$sick]) - mean(cnts[!syn$patients$sick]), 2.0)
})

test_that("synth_linked() enforces rule() constraints scoped by table", {
  skip_if_not_installed("rpart")
  set.seed(403)
  pat <- data.frame(id = 1:60, age = round(rnorm(60, 60, 10)))
  adm <- do.call(rbind, lapply(pat$id, function(pid) {
    k <- 1L + rpois(1, 0.6)
    t0 <- as.Date("2024-01-01") + sample(0:60, k, TRUE)
    data.frame(id = pid, admission_id = seq_len(k),
               sbp = round(rnorm(k, 130, 10)),
               dbp = round(rnorm(k, 80, 10)),
               admit_date = t0)
  }))
  # Ensure real satisfies dbp <= sbp
  adm$dbp <- pmin(adm$dbp, adm$sbp - 5)

  r_bp <- rule(dbp <= sbp, table = "admissions")
  res <- synth_linked(
    list(patients = pat, admissions = adm),
    list(patients = ~ id, admissions = ~ id / admission_id),
    list(patients = "id", admissions = c("id", "admission_id")),
    constraints = r_bp,
    seed = 43
  )
  syn <- as.list(res)
  expect_true(all(syn$admissions$dbp <= syn$admissions$sbp))
})

test_that("built-in methods include pmm, logreg, polyreg, poisson and ranger-backed forest", {
  expect_true(all(c("pmm", "logreg", "polyreg", "poisson") %in% list_methods()))
  set.seed(404)
  n <- 250
  x <- rnorm(n)
  df <- data.frame(
    id    = seq_len(n),
    x     = x,
    y_pmm = round(exp(1 + 0.5 * x + rnorm(n, 0, 0.2)), 2),
    y_bin = factor(ifelse(runif(n) < plogis(1.5 * x), "yes", "no")),
    y_mul = factor(sample(c("A", "B", "C"), n, TRUE)),
    y_cnt = rpois(n, lambda = exp(0.5 + 0.4 * x))
  )
  res <- synth(
    df, ~ id,
    tuning = synth_control(
      method = c(x = "sample", y_pmm = "pmm", y_bin = "logreg",
                 y_mul = "polyreg", y_cnt = "poisson"),
      smoothing = FALSE
    ),
    seed = 44
  )
  syn <- as.data.frame(res)
  expect_true(all(syn$y_pmm > 0))
  expect_gt(cor(syn$x, syn$y_pmm), 0.3)
  expect_setequal(levels(syn$y_bin), c("no", "yes"))
  expect_true(all(syn$y_cnt >= 0))
  expect_gt(cor(syn$x, syn$y_cnt), 0.2)

  # Forest (uses ranger if installed, else rpart; both work cleanly)
  syn_f <- as.data.frame(synth(df[, c("id", "x", "y_bin")], ~ id,
                               method = "forest", seed = 45))
  expect_equal(nrow(syn_f), n)
})

test_that("pool_synth(), compare_estimates(), diagnose(), and disclosure_risk() support linked results", {
  skip_if_not_installed("rpart")
  set.seed(405)
  pat <- data.frame(id = 1:150, age = round(rnorm(150, 60, 10)))
  adm <- do.call(rbind, lapply(pat$id, function(pid) {
    a <- pat$age[pid]
    data.frame(id = pid, admission_id = 1L,
               los = round(1 + 0.15 * a + rnorm(1, 0, 1.5), 2))
  }))
  tabs <- list(patients = pat, admissions = adm)
  res <- synth_linked(
    tabs,
    list(patients = ~ id, admissions = ~ id / admission_id),
    list(patients = "id", admissions = c("id", "admission_id")),
    m = 4, seed = 46
  )

  p <- pool_synth(res, function(tl) lm(los ~ age, data = merge(tl$patients, tl$admissions, by = "id")))
  expect_s3_class(p, "flexsynth_pool")
  expect_equal(p$estimates$estimate[p$estimates$term == "age"], 0.15, tolerance = 0.08)

  cmp <- compare_estimates(tabs, res, function(tl) lm(los ~ age, data = merge(tl$patients, tl$admissions, by = "id")))
  expect_s3_class(cmp, "flexsynth_utility")
  expect_gt(mean(cmp$estimates$overlap), 0)

  res1 <- synth_linked(
    tabs,
    list(patients = ~ id, admissions = ~ id / admission_id),
    list(patients = "id", admissions = c("id", "admission_id")),
    m = 1, seed = 46
  )
  d <- diagnose(tabs, res1)
  expect_false(is.null(attr(d, "cross_table")))

  dr <- disclosure_risk(tabs, res1, quasi = list(patients = "age", admissions = "los"),
                        entity_join = TRUE, seed = 47)
  expect_false(is.null(attr(dr, "entity")))
})
