test_that("diagnose_relational separates upstream propagation vs child-model bottlenecks", {
  set.seed(2026)

  n_p <- 120L
  real_patients <- data.frame(
    patient_id = seq_len(n_p),
    age = stats::rnorm(n_p, mean = 55, sd = 12),
    sex = sample(c("F", "M"), n_p, replace = TRUE),
    stringsAsFactors = FALSE
  )
  n_a <- 240L
  pid_a <- rep(seq_len(n_p), each = 2L)
  real_child_a <- data.frame(
    a_id = seq_len(n_a),
    patient_id = pid_a,
    biomarker = 2.0 * real_patients$age[pid_a] + stats::rnorm(n_a, 0, 5),
    grade = ifelse(real_patients$age[pid_a] > 55, "high", "low"),
    stringsAsFactors = FALSE
  )
  n_b <- 240L
  pid_b <- rep(seq_len(n_p), each = 2L)
  real_child_b <- data.frame(
    b_id = seq_len(n_b),
    patient_id = pid_b,
    cost = stats::rnorm(n_b, mean = 500, sd = 40),
    stringsAsFactors = FALSE
  )

  real_tabs <- list(patients = real_patients, child_a = real_child_a, child_b = real_child_b)
  schema <- list(
    pk = list(patients = "patient_id", child_a = "a_id", child_b = "b_id"),
    fks = list(
      list(parent = "patients", parent_col = "patient_id", child = "child_a", child_col = "patient_id"),
      list(parent = "patients", parent_col = "patient_id", child = "child_b", child_col = "patient_id")
    )
  )

  # Parent shifted +25 yrs; child_a uses true conditional model -> UPSTREAM_PROPAGATION
  # child_b uses broken conditional model + skewed degree even on real parents -> CHILD_MODEL_BOTTLENECK
  syn_patients <- data.frame(
    patient_id = seq_len(n_p),
    age = stats::rnorm(n_p, mean = 80, sd = 12),
    sex = sample(c("F", "M"), n_p, replace = TRUE),
    stringsAsFactors = FALSE
  )
  syn_child_a <- data.frame(
    a_id = seq_len(n_a),
    patient_id = pid_a,
    biomarker = 2.0 * syn_patients$age[pid_a] + stats::rnorm(n_a, 0, 5),
    grade = ifelse(syn_patients$age[pid_a] > 55, "high", "low"),
    stringsAsFactors = FALSE
  )
  oracle_child_a <- data.frame(
    a_id = seq_len(n_a),
    patient_id = pid_a,
    biomarker = 2.0 * real_patients$age[pid_a] + stats::rnorm(n_a, 0, 5),
    grade = ifelse(real_patients$age[pid_a] > 55, "high", "low"),
    stringsAsFactors = FALSE
  )

  broken_pids <- sample(seq_len(30L), n_b, replace = TRUE)
  syn_child_b <- data.frame(b_id = seq_len(n_b), patient_id = broken_pids, cost = stats::rnorm(n_b, 900, 40))
  oracle_child_b <- data.frame(b_id = seq_len(n_b), patient_id = broken_pids, cost = stats::rnorm(n_b, 900, 40))

  diag <- diagnose_relational(
    real = real_tabs,
    syn = list(patients = syn_patients, child_a = syn_child_a, child_b = syn_child_b),
    schema = schema,
    syn_oracle = list(child_a = oracle_child_a, child_b = oracle_child_b),
    classifier = "glm",
    n_null = 10L,
    k_folds = 3L,
    seed = 42L
  )

  expect_s3_class(diag, "flexsynth_relational_diagnosis")
  expect_equal(nrow(diag$per_table), 3L)
  expect_equal(nrow(diag$cardinality), 2L)
  expect_equal(nrow(diag$c2st_agg), 1L)
  expect_equal(nrow(diag$error_propagation), 2L)

  card_a <- diag$cardinality[diag$cardinality$child == "child_a", ]
  card_b <- diag$cardinality[diag$cardinality$child == "child_b", ]
  expect_gt(card_a$cardinality_shape_similarity, 0.95)
  expect_lt(card_b$cardinality_shape_similarity, 0.40)
  expect_gt(card_b$zero_child_abs_diff, 0.50)

  expect_gt(diag$c2st_agg$c2st_agg_auc[[1L]], 0.85)

  prop_a <- diag$error_propagation[diag$error_propagation$child_table == "child_a", ]
  prop_b <- diag$error_propagation[diag$error_propagation$child_table == "child_b", ]
  expect_gt(prop_a$propagation_share, 0.65)
  expect_equal(prop_a$diagnosis, "UPSTREAM_PROPAGATION")
  expect_lt(prop_b$propagation_share, 0.35)
  expect_equal(prop_b$diagnosis, "CHILD_MODEL_BOTTLENECK")

  # Headless base-R plot() checks across all modes (no Rplots.pdf left behind)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(diag, which = "all"))
  expect_invisible(plot(diag, which = "heatmap"))
  expect_invisible(plot(diag, which = "cardinality"))
  expect_invisible(plot(diag, which = "c2st_agg"))
  expect_invisible(plot(diag, which = "propagation"))
})

test_that("diagnose_relational restores global RNG state and handles m > 1 replicates", {
  set.seed(123)
  p <- data.frame(id = 1:30, x = stats::rnorm(30))
  c1 <- data.frame(cid = 1:60, id = rep(1:30, each = 2), y = stats::rnorm(60))
  real_tabs <- list(p = p, c1 = c1)
  schema <- list(
    pk = list(p = "id", c1 = "cid"),
    fks = list(list(parent = "p", parent_col = "id", child = "c1", child_col = "id"))
  )

  rep1 <- list(p = data.frame(id = 1:30, x = stats::rnorm(30)),
               c1 = data.frame(cid = 1:60, id = rep(1:30, each = 2), y = stats::rnorm(60)))
  rep2 <- list(p = data.frame(id = 1:30, x = stats::rnorm(30)),
               c1 = data.frame(cid = 1:60, id = rep(1:30, each = 2), y = stats::rnorm(60)))

  seed_before <- .Random.seed
  d <- diagnose_relational(
    real_tabs, list(rep1, rep2), schema = schema,
    classifier = "glm", n_null = 5L, k_folds = 3L, seed = 99L
  )
  expect_equal(d$meta$m_replicates, 2L)
  expect_length(d$replicates, 2L)
  expect_identical(.Random.seed, seed_before)
})
