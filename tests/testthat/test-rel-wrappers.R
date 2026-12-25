test_that("rel_optimize_schema, synth_linked_auto, diagnose_stepwise, and compare_orders work end-to-end", {
  set.seed(2026)

  n_p <- 60L
  latent_sev <- stats::rbinom(n_p, 1L, 0.5)
  dim_patient <- data.frame(
    patient_id = seq_len(n_p),
    age = sample(20:80, n_p, replace = TRUE),
    sex = sample(c("F", "M"), n_p, replace = TRUE),
    stringsAsFactors = FALSE
  )
  dim_icd <- data.frame(
    icd_code = c("I21", "I25", "E11", "J44"),
    chapter = c("cardiac", "cardiac", "endo", "resp"),
    stringsAsFactors = FALSE
  )
  n_adm_p <- ifelse(latent_sev == 1L, 3L, 1L)
  adm_pid <- rep(seq_len(n_p), times = n_adm_p)
  fact_adm <- data.frame(
    adm_id = seq_len(length(adm_pid)),
    patient_id = adm_pid,
    icd_code = ifelse(latent_sev[adm_pid] == 1L,
                      sample(c("I21", "I25"), length(adm_pid), TRUE),
                      sample(c("E11", "J44"), length(adm_pid), TRUE)),
    los = ifelse(latent_sev[adm_pid] == 1L, 6L, 2L) + stats::rpois(length(adm_pid), 1),
    stringsAsFactors = FALSE
  )
  n_rx_p <- ifelse(latent_sev == 1L, 4L, 1L)
  rx_pid <- rep(seq_len(n_p), times = n_rx_p)
  fact_rx <- data.frame(
    rx_id = seq_len(length(rx_pid)),
    patient_id = rx_pid,
    cost = ifelse(latent_sev[rx_pid] == 1L, 350, 50) + stats::rnorm(length(rx_pid), 0, 15),
    stringsAsFactors = FALSE
  )

  raw_sch <- rel_schema(
    tables = list(dim_patient = dim_patient, dim_icd = dim_icd, fact_adm = fact_adm, fact_rx = fact_rx),
    roles = list(dim_patient = "entity", dim_icd = "lookup", fact_adm = "fact", fact_rx = "fact"),
    pk = list(dim_patient = "patient_id", dim_icd = "icd_code", fact_adm = "adm_id", fact_rx = "rx_id"),
    fks = list(
      rel_fk("fact_adm", "icd_code", "dim_icd", "icd_code"),
      rel_fk("fact_adm", "patient_id", "dim_patient", "patient_id"),
      rel_fk("fact_rx", "patient_id", "dim_patient", "patient_id")
    ),
    auto_driver = FALSE,
    fk_order = "schema",
    sibling_bridge = "none"
  )

  opt_sch <- rel_optimize_schema(raw_sch)
  expect_true(isTRUE(opt_sch$optimized))
  expect_equal(opt_sch$driver_scores$fact_adm$parent[opt_sch$driver_scores$fact_adm$selected_driver], "dim_patient")
  expect_equal(opt_sch$fk_order$fact_adm, c("patient_id", "icd_code"))

  seed_before <- .Random.seed
  res <- synth_linked_auto(raw_sch, m = 1L, method = "sample", verify_linkage = TRUE, seed = 42L)
  expect_true(isTRUE(res$linkage_ok))
  expect_identical(.Random.seed, seed_before)

  # Track B DP fail-closed guard
  expect_error(
    synth_linked_auto(raw_sch, m = 1L, method = "sample", sibling_bridge = "sequential",
                      privacy = list(epsilon = 1.0)),
    "Track B"
  )

  step_d <- diagnose_stepwise(opt_sch, m = 1L, method = "sample", compute_pasv = TRUE, n_perm = 4L, seed = 42L)
  expect_s3_class(step_d, "flexsynth_stepwise_diagnosis")
  expect_equal(nrow(step_d$trajectory), 4L)
  expect_equal(nrow(step_d$pasv), 4L)

  ord_c <- compare_orders(opt_sch, max_orders = 3L, m = 1L, method = "sample", seed = 42L)
  expect_s3_class(ord_c, "flexsynth_order_comparison")
  expect_true(is.finite(ord_c$osvi))
  expect_true(all(ord_c$order_table$linkage_ok))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(step_d))
  expect_invisible(plot(ord_c))
})
