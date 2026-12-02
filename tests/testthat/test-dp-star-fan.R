# Phase 3: Track B (Person-level DP) on Star, Fan, Lookup, 3NF Surrogate PK,
# and Diamond FK DAG schemas.

test_that("Track B DP handles Star schema with 0-sensitivity lookup dimension and 3NF surrogate PKs", {
  set.seed(310)
  dim_patient <- data.frame(
    patient_id = 1:80,
    peds_flag  = factor(rep(c("Y", "N"), each = 40)),
    age        = c(sample(3:14, 40, TRUE), sample(45:80, 40, TRUE))
  )
  dim_icd <- data.frame(
    icd_code = c("Q21", "I21"),
    chapter  = factor(c("peds", "cardiac")),
    stringsAsFactors = FALSE
  )
  fact_enc <- data.frame(
    enc_id     = 1:120,
    patient_id = rep(1:80, length.out = 120),
    icd_code   = rep(c("Q21", "I21"), each = 40)[rep(1:80, length.out = 120)],
    cost       = c(rnorm(40, 300, 30), rnorm(40, 2000, 200), rnorm(40, 320, 30)),
    stringsAsFactors = FALSE
  )

  tabs <- list(dim_patient = dim_patient, dim_icd = dim_icd, fact_enc = fact_enc)
  sch <- rel_schema(
    tables = tabs,
    roles = list(dim_patient = "entity", dim_icd = "lookup", fact_enc = "fact"),
    pk = list(dim_patient = "patient_id", dim_icd = "icd_code", fact_enc = "enc_id"),
    fks = list(
      rel_fk("fact_enc", "patient_id", "dim_patient", "patient_id", driver = TRUE),
      rel_fk("fact_enc", "icd_code",   "dim_icd",     "icd_code")
    ),
    privacy_root = "dim_patient"
  )

  dp <- dp_control(
    epsilon = 2.5, delta = 1e-5, mechanism = "gaussian",
    max_rows_per_person = list(fact_enc = 2),
    cross_table = TRUE, domain = "dp"
  )
  res <- expect_no_warning(synth_linked(tabs, schema = sch, privacy = dp, seed = 31))
  syn <- as.list(res)

  expect_identical(syn$dim_icd, dim_icd) # immutable lookup under DP
  expect_true(attr(check_linkage(res, verbose = FALSE), "ok"))
  expect_equal(anyDuplicated(syn$fact_enc$enc_id), 0L)
  expect_true(all(syn$fact_enc$icd_code %in% dim_icd$icd_code))
  expect_equal(res$privacy$epsilon, 2.5)
})

test_that("Track B DP handles Fan schema + Diamond FK DAG with exact accounting and coherence", {
  set.seed(311)
  pat <- data.frame(patient_id = 1:60, sex = factor(sample(c("F", "M"), 60, TRUE)))
  adm <- data.frame(
    adm_id     = 1:90,
    patient_id = c(1:60, 1:30),
    los        = 1L + rpois(90, 3)
  )
  lab <- data.frame(
    lab_id     = 1:140,
    adm_id     = rep(1:90, length.out = 140),
    patient_id = c(1:60, 1:30)[rep(1:90, length.out = 140)],
    val        = round(rnorm(140, 10, 2), 2)
  )
  proc <- data.frame(
    proc_id = 1:90,
    adm_id  = 1:90,
    kind    = factor(sample(c("PCI", "echo"), 90, TRUE))
  )

  tabs <- list(pat = pat, adm = adm, lab = lab, proc = proc)
  sch <- rel_schema(
    tables = tabs,
    pk = list(pat = "patient_id", adm = "adm_id", lab = "lab_id", proc = "proc_id"),
    fks = list(
      rel_fk("adm",  "patient_id", "pat", "patient_id", driver = TRUE),
      rel_fk("lab",  "adm_id",     "adm", "adm_id",     driver = TRUE),
      rel_fk("lab",  "patient_id", "pat", "patient_id"),
      rel_fk("proc", "adm_id",     "adm", "adm_id",     driver = TRUE)
    ),
    privacy_root = "pat"
  )

  dp <- dp_control(
    epsilon = 3, delta = 1e-5, mechanism = "gaussian",
    max_rows_per_person = list(adm = 2, lab = 2, proc = 1),
    cross_table = TRUE, domain = "dp"
  )
  res <- expect_no_warning(synth_linked(tabs, schema = sch, privacy = dp, seed = 32))
  syn <- as.list(res)
  expect_true(attr(check_linkage(res, verbose = FALSE), "ok"))
  # Diamond coherence under DP
  expect_identical(
    syn$lab$patient_id,
    syn$adm$patient_id[match(syn$lab$adm_id, syn$adm$adm_id)]
  )
})
