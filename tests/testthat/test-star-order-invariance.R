test_that("Star schema synthesis maintains linkage and bounded variance across topological orders", {
  skip_if_not_installed("rpart")
  set.seed(2026)

  dim_patient <- data.frame(
    patient_id = 1:60,
    age = sample(20:80, 60, replace = TRUE),
    sex = sample(c("F", "M"), 60, replace = TRUE),
    stringsAsFactors = FALSE
  )
  dim_icd <- data.frame(
    icd_code = c("I21.0", "I25.1", "E11.9", "J44.1"),
    chapter = c("cardiac", "cardiac", "endocrine", "respiratory"),
    stringsAsFactors = FALSE
  )
  dim_hosp <- data.frame(
    hosp_id = 1:4,
    tier = c("tertiary", "tertiary", "community", "community"),
    stringsAsFactors = FALSE
  )
  fact_adm <- data.frame(
    admission_id = 1:120,
    patient_id = sample(1:60, 120, replace = TRUE),
    icd_code = sample(dim_icd$icd_code, 120, replace = TRUE),
    hosp_id = sample(1:4, 120, replace = TRUE),
    los = stats::rpois(120, lambda = 4) + 1L,
    stringsAsFactors = FALSE
  )

  orders <- list(
    c("dim_patient", "dim_icd", "dim_hosp", "fact_adm"),
    c("dim_icd", "dim_hosp", "dim_patient", "fact_adm"),
    c("dim_hosp", "dim_patient", "dim_icd", "fact_adm")
  )

  mean_los <- vapply(orders, function(ord) {
    tabs <- list(dim_patient = dim_patient, dim_icd = dim_icd, dim_hosp = dim_hosp, fact_adm = fact_adm)[ord]
    roles <- list(dim_patient = "entity", dim_icd = "lookup", dim_hosp = "lookup", fact_adm = "fact")[ord]
    pk <- list(dim_patient = "patient_id", dim_icd = "icd_code", dim_hosp = "hosp_id", fact_adm = "admission_id")[ord]
    fks <- list(
      rel_fk("fact_adm", "patient_id", "dim_patient", "patient_id"),
      rel_fk("fact_adm", "icd_code", "dim_icd", "icd_code"),
      rel_fk("fact_adm", "hosp_id", "dim_hosp", "hosp_id")
    )
    sch <- rel_schema(tables = tabs, roles = roles, pk = pk, fks = fks)
    res <- synth_linked(sch, m = 1, seed = 101)
    lnk <- check_linkage(res, verbose = FALSE)
    expect_true(isTRUE(attr(lnk, "ok")))
    syn <- as.list(res)
    mean(syn$fact_adm$los)
  }, numeric(1))

  expect_true(all(is.finite(mean_los)))
  expect_lt(stats::sd(mean_los), 1.5)
})

test_that("Exhaustive 3! Fan-spoke permutations preserve referential integrity", {
  skip_on_cran()
  skip_if_not_installed("rpart")
  set.seed(2027)

  hub <- data.frame(patient_id = 1:80, risk = sample(c("low", "high"), 80, TRUE), stringsAsFactors = FALSE)
  s1 <- data.frame(adm_id = 1:100, patient_id = sample(1:80, 100, TRUE), los = stats::rpois(100, 3) + 1L)
  s2 <- data.frame(lab_id = 1:120, patient_id = sample(1:80, 120, TRUE), hba1c = stats::rnorm(120, 6.2, 0.9))
  s3 <- data.frame(med_id = 1:90, patient_id = sample(1:80, 90, TRUE), dose = stats::rnorm(90, 50, 10))

  spoke_perms <- list(
    c("hub", "s1", "s2", "s3"), c("hub", "s1", "s3", "s2"),
    c("hub", "s2", "s1", "s3"), c("hub", "s2", "s3", "s1"),
    c("hub", "s3", "s1", "s2"), c("hub", "s3", "s2", "s1")
  )
  for (ord in spoke_perms) {
    tabs <- list(hub = hub, s1 = s1, s2 = s2, s3 = s3)[ord]
    roles <- list(hub = "entity", s1 = "fact", s2 = "fact", s3 = "fact")[ord]
    pk <- list(hub = "patient_id", s1 = "adm_id", s2 = "lab_id", s3 = "med_id")[ord]
    fks <- list(
      rel_fk("s1", "patient_id", "hub", "patient_id"),
      rel_fk("s2", "patient_id", "hub", "patient_id"),
      rel_fk("s3", "patient_id", "hub", "patient_id")
    )
    sch <- rel_schema(tables = tabs, roles = roles, pk = pk, fks = fks)
    res <- synth_linked(sch, m = 1, seed = 77)
    expect_true(isTRUE(attr(check_linkage(res, verbose = FALSE), "ok")))
  }
})
