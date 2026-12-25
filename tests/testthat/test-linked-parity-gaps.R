test_that("Linked child tables preserve approximate missingness rate (v0.4.0 parity target)", {
  skip_if_not_installed("rpart")
  set.seed(2030)

  patients <- data.frame(patient_id = 1:80, age = sample(30:80, 80, TRUE))
  labs <- data.frame(
    lab_id = 1:160,
    patient_id = rep(1:80, each = 2),
    biomarker = ifelse(stats::runif(160) < 0.25, NA_real_, stats::rnorm(160, 100, 15))
  )

  sch <- rel_schema(
    tables = list(patients = patients, labs = labs),
    roles = list(patients = "entity", labs = "fact"),
    pk = list(patients = "patient_id", labs = "lab_id"),
    fks = list(rel_fk("labs", "patient_id", "patients", "patient_id"))
  )
  res <- synth_linked(sch, m = 1, seed = 404)
  syn <- as.list(res)
  real_na <- mean(is.na(labs$biomarker))
  syn_na <- mean(is.na(syn$labs$biomarker))

  expect_true(is.finite(syn_na))
  expect_lt(abs(real_na - syn_na), 0.20)
})
