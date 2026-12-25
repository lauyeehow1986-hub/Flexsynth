test_that("Stepwise table addition produces finite diagnostics across prefixes", {
  skip_if_not_installed("rpart")
  set.seed(2029)

  patients <- data.frame(patient_id = 1:60, age = sample(25:75, 60, TRUE))
  clean_spoke <- data.frame(
    clean_id = 1:120,
    patient_id = rep(1:60, each = 2),
    score = stats::rnorm(120, mean = 50, sd = 5)
  )
  noisy_spoke <- data.frame(
    noisy_id = 1:120,
    patient_id = sample(1:15, 120, TRUE),
    cost = exp(stats::rnorm(120, mean = 5, sd = 2.2))
  )

  order <- c("patients", "clean_spoke", "noisy_spoke")
  tabs <- list(patients = patients, clean_spoke = clean_spoke, noisy_spoke = noisy_spoke)
  roles <- list(patients = "entity", clean_spoke = "fact", noisy_spoke = "fact")
  pk <- list(patients = "patient_id", clean_spoke = "clean_id", noisy_spoke = "noisy_id")
  fks <- list(
    rel_fk("clean_spoke", "patient_id", "patients", "patient_id"),
    rel_fk("noisy_spoke", "patient_id", "patients", "patient_id")
  )

  for (k in seq_along(order)) {
    sub_names <- order[seq_len(k)]
    sub_fks <- Filter(function(fk) fk$child %in% sub_names && fk$parent %in% sub_names, fks)
    sch <- rel_schema(tables = tabs[sub_names], roles = roles[sub_names], pk = pk[sub_names], fks = sub_fks)
    res <- synth_linked(sch, m = 1, seed = 300 + k)
    expect_true(isTRUE(attr(check_linkage(res, verbose = FALSE), "ok")))
  }
})
