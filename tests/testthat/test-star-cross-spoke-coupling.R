test_that("Kimball Star preserves cross-dimension coupling mediated through Fact hub", {
  skip_if_not_installed("rpart")
  set.seed(2028)

  dim_patient <- data.frame(
    patient_id = 1:80,
    peds_flag = rep(c(TRUE, FALSE), each = 40),
    age = c(sample(2:15, 40, TRUE), sample(45:80, 40, TRUE))
  )
  dim_icd <- data.frame(
    icd_code = c("Q21.0", "Q21.1", "I21.0", "I25.1"),
    chapter = c("peds", "peds", "cardiac", "cardiac"),
    stringsAsFactors = FALSE
  )
  fact_adm <- data.frame(
    admission_id = 1:160,
    patient_id = rep(1:80, each = 2),
    icd_code = c(sample(c("Q21.0", "Q21.1"), 80, TRUE), sample(c("I21.0", "I25.1"), 80, TRUE)),
    los = c(stats::rpois(80, 2) + 1L, stats::rpois(80, 6) + 1L),
    stringsAsFactors = FALSE
  )

  orders <- list(
    c("dim_patient", "dim_icd", "fact_adm"),
    c("dim_icd", "dim_patient", "fact_adm")
  )

  concordance <- vapply(orders, function(ord) {
    tabs <- list(dim_patient = dim_patient, dim_icd = dim_icd, fact_adm = fact_adm)[ord]
    roles <- list(dim_patient = "entity", dim_icd = "lookup", fact_adm = "fact")[ord]
    pk <- list(dim_patient = "patient_id", dim_icd = "icd_code", fact_adm = "admission_id")[ord]
    fks <- list(
      rel_fk("fact_adm", "patient_id", "dim_patient", "patient_id"),
      rel_fk("fact_adm", "icd_code", "dim_icd", "icd_code")
    )
    sch <- rel_schema(tables = tabs, roles = roles, pk = pk, fks = fks)
    res <- synth_linked(sch, m = 1, seed = 202)
    expect_true(isTRUE(attr(check_linkage(res, verbose = FALSE), "ok")))
    syn <- as.list(res)
    j <- merge(merge(syn$fact_adm, syn$dim_patient, by = "patient_id"), syn$dim_icd, by = "icd_code")
    mean((j$peds_flag & j$chapter == "peds") | (!j$peds_flag & j$chapter == "cardiac"))
  }, numeric(1))

  expect_true(all(is.finite(concordance)))
  expect_lt(abs(diff(concordance)), 0.25)
})
