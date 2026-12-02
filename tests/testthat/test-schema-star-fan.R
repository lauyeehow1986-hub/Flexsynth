# Phase 3: Star, Fan, Snowflake, Associative Bridge, 3NF Surrogate PK,
# and Diamond Foreign-Key DAG relational synthesis (Track A).

test_that("rel_schema() supports 3NF surrogate PKs without composite prefix keys", {
  skip_if_not_installed("rpart")
  set.seed(301)
  patients <- data.frame(
    patient_id = 101:140,
    age = round(rnorm(40, 62, 10)),
    sex = sample(c("F", "M"), 40, TRUE)
  )
  admissions <- do.call(rbind, lapply(seq_len(nrow(patients)), function(i) {
    k <- 1L + rpois(1, 0.8)
    data.frame(patient_id = patients$patient_id[i], los = 1L + rpois(k, 3))
  }))
  admissions$admission_id <- 1000L + seq_len(nrow(admissions))
  labs <- do.call(rbind, lapply(seq_len(nrow(admissions)), function(i) {
    k <- rpois(1, 1.5)
    if (k == 0L) return(NULL)
    data.frame(admission_id = admissions$admission_id[i],
               val = round(rnorm(k, 5, 1.2), 2))
  }))
  labs$lab_id <- seq_len(nrow(labs))

  tabs <- list(patients = patients, admissions = admissions, labs = labs)
  sch <- rel_schema(
    tables = tabs,
    pk = list(patients = "patient_id", admissions = "admission_id",
              labs = "lab_id"),
    fks = list(
      rel_fk("admissions", "patient_id", "patients", "patient_id"),
      rel_fk("labs", "admission_id", "admissions", "admission_id")
    )
  )
  res <- synth_linked(tabs, schema = sch, seed = 11)
  syn <- as.list(res)
  rep <- check_linkage(res, verbose = FALSE)
  expect_true(attr(rep, "ok"))
  expect_equal(anyDuplicated(syn$admissions$admission_id), 0L)
  expect_equal(anyDuplicated(syn$labs$lab_id), 0L)
  expect_true(all(syn$admissions$patient_id %in% syn$patients$patient_id))
  expect_true(all(syn$labs$admission_id %in% syn$admissions$admission_id))
})

test_that("Star schema preserves immutable lookup dimensions and assortative N:1 FK mixing", {
  skip_if_not_installed("rpart")
  set.seed(302)
  dim_patient <- data.frame(
    patient_id = 1:160,
    peds_flag  = c(rep(TRUE, 80), rep(FALSE, 80)),
    age        = c(sample(2:15, 80, TRUE), sample(40:80, 80, TRUE))
  )
  dim_provider <- data.frame(
    provider_id = 1:20,
    specialty   = c(rep("pediatrics", 10), rep("cardiology", 10)),
    years_exp   = sample(3:25, 20, TRUE),
    stringsAsFactors = FALSE
  )
  dim_icd10 <- data.frame(
    icd_code = c("Q21.0", "J06.9", "I21.0", "I10"),
    chapter  = c("congenital", "respiratory", "cardiac", "cardiac"),
    stringsAsFactors = FALSE
  )

  # Strong assortative N:1 assignment: peds patients -> peds providers & Q21/J06;
  # adult patients -> cardiology providers & I21/I10.
  fact_enc <- do.call(rbind, lapply(seq_len(nrow(dim_patient)), function(i) {
    peds <- dim_patient$peds_flag[i]
    prov <- if (peds) sample(1:10, 1) else sample(11:20, 1)
    icd  <- if (peds) sample(c("Q21.0", "J06.9"), 1) else sample(c("I21.0", "I10"), 1)
    cost <- if (peds) rnorm(1, 400, 50) else rnorm(1, 2500, 300)
    data.frame(
      patient_id  = dim_patient$patient_id[i],
      provider_id = prov,
      icd_code    = icd,
      cost        = round(cost, 2),
      stringsAsFactors = FALSE
    )
  }))
  fact_enc$enc_id <- seq_len(nrow(fact_enc))

  tabs <- list(
    dim_patient  = dim_patient,
    dim_provider = dim_provider,
    dim_icd10    = dim_icd10,
    fact_enc     = fact_enc
  )
  sch <- rel_schema(
    tables = tabs,
    roles = list(
      dim_patient  = "entity",
      dim_provider = "entity",
      dim_icd10    = "lookup",
      fact_enc     = "fact"
    ),
    pk = list(
      dim_patient  = "patient_id",
      dim_provider = "provider_id",
      dim_icd10    = "icd_code",
      fact_enc     = "enc_id"
    ),
    fks = list(
      rel_fk("fact_enc", "patient_id",  "dim_patient",  "patient_id", driver = TRUE),
      rel_fk("fact_enc", "provider_id", "dim_provider", "provider_id"),
      rel_fk("fact_enc", "icd_code",    "dim_icd10",    "icd_code")
    )
  )

  res <- synth_linked(tabs, schema = sch, seed = 12)
  syn <- as.list(res)
  expect_identical(syn$dim_icd10, dim_icd10) # lookup untouched!
  rep <- check_linkage(res, verbose = FALSE)
  expect_true(attr(rep, "ok"))

  # Check assortative patient <-> provider & patient <-> icd10 mixing
  p_peds <- syn$dim_patient$peds_flag[match(syn$fact_enc$patient_id, syn$dim_patient$patient_id)]
  pr_spec <- syn$dim_provider$specialty[match(syn$fact_enc$provider_id, syn$dim_provider$provider_id)]
  icd_ch <- syn$dim_icd10$chapter[match(syn$fact_enc$icd_code, syn$dim_icd10$icd_code)]

  peds_prov_rate_for_peds  <- mean(pr_spec[p_peds] == "pediatrics")
  peds_prov_rate_for_adult <- mean(pr_spec[!p_peds] == "pediatrics")
  expect_gt(peds_prov_rate_for_peds - peds_prov_rate_for_adult, 0.5)

  cardiac_icd_for_adult <- mean(icd_ch[!p_peds] == "cardiac")
  cardiac_icd_for_peds  <- mean(icd_ch[p_peds] == "cardiac")
  expect_gt(cardiac_icd_for_adult - cardiac_icd_for_peds, 0.5)
})

test_that("Fan schema sibling_bridge = 'cluster' preserves cross-sibling correlation (chasm trap)", {
  skip_if_not_installed("rpart")
  set.seed(303)
  n_adm <- 160
  # Admissions has NO clinical severity column — severity lives purely across
  # sibling tables (procedures vs labs)!
  admissions <- data.frame(admission_id = seq_len(n_adm), ward = rep("cardiac", n_adm),
                           stringsAsFactors = FALSE)
  is_mi <- rep(c(TRUE, FALSE), each = n_adm / 2)

  procedures <- do.call(rbind, lapply(seq_len(n_adm), function(i) {
    n_p <- if (is_mi[i]) 2L else 1L
    kind <- if (is_mi[i]) rep("PCI", n_p) else rep("echo", n_p)
    data.frame(admission_id = i, kind = kind, stringsAsFactors = FALSE)
  }))
  procedures$proc_id <- seq_len(nrow(procedures))

  labs <- do.call(rbind, lapply(seq_len(n_adm), function(i) {
    n_l <- if (is_mi[i]) 3L else 1L
    trop <- if (is_mi[i]) rnorm(n_l, 80, 8) else rnorm(n_l, 2, 0.5)
    data.frame(admission_id = i, troponin = round(pmax(0.1, trop), 2))
  }))
  labs$lab_id <- seq_len(nrow(labs))

  tabs <- list(admissions = admissions, procedures = procedures, labs = labs)
  sch <- rel_schema(
    tables = tabs,
    pk = list(admissions = "admission_id", procedures = "proc_id", labs = "lab_id"),
    fks = list(
      rel_fk("procedures", "admission_id", "admissions", "admission_id"),
      rel_fk("labs",       "admission_id", "admissions", "admission_id")
    ),
    sibling_bridge = "cluster"
  )

  res <- synth_linked(tabs, schema = sch, seed = 13)
  syn <- as.list(res)
  expect_true(attr(check_linkage(res, verbose = FALSE), "ok"))

  pci_adms <- unique(syn$procedures$admission_id[syn$procedures$kind == "PCI"])
  trop_pci  <- mean(syn$labs$troponin[syn$labs$admission_id %in% pci_adms])
  trop_echo <- mean(syn$labs$troponin[!(syn$labs$admission_id %in% pci_adms)])
  expect_gt(trop_pci - trop_echo, 40)

  # Correlated sibling row counts across the same admissions
  c_proc <- tabulate(syn$procedures$admission_id, nrow(syn$admissions))
  c_labs <- tabulate(syn$labs$admission_id,       nrow(syn$admissions))
  expect_gt(cor(c_proc, c_labs), 0.5)
})

test_that("Fan schema rule_sum() enforces compositional sum conservation", {
  skip_if_not_installed("rpart")
  set.seed(304)
  n_c <- 60
  claim_lines <- do.call(rbind, lapply(seq_len(n_c), function(cid) {
    k <- sample(1:4, 1)
    data.frame(claim_id = cid, line_cost = round(runif(k, 20, 200), 2))
  }))
  claim_lines$line_id <- seq_len(nrow(claim_lines))
  totals <- tapply(claim_lines$line_cost, claim_lines$claim_id, sum)
  claims <- data.frame(claim_id = seq_len(n_c), total_cost = as.numeric(totals))

  tabs <- list(claims = claims, claim_lines = claim_lines)
  sch <- rel_schema(
    tables = tabs,
    pk = list(claims = "claim_id", claim_lines = "line_id"),
    fks = list(rel_fk("claim_lines", "claim_id", "claims", "claim_id")),
    sum_rules = list(rule_sum("claims", "total_cost", "claim_lines", "line_cost"))
  )

  res <- synth_linked(tabs, schema = sch, seed = 14)
  syn <- as.list(res)
  syn_sums <- tapply(syn$claim_lines$line_cost, syn$claim_lines$claim_id, sum)
  cids <- as.integer(names(syn_sums))
  expect_lt(max(abs(syn$claims$total_cost[match(cids, syn$claims$claim_id)] - as.numeric(syn_sums))), 1e-4)
})

test_that("Snowflake, Associative M:N Bridge, and Diamond FK DAG preserve full structural coherence", {
  skip_if_not_installed("rpart")
  set.seed(305)
  hospital <- data.frame(hosp_id = 1:4, teaching = c(TRUE, TRUE, FALSE, FALSE))
  ward     <- data.frame(ward_id = 1:8, hosp_id = rep(1:4, each = 2),
                         icu = rep(c(TRUE, FALSE), 4))
  patient  <- data.frame(patient_id = 1:80, age = round(rnorm(80, 65, 10)))
  adm      <- data.frame(
    adm_id     = 1:120,
    patient_id = sample(1:80, 120, TRUE),
    ward_id    = sample(1:8, 120, TRUE),
    los        = 1L + rpois(120, 4)
  )
  # Diamond FK: lab carries BOTH adm_id and patient_id (derived from adm)
  lab <- do.call(rbind, lapply(seq_len(nrow(adm)), function(i) {
    k <- 1L + rpois(1, 1)
    data.frame(adm_id = adm$adm_id[i],
               patient_id = adm$patient_id[i],
               val = round(rnorm(k, 10, 2), 2))
  }))
  lab$lab_id <- seq_len(nrow(lab))

  # M:N associative bridge: adm <-> dx (unique pairs)
  dx_ref <- data.frame(dx_id = c("I21", "I50", "E11", "J18"),
                       grp = c("cardiac", "cardiac", "metabolic", "resp"),
                       stringsAsFactors = FALSE)
  bridge <- do.call(rbind, lapply(adm$adm_id, function(aid) {
    dxs <- sample(dx_ref$dx_id, sample(1:3, 1), replace = FALSE)
    data.frame(adm_id = aid, dx_id = dxs, stringsAsFactors = FALSE)
  }))

  tabs <- list(hospital = hospital, ward = ward, patient = patient,
               adm = adm, lab = lab, dx_ref = dx_ref, bridge = bridge)
  sch <- rel_schema(
    tables = tabs,
    roles = list(hospital = "lookup", ward = "lookup", dx_ref = "lookup",
                 patient = "entity", adm = "fact", lab = "fact", bridge = "bridge"),
    pk = list(hospital = "hosp_id", ward = "ward_id", patient = "patient_id",
              adm = "adm_id", lab = "lab_id", dx_ref = "dx_id",
              bridge = c("adm_id", "dx_id")),
    fks = list(
      rel_fk("ward",   "hosp_id",    "hospital", "hosp_id"),
      rel_fk("adm",    "patient_id", "patient",  "patient_id", driver = TRUE),
      rel_fk("adm",    "ward_id",    "ward",     "ward_id"),
      rel_fk("lab",    "adm_id",     "adm",      "adm_id", driver = TRUE),
      rel_fk("lab",    "patient_id", "patient",  "patient_id"),
      rel_fk("bridge", "adm_id",     "adm",      "adm_id", driver = TRUE),
      rel_fk("bridge", "dx_id",      "dx_ref",   "dx_id")
    )
  )

  res <- synth_linked(tabs, schema = sch, seed = 15)
  syn <- as.list(res)
  rep <- check_linkage(res, verbose = FALSE)
  expect_true(attr(rep, "ok"))

  # Diamond coherence: lab$patient_id MUST equal adm$patient_id[match(lab$adm_id, adm$adm_id)]
  adm_pat <- syn$adm$patient_id[match(syn$lab$adm_id, syn$adm$adm_id)]
  expect_identical(syn$lab$patient_id, adm_pat)

  # Bridge M:N composite uniqueness
  expect_equal(anyDuplicated(paste(syn$bridge$adm_id, syn$bridge$dx_id, sep = "\r")), 0L)
})
