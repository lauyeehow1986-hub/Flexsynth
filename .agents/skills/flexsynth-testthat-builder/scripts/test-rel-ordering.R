test_that("auto_driver selects true entity driver over lookup and coherent_via edges", {
  set.seed(2026)

  dim_patient <- data.frame(
    patient_id = 1:80,
    age = stats::rnorm(80, 55, 12),
    risk = sample(c("low", "high"), 80, replace = TRUE),
    stringsAsFactors = FALSE
  )
  dim_icd <- data.frame(
    icd_code = c("I21", "I25", "E11", "J44"),
    chapter = c("cardiac", "cardiac", "endo", "resp"),
    stringsAsFactors = FALSE
  )
  counts <- ifelse(dim_patient$risk == "high", 4L, 1L)
  pids <- rep(dim_patient$patient_id, times = counts)
  n_f <- length(pids)
  fact_adm <- data.frame(
    adm_id = seq_len(n_f),
    patient_id = pids,
    icd_code = ifelse(dim_patient$risk[pids] == "high",
                      sample(c("I21", "I25"), n_f, TRUE),
                      sample(c("E11", "J44"), n_f, TRUE)),
    los = ifelse(dim_patient$risk[pids] == "high", 6L, 2L) + stats::rpois(n_f, 1),
    stringsAsFactors = FALSE
  )

  sch <- rel_schema(
    tables = list(dim_patient = dim_patient, dim_icd = dim_icd, fact_adm = fact_adm),
    roles = list(dim_patient = "entity", dim_icd = "lookup", fact_adm = "fact"),
    pk = list(dim_patient = "patient_id", dim_icd = "icd_code", fact_adm = "adm_id"),
    fks = list(
      rel_fk("fact_adm", "icd_code", "dim_icd", "icd_code"),
      rel_fk("fact_adm", "patient_id", "dim_patient", "patient_id")
    ),
    auto_driver = TRUE,
    fk_order = "cmi"
  )

  sc <- sch$driver_scores$fact_adm
  expect_equal(sc$parent[sc$selected_driver], "dim_patient")
  expect_equal(sch$fk_order$fact_adm, c("patient_id", "icd_code"))
})

test_that("CMI FK ordering prioritizes high-information secondary FK over noise FK", {
  set.seed(2027)

  dim_pat <- data.frame(patient_id = 1:100, sex = sample(c("F", "M"), 100, TRUE), stringsAsFactors = FALSE)
  dim_signal <- data.frame(sig_id = 1:4, tier = c("A", "A", "B", "B"), stringsAsFactors = FALSE)
  dim_noise  <- data.frame(noise_id = 1:4, grp = c("X", "Y", "Z", "W"), stringsAsFactors = FALSE)

  n_f <- 200L
  sig_fk <- sample(1:4, n_f, replace = TRUE)
  fact <- data.frame(
    fid = seq_len(n_f),
    patient_id = rep(1:100, each = 2L),
    noise_id = sample(1:4, n_f, replace = TRUE),
    sig_id = sig_fk,
    cost = ifelse(sig_fk <= 2L, 100, 900) + stats::rnorm(n_f, 0, 10)
  )

  sch <- rel_schema(
    tables = list(dim_pat = dim_pat, dim_signal = dim_signal, dim_noise = dim_noise, fact = fact),
    roles = list(dim_pat = "entity", dim_signal = "lookup", dim_noise = "lookup", fact = "fact"),
    pk = list(dim_pat = "patient_id", dim_signal = "sig_id", dim_noise = "noise_id", fact = "fid"),
    fks = list(
      rel_fk("fact", "patient_id", "dim_pat", "patient_id", driver = TRUE),
      rel_fk("fact", "noise_id", "dim_noise", "noise_id"),
      rel_fk("fact", "sig_id", "dim_signal", "sig_id")
    ),
    fk_order = "cmi"
  )

  expect_equal(sch$fk_order$fact, c("patient_id", "sig_id", "noise_id"))
})

test_that("Sequential sibling-summary conditioning recovers cross-spoke Fan correlation", {
  skip_if_not_installed("rpart")
  set.seed(2028)

  n_p <- 180L
  latent_severe <- stats::rbinom(n_p, 1L, 0.5)
  patients <- data.frame(
    patient_id = seq_len(n_p),
    sex = sample(c("F", "M"), n_p, replace = TRUE),
    stringsAsFactors = FALSE
  )
  n_adm_p <- ifelse(latent_severe == 1L, 3L, sample(0:1, n_p, replace = TRUE))
  adm_pid <- rep(seq_len(n_p), times = n_adm_p)
  admissions <- data.frame(
    adm_id = seq_len(length(adm_pid)),
    patient_id = adm_pid,
    acuity = ifelse(latent_severe[adm_pid] == 1L, 90, 20) + stats::rnorm(length(adm_pid), 0, 5)
  )
  n_clm_p <- ifelse(latent_severe == 1L, 4L, 1L)
  clm_pid <- rep(seq_len(n_p), times = n_clm_p)
  claims <- data.frame(
    clm_id = seq_len(length(clm_pid)),
    patient_id = clm_pid,
    amount = ifelse(latent_severe[clm_pid] == 1L, 5000, 200) + stats::rnorm(length(clm_pid), 0, 50)
  )

  tabs <- list(patients = patients, admissions = admissions, claims = claims)
  roles <- list(patients = "entity", admissions = "fact", claims = "fact")
  pk <- list(patients = "patient_id", admissions = "adm_id", claims = "clm_id")
  fks <- list(
    rel_fk("admissions", "patient_id", "patients", "patient_id"),
    rel_fk("claims", "patient_id", "patients", "patient_id")
  )

  sch_none <- rel_schema(tabs, fks = fks, roles = roles, pk = pk, sibling_bridge = "none")
  sch_seq  <- rel_schema(tabs, fks = fks, roles = roles, pk = pk, sibling_bridge = "sequential")

  syn_none <- as.list(synth_linked(sch_none, m = 1L, method = "cart", seed = 42L))
  syn_seq  <- as.list(synth_linked(sch_seq,  m = 1L, method = "cart", seed = 42L))

  expect_identical(names(syn_seq$patients), names(patients))

  cross_cor <- function(db) {
    p_k <- db$patients$patient_id
    d1 <- tabulate(match(db$admissions$patient_id, p_k), nbins = length(p_k))
    d2 <- tabulate(match(db$claims$patient_id, p_k), nbins = length(p_k))
    stats::cor(d1, d2)
  }

  expect_gt(cross_cor(tabs), 0.80)
  expect_lt(abs(cross_cor(syn_none)), 0.30)
  expect_gt(cross_cor(syn_seq), 0.65)
})
