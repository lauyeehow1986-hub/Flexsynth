# Regression tests for the 3 Round 2 open-source stress-test edge cases (v0.3.2).

test_that("rel_schema() coherent_via accepts table or FK column name and errors on invalid coherent_via", {
  skip_if_not_installed("rpart")
  set.seed(901)

  dim_center <- data.frame(center_id = 1:6, region = c("A", "A", "B", "B", "C", "C"),
                           stringsAsFactors = FALSE)
  dim_patient <- data.frame(
    pat_id    = 1:90,
    center_id = sample(1:6, 90, replace = TRUE),
    age       = round(rnorm(90, 45, 10))
  )
  fact_ep <- do.call(rbind, lapply(seq_len(nrow(dim_patient)), function(i) {
    k <- sample(1:3, 1)
    data.frame(
      pat_id    = dim_patient$pat_id[i],
      center_id = dim_patient$center_id[i],
      score     = round(rnorm(k, 10, 2), 2)
    )
  }))
  fact_ep$ep_id <- seq_len(nrow(fact_ep))
  tabs <- list(dim_center = dim_center, dim_patient = dim_patient, fact_ep = fact_ep)

  for (via in c("dim_patient", "pat_id")) {
    sch <- rel_schema(
      tables = tabs,
      roles = list(dim_center = "lookup", dim_patient = "entity", fact_ep = "fact"),
      pk = list(dim_center = "center_id", dim_patient = "pat_id", fact_ep = "ep_id"),
      fks = list(
        rel_fk("dim_patient", "center_id", "dim_center", "center_id"),
        rel_fk("fact_ep",     "pat_id",    "dim_patient", "pat_id", driver = TRUE),
        rel_fk("fact_ep",     "center_id", "dim_center",  "center_id", coherent_via = via)
      )
    )
    expect_true(length(sch$diamond_fks$fact_ep) == 1L)
    expect_true(isTRUE(sch$diamond_fks$fact_ep[[1L]]$diamond))
    res <- synth_linked(tabs, schema = sch, seed = 902)
    syn <- as.list(res)
    exp_ctr <- syn$dim_patient$center_id[match(syn$fact_ep$pat_id, syn$dim_patient$pat_id)]
    expect_identical(syn$fact_ep$center_id, exp_ctr)
  }

  expect_error(
    rel_schema(
      tables = tabs,
      roles = list(dim_center = "lookup", dim_patient = "entity", fact_ep = "fact"),
      pk = list(dim_center = "center_id", dim_patient = "pat_id", fact_ep = "ep_id"),
      fks = list(
        rel_fk("dim_patient", "center_id", "dim_center", "center_id"),
        rel_fk("fact_ep",     "pat_id",    "dim_patient", "pat_id", driver = TRUE),
        rel_fk("fact_ep",     "center_id", "dim_center",  "center_id", coherent_via = "missing_tbl")
      )
    ),
    "coherent_via"
  )
})

test_that("Track B linked DP supports root entity tables referencing immutable lookup dimensions", {
  set.seed(903)
  dim_center <- data.frame(
    center_id   = 1:5,
    center_name = factor(paste0("C", 1:5)),
    stringsAsFactors = FALSE
  )
  dim_patient <- data.frame(
    pat_id    = 1:80,
    center_id = sample(1:5, 80, replace = TRUE),
    sex       = factor(sample(c("M", "F"), 80, replace = TRUE)),
    age       = round(rnorm(80, 40, 12))
  )
  fact_ep <- data.frame(
    ep_id  = 1:150,
    pat_id = rep(1:80, length.out = 150),
    tstop  = sample(30:365, 150, replace = TRUE),
    status = factor(sample(c("0", "1"), 150, replace = TRUE))
  )
  tabs <- list(dim_center = dim_center, dim_patient = dim_patient, fact_ep = fact_ep)
  sch <- rel_schema(
    tables = tabs,
    roles = list(dim_center = "lookup", dim_patient = "entity", fact_ep = "fact"),
    pk = list(dim_center = "center_id", dim_patient = "pat_id", fact_ep = "ep_id"),
    fks = list(
      rel_fk("dim_patient", "center_id", "dim_center", "center_id"),
      rel_fk("fact_ep",     "pat_id",    "dim_patient", "pat_id", driver = TRUE)
    ),
    privacy_root = "dim_patient"
  )
  dp <- dp_control(
    epsilon = 3, delta = 1e-5, mechanism = "gaussian",
    max_rows_per_person = list(fact_ep = 4L),
    cross_table = TRUE, domain = "dp"
  )
  res <- expect_no_warning(synth_linked(tabs, schema = sch, privacy = dp, seed = 904))
  syn <- as.list(res)
  expect_true(attr(check_linkage(res, verbose = FALSE), "ok"))
  expect_identical(syn$dim_center, dim_center)
  expect_type(syn$dim_patient$center_id, "integer")
  expect_true(all(syn$dim_patient$center_id %in% dim_center$center_id))
  expect_true(all(syn$fact_ep$pat_id %in% syn$dim_patient$pat_id))
})

test_that("forest_fit (ranger) drops unused factor levels silently and preserves full levels on output", {
  skip_if_not_installed("ranger")
  set.seed(905)
  all_levs <- sprintf("L%02d", 1:50)
  df <- data.frame(
    id = 1:60,
    x  = rnorm(60),
    g  = factor(sample(c("A", "B"), 60, replace = TRUE)),
    f  = factor(sample(all_levs[1:10], 60, replace = TRUE), levels = all_levs)
  )
  res <- expect_no_warning(
    synth(df, ~ id, method = "forest",
          tuning = synth_control(forest = list(ntree = 15L)), seed = 906)
  )
  syn <- as.data.frame(res)
  expect_s3_class(syn$f, "factor")
  expect_identical(levels(syn$f), all_levs)
})
