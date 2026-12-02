# Phase 1: Native temporal types & fail-closed S3 class enforcement under Track B (DP).

test_that("Track B domain = 'public' rejects unbounded Date/POSIXct/difftime and accepts typed bounds", {
  set.seed(101)
  df <- data.frame(
    id = 1:60,
    admit_date = as.Date("2024-01-01") + sample(0:120, 60, replace = TRUE),
    admit_ts   = as.POSIXct("2024-01-01 08:00:00", tz = "Asia/Singapore") +
      sample(0:50, 60, replace = TRUE) * 3600,
    dur        = as.difftime(sample(1:10, 60, replace = TRUE), units = "days"),
    sex        = factor(sample(c("F", "M"), 60, replace = TRUE))
  )

  expect_error(
    synth(df, ~ id, privacy = dp_control(epsilon = 1, delta = 1e-5,
                                         mechanism = "gaussian", domain = "public"),
          seed = 1),
    "requires `bounds`"
  )

  bnds <- list(
    admit_date = as.Date(c("2023-12-01", "2024-06-01")),
    admit_ts   = as.POSIXct(c("2023-12-01 00:00:00", "2024-06-01 00:00:00"),
                            tz = "Asia/Singapore"),
    dur        = as.difftime(c(0, 14), units = "days")
  )
  res <- expect_no_warning(
    synth(df, ~ id,
          privacy = dp_control(epsilon = 1.5, delta = 1e-5, mechanism = "gaussian",
                               domain = "public", bounds = bnds),
          seed = 1)
  )
  syn <- as.data.frame(res)
  expect_s3_class(syn$admit_date, "Date")
  expect_s3_class(syn$admit_ts, "POSIXct")
  expect_identical(attr(syn$admit_ts, "tzone"), "Asia/Singapore")
  expect_s3_class(syn$dur, "difftime")
  expect_identical(attr(syn$dur, "units"), "days")
  expect_true(all(syn$admit_date >= bnds$admit_date[1] & syn$admit_date <= bnds$admit_date[2]))
  expect_true(all(syn$admit_ts >= bnds$admit_ts[1] & syn$admit_ts <= bnds$admit_ts[2]))
})

test_that("Track B domain = 'dp' privately estimates temporal bounds with zero leakage (flat, longitudinal, linked)", {
  set.seed(102)
  df_flat <- data.frame(
    id = 1:80,
    admit_date = as.Date("2024-01-01") + sample(0:90, 80, replace = TRUE),
    grp        = factor(sample(c("A", "B"), 80, replace = TRUE))
  )
  df_flat$admit_lt <- as.POSIXlt(
    as.POSIXct("2024-02-01 10:30:00", tz = "UTC") +
      sample(0:20, 80, replace = TRUE) * 60
  )

  res_flat <- expect_no_warning(
    synth(df_flat, ~ id,
          privacy = dp_control(epsilon = 2, delta = 1e-5, mechanism = "gaussian",
                               domain = "dp"),
          seed = 2)
  )
  syn_flat <- as.data.frame(res_flat)
  expect_s3_class(syn_flat$admit_date, "Date")
  expect_s3_class(syn_flat$admit_lt, "POSIXlt")
  expect_identical(attr(syn_flat$admit_lt, "tzone")[1], "UTC")
  expect_true(all(c("admit_date", "admit_lt") %in% res_flat$privacy$domain$vars))
  expect_gt(res_flat$privacy$domain$frac, 0)

  # Longitudinal ~ id / visit
  df_long <- data.frame(
    id         = rep(1:50, each = 2),
    visit      = rep(1:2, times = 50),
    visit_date = as.Date("2024-01-01") + rep(c(0, 14), times = 50) +
      sample(0:30, 100, replace = TRUE),
    sbp        = round(rnorm(100, 130, 12))
  )
  res_long <- expect_no_warning(
    synth(df_long, ~ id / visit,
          privacy = dp_control(epsilon = 2, delta = 1e-5, mechanism = "gaussian",
                               max_rows_per_person = 2, domain = "dp"),
          seed = 3)
  )
  syn_long <- as.data.frame(res_long)
  expect_s3_class(syn_long$visit_date, "Date")
  expect_true("visit_date" %in% res_long$privacy$domain$vars)

  # Linked synth_linked()
  pat <- data.frame(id = 1:40, dob = as.Date("1960-01-01") + sample(0:5000, 40, TRUE))
  adm <- data.frame(
    id           = rep(1:40, each = 2),
    admission_id = rep(1:2, times = 40),
    admit_date   = as.Date("2024-01-01") + sample(0:200, 80, TRUE)
  )
  res_link <- expect_no_warning(
    synth_linked(
      list(patients = pat, admissions = adm),
      list(patients = ~ id, admissions = ~ id / admission_id),
      list(patients = "id", admissions = c("id", "admission_id")),
      privacy = dp_control(epsilon = 2, delta = 1e-5, mechanism = "gaussian",
                           max_rows_per_person = 2, cross_table = TRUE, domain = "dp"),
      seed = 4
    )
  )
  syn_link <- as.list(res_link)
  expect_s3_class(syn_link$patients$dob, "Date")
  expect_s3_class(syn_link$admissions$admit_date, "Date")
  expect_true(all(c("patients.dob", "admissions.admit_date") %in%
                    res_link$privacy$domain$vars))
})

test_that("Track B fails closed on unrecognised S3 classes under public/dp domains", {
  df_bad <- data.frame(id = 1:30, x = rnorm(30))
  df_bad$weird <- structure(seq_len(30), class = "weird_s3")

  for (dom in c("public", "dp")) {
    bnds <- if (dom == "public") list(x = c(-5, 5)) else NULL
    expect_error(
      synth(df_bad, ~ id,
            privacy = dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian",
                                 domain = dom, bounds = bnds),
            seed = 1),
      "does not support"
    )
  }

  df_long <- data.frame(id = rep(1:15, each = 2), visit = rep(1:2, 15))
  df_long$weird <- structure(seq_len(30), class = "weird_s3")
  expect_error(
    synth(df_long, ~ id / visit,
          privacy = dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian",
                               max_rows_per_person = 2, domain = "dp"),
          seed = 1),
    "does not support"
  )

  p <- data.frame(id = 1:15, x = rnorm(15))
  c_bad <- data.frame(id = 1:15, cid = 1L)
  c_bad$weird <- structure(seq_len(15), class = "weird_s3")
  expect_error(
    synth_linked(
      list(p = p, c = c_bad),
      list(p = ~ id, c = ~ id / cid),
      list(p = "id", c = c("id", "cid")),
      privacy = dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian",
                           max_rows_per_person = 2, domain = "dp"),
      seed = 1
    ),
    "does not support"
  )
})
