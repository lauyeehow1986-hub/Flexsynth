# Phase 2: Native Date / POSIXct / POSIXlt / difftime / hms synthesis,
# chronological chains, longitudinal monotone waiting times, parent-interval
# bounds, calendar context, and diagnostics / disclosure risk.

test_that("synth() preserves Date, POSIXct (with tzone), POSIXlt, difftime, and hms across methods & NAs", {
  set.seed(201)
  n <- 120
  df <- data.frame(
    id     = seq_len(n),
    dt     = as.Date("2024-01-01") + sample(0:90, n, replace = TRUE),
    ts_sg  = as.POSIXct("2024-01-01 08:00:00", tz = "Asia/Singapore") +
      sample(0:100, n, replace = TRUE) * 3600,
    dur    = as.difftime(sample(1:20, n, replace = TRUE), units = "hours"),
    x      = rnorm(n, 50, 10)
  )
  df$tod <- structure(sample(c(28800, 32400, 46800, 61200), n, replace = TRUE),
                      units = "secs", class = c("hms", "difftime"))
  df$ts_lt <- as.POSIXlt(
    as.POSIXct("2024-01-01 09:00:00", tz = "UTC") +
      sample(0:60, n, replace = TRUE) * 60
  )
  df$dt[sample(n, 15)] <- NA
  df$ts_sg[sample(n, 12)] <- NA

  for (mth in c("sample", "cart", "norm", "normrank")) {
    if (mth == "cart" && !requireNamespace("rpart", quietly = TRUE)) next
    syn <- as.data.frame(synth(df, ~ id, method = mth, seed = 10))
    expect_s3_class(syn$dt, "Date")
    expect_s3_class(syn$ts_sg, "POSIXct")
    expect_identical(attr(syn$ts_sg, "tzone"), "Asia/Singapore")
    expect_s3_class(syn$ts_lt, "POSIXlt")
    expect_identical(attr(syn$ts_lt, "tzone")[1], "UTC")
    expect_s3_class(syn$dur, "difftime")
    expect_identical(attr(syn$dur, "units"), "hours")
    expect_s3_class(syn$tod, "hms")
    expect_true(anyNA(syn$dt))
    expect_true(anyNA(syn$ts_sg))

    # Empirical quantum preserved for whole-day Date and whole-hour POSIXct
    obs_dt <- as.numeric(syn$dt[!is.na(syn$dt)])
    expect_true(all(abs(obs_dt - round(obs_dt)) < 1e-6))
    obs_sg <- as.numeric(syn$ts_sg[!is.na(syn$ts_sg)])
    expect_true(all(abs(obs_sg - round(obs_sg / 3600) * 3600) < 1e-6))
  }
})

test_that("intra-row chronological chains hold 100% by construction without rejection warnings", {
  skip_if_not_installed("rpart")
  set.seed(202)
  n <- 150
  admit_ts    <- as.POSIXct("2024-01-01 00:00:00", tz = "UTC") + sample(0:200, n, TRUE) * 3600
  triage_ts   <- admit_ts  + sample(5:60, n, TRUE) * 60
  pci_ts      <- triage_ts + sample(15:180, n, TRUE) * 60
  discharge_ts <- pci_ts   + sample(1:7, n, TRUE) * 86400

  df <- data.frame(
    id = seq_len(n),
    age = round(rnorm(n, 65, 10)),
    admit_ts = admit_ts,
    triage_ts = triage_ts,
    pci_ts = pci_ts,
    discharge_ts = discharge_ts
  )

  # Even with reversed visit_sequence or tight 4-step chain, no rejection warnings!
  syn <- expect_no_warning(
    as.data.frame(synth(df, ~ id, method = "cart", seed = 21))
  )
  expect_true(all(syn$admit_ts <= syn$triage_ts))
  expect_true(all(syn$triage_ts <= syn$pci_ts))
  expect_true(all(syn$pci_ts <= syn$discharge_ts))
})

test_that("longitudinal monotone timestamps preserve non-decreasing visit dates per unit", {
  skip_if_not_installed("rpart")
  set.seed(203)
  n_subj <- 80
  rows <- lapply(seq_len(n_subj), function(i) {
    k <- sample(2:4, 1)
    t0 <- as.Date("2023-06-01") + sample(0:120, 1)
    gaps <- c(0, cumsum(sample(7:45, k - 1L, replace = TRUE)))
    data.frame(
      id = i,
      visit = seq_len(k),
      visit_date = t0 + gaps,
      sbp = round(rnorm(k, 130, 12))
    )
  })
  df <- do.call(rbind, rows)

  syn <- as.data.frame(synth(df, ~ id / visit, method = "cart", seed = 22))
  expect_s3_class(syn$visit_date, "Date")
  mono <- tapply(as.numeric(syn$visit_date), syn$id, function(v) all(diff(v) >= 0))
  expect_true(all(mono))
})

test_that("cross-table parent-interval containment holds 100% for Date/POSIXct child timestamps", {
  skip_if_not_installed("rpart")
  set.seed(204)
  pat <- data.frame(id = 1:50, age = round(rnorm(50, 62, 10)))
  adm <- do.call(rbind, lapply(pat$id, function(pid) {
    k <- 1L + rpois(1, 0.5)
    t0 <- as.Date("2024-01-01") + sample(0:90, k, TRUE)
    los <- sample(0:10, k, TRUE) # includes 0-day same-day stays!
    data.frame(id = pid, admission_id = seq_len(k),
               admit_date = t0, discharge_date = t0 + los)
  }))
  labs <- do.call(rbind, lapply(seq_len(nrow(adm)), function(i) {
    k <- 1L + rpois(1, 1.5)
    span <- as.numeric(adm$discharge_date[i] - adm$admit_date[i])
    off <- if (span == 0) rep(0, k) else sample(0:span, k, TRUE)
    data.frame(id = adm$id[i], admission_id = adm$admission_id[i],
               lab_number = seq_len(k),
               lab_date = adm$admit_date[i] + off,
               val = round(rnorm(k, 5, 1), 2))
  }))

  res <- synth_linked(
    tables = list(patients = pat, admissions = adm, labs = labs),
    structures = list(patients = ~ id, admissions = ~ id / admission_id,
                      labs = ~ id / admission_id / lab_number),
    keys = list(patients = "id", admissions = c("id", "admission_id"),
                labs = c("id", "admission_id", "lab_number")),
    seed = 23
  )
  syn <- as.list(res)
  expect_s3_class(syn$admissions$admit_date, "Date")
  expect_s3_class(syn$admissions$discharge_date, "Date")
  expect_s3_class(syn$labs$lab_date, "Date")
  expect_true(all(syn$admissions$admit_date <= syn$admissions$discharge_date))

  ak <- paste(syn$admissions$id, syn$admissions$admission_id, sep = "\r")
  lk <- paste(syn$labs$id, syn$labs$admission_id, sep = "\r")
  idx <- match(lk, ak)
  expect_true(all(syn$labs$lab_date >= syn$admissions$admit_date[idx]))
  expect_true(all(syn$labs$lab_date <= syn$admissions$discharge_date[idx]))
})

test_that("cyclical calendar features preserve weekday vs weekend clinical patterns", {
  skip_if_not_installed("rpart")
  set.seed(205)
  # Construct weekdays-heavy elective admission pattern
  pool_days <- as.Date("2024-01-01") + 0:180
  wd <- as.integer(format(pool_days, "%u")) # 1..5 Mon-Fri, 6..7 Sat-Sun
  weekday_days <- pool_days[wd <= 5L]
  weekend_days <- pool_days[wd >= 6L]

  n <- 300
  elective <- sample(c(TRUE, FALSE), n, replace = TRUE, prob = c(0.75, 0.25))
  admit_date <- as.Date(ifelse(
    elective,
    sample(weekday_days, n, replace = TRUE),
    sample(weekend_days, n, replace = TRUE)
  ), origin = "1970-01-01")

  df <- data.frame(id = seq_len(n), admit_date = admit_date, elective = elective)
  syn <- as.data.frame(synth(df, ~ id, method = "cart",
                             tuning = synth_control(smoothing = FALSE), seed = 24))
  syn_wd <- as.integer(format(syn$admit_date, "%u")) <= 5L
  # Elective admissions should remain strongly weekday-skewed
  expect_gt(mean(syn_wd[syn$elective]) - mean(syn_wd[!syn$elective]), 0.5)
})

test_that("diagnose() and disclosure_risk() handle temporal columns continuously", {
  set.seed(206)
  n <- 100
  df <- data.frame(
    id = seq_len(n),
    admit_date = as.Date("2024-01-01") + seq_len(n),
    ts = as.POSIXct("2024-01-01 08:00:00", tz = "UTC") + seq_len(n) * 3600,
    x = rnorm(n)
  )
  syn <- df
  syn$admit_date <- syn$admit_date + 1L
  syn$ts <- syn$ts + 1

  d <- diagnose(df, syn, vars = c("admit_date", "ts", "x"))
  u <- d$univariate
  expect_equal(u$type[u$variable == "admit_date"], "temporal")
  expect_equal(u$metric[u$variable == "admit_date"], "ks")
  expect_equal(u$type[u$variable == "ts"], "temporal")
  expect_true("admit_date" %in% d$correlation$vars)

  tmp_pdf <- tempfile(fileext = ".pdf")
  on.exit(unlink(tmp_pdf), add = TRUE)
  grDevices::pdf(tmp_pdf)
  expect_no_error(plot(d))
  grDevices::dev.off()

  dr <- disclosure_risk(df, syn, quasi = c("ts"))
  # 1 second shift out of 100 hours (~356400s) -> DCR << 0.01 (not 1.0 categorical mismatch!)
  expect_lt(dr$dcr$median_syn, 0.01)
})
