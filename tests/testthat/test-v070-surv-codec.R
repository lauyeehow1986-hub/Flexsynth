test_that("native survival::Surv round-trips all 6 Surv types losslessly under Track A", {
  skip_if_not_installed("survival")
  set.seed(7001)
  n <- 120L
  x1 <- stats::rnorm(n, 60, 10)
  grp <- factor(sample(c("ctrl", "trt"), n, replace = TRUE))
  t1 <- pmax(1, round(stats::rexp(n, rate = 0.02)))
  st <- stats::rbinom(n, 1L, 0.7)
  t_stop <- t1 + pmax(1, round(stats::rexp(n, rate = 0.05)))
  iv_st <- sample(0:3, n, replace = TRUE, prob = c(0.3, 0.3, 0.2, 0.2))
  iv_t2 <- ifelse(iv_st == 3L, t1 + pmax(1, round(stats::rexp(n, 0.05))),
                  ifelse(iv_st == 1L, 1, t1))
  ms_fac <- factor(sample(c("censor", "eventA", "eventB"), n, replace = TRUE,
                          prob = c(0.4, 0.35, 0.25)),
                   levels = c("censor", "eventA", "eventB"))

  df <- data.frame(
    id     = seq_len(n),
    age    = x1,
    grp    = grp,
    s_r    = survival::Surv(t1, st, type = "right"),
    s_l    = survival::Surv(t1, st, type = "left"),
    s_c    = survival::Surv(t1, t_stop, st, type = "counting"),
    s_i    = survival::Surv(t1, iv_t2, iv_st, type = "interval"),
    s_m    = survival::Surv(t1, ms_fac, type = "mstate"),
    s_mc   = survival::Surv(t1, t_stop, ms_fac)
  )

  # Helpers work cleanly
  for (col in c("s_r", "s_l", "s_c", "s_i", "s_m", "s_mc")) {
    expect_true(is_surv(df[[col]]))
  }

  res <- synth(df, ~ id, seed = 42)
  syn <- as.data.frame(res)
  expect_equal(nrow(syn), n)

  for (col in c("s_r", "s_l", "s_c", "s_i", "s_m", "s_mc")) {
    expect_true(inherits(syn[[col]], "Surv"))
    expect_equal(attr(syn[[col]], "type"), attr(df[[col]], "type"))
    expect_equal(colnames(syn[[col]]), colnames(df[[col]]))
    expect_equal(attr(syn[[col]], "states"), attr(df[[col]], "states"))
  }

  # Counting process strictly positive stop > start
  sc_mat <- unclass(syn$s_c)
  expect_true(all(sc_mat[, "stop"] > sc_mat[, "start"]))

  smc_mat <- unclass(syn$s_mc)
  expect_true(all(smc_mat[, "stop"] > smc_mat[, "start"]))

  # Interval censoring invariant: time2 >= time1 for status == 3, time2 == 1 otherwise
  si_mat <- unclass(syn$s_i)
  s3 <- si_mat[, "status"] == 3
  if (any(s3)) expect_true(all(si_mat[s3, "time2"] >= si_mat[s3, "time1"]))
  if (any(!s3)) expect_true(all(si_mat[!s3, "time2"] == 1))
})

test_that("Surv NA rows preserve under missingness='preserve' and impute under 'impute'", {
  skip_if_not_installed("survival")
  set.seed(7002)
  n <- 120L
  t1 <- pmax(1, round(stats::rexp(n, 0.03)))
  st <- stats::rbinom(n, 1L, 0.65)
  t1[1:24] <- NA_real_
  df <- data.frame(
    id   = seq_len(n),
    age  = stats::rnorm(n, 55, 10),
    surv = survival::Surv(t1, st)
  )

  syn_pres <- as.data.frame(synth(df, ~ id, tuning = synth_control(missingness = "preserve"), seed = 1))
  expect_true(inherits(syn_pres$surv, "Surv"))
  expect_gt(sum(surv_is_na(syn_pres$surv)), 5L)

  syn_imp <- as.data.frame(synth(df, ~ id, tuning = synth_control(missingness = "impute"), seed = 2))
  expect_true(inherits(syn_imp$surv, "Surv"))
  expect_equal(sum(surv_is_na(syn_imp$surv)), 0L)
})

test_that("Surv works across longitudinal, linked rel_schema, and pool_synth(coxph)", {
  skip_if_not_installed("survival")
  set.seed(7003)

  # Longitudinal counting-process style table
  n_id <- 60L
  df_lg <- data.frame(
    id    = rep(seq_len(n_id), each = 2L),
    visit = rep(1:2, times = n_id),
    age   = rep(round(stats::rnorm(n_id, 60, 8)), each = 2L),
    surv  = survival::Surv(
      pmax(1, round(stats::rexp(2L * n_id, 0.04))),
      stats::rbinom(2L * n_id, 1L, 0.6)
    )
  )
  syn_lg <- as.data.frame(synth(df_lg, ~ id / visit, seed = 10))
  expect_true(inherits(syn_lg$surv, "Surv"))
  expect_equal(attr(syn_lg$surv, "type"), "right")

  # Linked schema
  dim_p <- data.frame(pid = seq_len(60L), age = round(stats::rnorm(60L, 58, 9)))
  fact_e <- data.frame(
    eid = seq_len(120L),
    pid = rep(seq_len(60L), each = 2L),
    arm = factor(sample(c("A", "B"), 120L, TRUE)),
    surv = survival::Surv(
      pmax(1, round(stats::rexp(120L, 0.03))),
      stats::rbinom(120L, 1L, 0.65)
    )
  )
  sch <- rel_schema(
    tables = list(dim_p = dim_p, fact_e = fact_e),
    roles = list(dim_p = "entity", fact_e = "fact"),
    pk = list(dim_p = "pid", fact_e = "eid"),
    fks = list(rel_fk("fact_e", "pid", "dim_p", "pid"))
  )
  syn_lk <- as.list(synth_linked(sch, seed = 11))
  expect_true(inherits(syn_lk$fact_e$surv, "Surv"))
  expect_equal(attr(syn_lk$fact_e$surv, "type"), "right")

  # pool_synth with survival::coxph
  n_cox <- 200L
  trt <- stats::rbinom(n_cox, 1L, 0.5)
  tm  <- stats::rexp(n_cox, rate = exp(-2 + 0.7 * trt))
  ev  <- stats::rbinom(n_cox, 1L, 0.8)
  df_cox <- data.frame(id = seq_len(n_cox), trt = trt, surv = survival::Surv(tm, ev))
  res_m <- synth(df_cox, ~ id, m = 3L, seed = 12)
  pl <- pool_synth(res_m, function(d) survival::coxph(surv ~ trt, data = d))
  expect_s3_class(pl, "flexsynth_pool")
  expect_true("trt" %in% pl$estimates$term)
  expect_true(is.finite(pl$estimates$estimate[pl$estimates$term == "trt"]))
})

test_that("Track B DP handles Surv across flat/longitudinal/linked and fails closed on missing public bounds", {
  skip_if_not_installed("survival")
  set.seed(7004)
  n <- 240L
  t1 <- pmax(1, round(stats::rexp(n, 0.02)))
  st <- stats::rbinom(n, 1L, 0.7)
  t1[1:36] <- NA_real_
  df <- data.frame(
    id   = seq_len(n),
    grp  = factor(sample(c("A", "B"), n, TRUE), levels = c("A", "B")),
    surv = survival::Surv(t1, st)
  )

  # domain = "dp" + na_handling = "bin"
  dp_auto <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                        bins = 6L, domain = "dp", na_handling = "bin")
  res_dp <- synth(df, ~ id, privacy = dp_auto, seed = 20)
  sdp <- as.data.frame(res_dp)
  expect_true(inherits(sdp$surv, "Surv"))
  expect_equal(attr(sdp$surv, "type"), "right")
  expect_gt(sum(surv_is_na(sdp$surv)), 5L)
  expect_s3_class(res_dp$privacy, "dp_accounting")

  # domain = "public" with vector bounds AND component list bounds
  dp_pub_vec <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                           bins = 6L, domain = "public",
                           bounds = list(surv = c(0, 365)))
  spv <- as.data.frame(synth(df, ~ id, privacy = dp_pub_vec, seed = 21))
  expect_true(inherits(spv$surv, "Surv"))

  dp_pub_list <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                            bins = 6L, domain = "public",
                            bounds = list(surv = list(time = c(0, 365))))
  spl <- as.data.frame(synth(df, ~ id, privacy = dp_pub_list, seed = 22))
  expect_true(inherits(spl$surv, "Surv"))

  # Fail closed when domain = "public" omits Surv bounds
  dp_pub_miss <- dp_control(epsilon = 2, delta = 1e-5, mechanism = "gaussian",
                            domain = "public")
  expect_error(synth(df, ~ id, privacy = dp_pub_miss, seed = 23),
               "bounds", ignore.case = TRUE)

  # Longitudinal DP
  df_lg <- data.frame(
    id = rep(1:100, each = 2L),
    visit = rep(1:2, times = 100L),
    surv = survival::Surv(pmax(1, round(stats::rexp(200L, 0.03))),
                          stats::rbinom(200L, 1L, 0.7))
  )
  dp_lg <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                      max_rows_per_person = 2L, bins = 5L, domain = "dp")
  slg <- as.data.frame(synth(df_lg, ~ id / visit, privacy = dp_lg, seed = 24))
  expect_true(inherits(slg$surv, "Surv"))

  # Linked DP
  p_tab <- data.frame(pid = 1:100, grp = factor(sample(c("A", "B"), 100, TRUE)))
  c_tab <- data.frame(
    cid = 1:200,
    pid = rep(1:100, each = 2L),
    surv = survival::Surv(pmax(1, round(stats::rexp(200L, 0.03))),
                          stats::rbinom(200L, 1L, 0.7))
  )
  sch <- rel_schema(
    tables = list(p_tab = p_tab, c_tab = c_tab),
    roles = list(p_tab = "entity", c_tab = "fact"),
    pk = list(p_tab = "pid", c_tab = "cid"),
    fks = list(rel_fk("c_tab", "pid", "p_tab", "pid"))
  )
  slk <- as.list(synth_linked(sch, privacy = dp_lg, seed = 25))
  expect_true(inherits(slk$c_tab$surv, "Surv"))
})

test_that("diagnose, plot, disclosure_risk, and check_feasibility support Surv natively", {
  skip_if_not_installed("survival")
  set.seed(7005)
  n <- 120L
  t1 <- pmax(1, round(stats::rexp(n, 0.03)))
  st <- stats::rbinom(n, 1L, 0.6)
  t1[1:12] <- NA_real_
  df <- data.frame(
    id   = seq_len(n),
    age  = stats::rnorm(n, 60, 10),
    surv = survival::Surv(t1, st)
  )
  syn <- as.data.frame(synth(df, ~ id, seed = 30))

  d <- diagnose(df, syn, vars = c("age", "surv"))
  u_s <- d$univariate[d$univariate$variable == "surv", ]
  expect_equal(u_s$type, "survival")
  expect_equal(u_s$metric, "km")
  expect_true(is.finite(u_s$distance) && u_s$distance >= 0 && u_s$distance <= 1)
  expect_false(is.null(d$pmse))
  expect_equal(d$missingness$by_var$real_na_rate[d$missingness$by_var$variable == "surv"], 12 / n)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  pb <- graphics::par(c("mfrow", "mar", "oma"))
  expect_invisible(plot(d, vars = "surv"))
  expect_identical(pb, graphics::par(c("mfrow", "mar", "oma")))

  dr <- disclosure_risk(df, syn, quasi = c("age", "surv"))
  expect_s3_class(dr, "flexsynth_disclosure")
  expect_true(is.finite(dr$dcr$median_syn))

  # Low-event feasibility flag (< 10 events)
  df_low <- data.frame(
    id = seq_len(60L),
    age = stats::rnorm(60L, 55, 8),
    surv = survival::Surv(pmax(1, round(stats::rexp(60L, 0.03))), c(rep(1L, 4L), rep(0L, 56L)))
  )
  f_low <- check_feasibility(df_low, ~ id)
  expect_true(any(grepl("event|survival|Surv", f_low$flags$issue, ignore.case = TRUE)))
})
