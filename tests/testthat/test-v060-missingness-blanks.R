test_that("blank_as_na defaults to FALSE and preserves blanks while flagging and diagnosing them", {
  set.seed(6001)
  n <- 150L
  df <- data.frame(
    id   = seq_len(n),
    note = sample(c("ok", "warn", "", "   "), n, replace = TRUE, prob = c(0.4, 0.3, 0.15, 0.15)),
    grp  = factor(sample(c("A", "B", ""), n, replace = TRUE, prob = c(0.4, 0.4, 0.2))),
    x    = stats::rnorm(n, 50, 10),
    stringsAsFactors = FALSE
  )

  ctrl <- synth_control()
  expect_false(isTRUE(ctrl$blank_as_na))
  expect_equal(ctrl$missingness, "preserve")

  res <- synth(df, ~ id, seed = 10)
  syn <- as.data.frame(res)
  expect_gt(sum(syn$note %in% c("", "   ")), 0L)
  expect_gt(sum(as.character(syn$grp) == "", na.rm = TRUE), 0L)

  d <- diagnose(df, syn, vars = c("note", "grp", "x"))
  expect_true(is.list(d$missingness))
  tbl <- d$missingness$by_var
  expect_true(all(c("variable", "real_na_rate", "syn_na_rate", "abs_na_diff",
                    "real_blank_rate", "syn_blank_rate", "abs_blank_diff") %in% names(tbl)))
  expect_gt(tbl$real_blank_rate[tbl$variable == "note"], 0.1)
  expect_gt(tbl$syn_blank_rate[tbl$variable == "note"], 0.05)
  expect_equal(tbl$real_blank_rate[tbl$variable == "x"], 0)
  expect_true(is.finite(d$missingness$pattern_tvd))

  printed <- paste(utils::capture.output(print(d)), collapse = "\n")
  expect_match(printed, "Missingness|blank", ignore.case = TRUE)

  f <- check_feasibility(df, ~ id)
  expect_true(any(grepl("blank", f$flags$issue, ignore.case = TRUE)))
  expect_true(is.list(f$missingness_summary))
  expect_gt(f$missingness_summary$by_var$blank_rate[f$missingness_summary$by_var$variable == "note"], 0.1)
})

test_that("blank_as_na = TRUE converts blank/whitespace in char and factor safely with invalid UTF-8", {
  set.seed(6002)
  raw_bad <- "\xff\xfe"
  Encoding(raw_bad) <- "UTF-8"
  ch <- c("", "   ", "\t\n", "alpha", "beta", raw_bad, NA_character_)
  fc <- factor(c("", "  ", "low", "med", "high", NA_character_),
               levels = c("", "  ", "low", "med", "high"))
  of <- ordered(c("", "low", "med", "high", "  ", NA_character_),
                levels = c("", "  ", "low", "med", "high"))

  expect_identical(
    is_blank_string(ch),
    c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
  )
  df_mix <- data.frame(ch = ch, stringsAsFactors = FALSE)
  df_norm <- normalise_blank_strings(df_mix, "ch")
  expect_equal(sum(is.na(df_norm$ch)), 4L)
  expect_true(raw_bad %in% df_norm$ch[!is.na(df_norm$ch)])

  df_f <- data.frame(fc = fc, of = of)
  df_fn <- normalise_blank_strings(df_f, c("fc", "of"))
  expect_equal(sum(is.na(df_fn$fc)), 3L)
  expect_equal(sum(is.na(df_fn$of)), 3L)
  expect_false(any(c("", "  ") %in% levels(df_fn$fc)))
  expect_false(any(c("", "  ") %in% levels(df_fn$of)))
  expect_true(is.ordered(df_fn$of))
})

test_that("Track A missingness = 'impute' vs 'preserve' works on flat, longitudinal, and linked data", {
  set.seed(6003)
  n <- 120L
  age <- stats::rnorm(n, 55, 10)
  df <- data.frame(
    id     = seq_len(n),
    age    = age,
    lab    = 10 + 0.5 * age + stats::rnorm(n, 0, 2),
    note   = sample(c("ok", "high", "", "  "), n, replace = TRUE),
    all_na = rep(NA_real_, n),
    stringsAsFactors = FALSE
  )
  df$lab[sample.int(n, 30L)] <- NA_real_

  # preserve (default) keeps NAs; blank_as_na = TRUE folds blanks to NA
  res_pres <- synth(df, ~ id, tuning = synth_control(missingness = "preserve", blank_as_na = TRUE), seed = 1)
  syn_pres <- as.data.frame(res_pres)
  expect_gt(sum(is.na(syn_pres$lab)), 5L)
  expect_equal(sum(syn_pres$note %in% c("", "  "), na.rm = TRUE), 0L)
  expect_gt(sum(is.na(syn_pres$note)), 5L)
  expect_true(all(is.na(syn_pres$all_na)))

  # impute fills observed-conditional draws for partial-NA columns, keeps 100%-NA as NA
  res_imp <- synth(df, ~ id, tuning = synth_control(missingness = "impute", blank_as_na = TRUE), seed = 2)
  syn_imp <- as.data.frame(res_imp)
  expect_equal(sum(is.na(syn_imp$lab)), 0L)
  expect_equal(sum(is.na(syn_imp$note)), 0L)
  expect_equal(sum(syn_imp$note %in% c("", "  ")), 0L)
  expect_true(all(is.na(syn_imp$all_na)))

  # longitudinal ~ id / visit
  df_long <- data.frame(
    id    = rep(1:60, each = 3L),
    visit = rep(1:3, times = 60L),
    sbp   = stats::rnorm(180L, 125, 12),
    tag   = sample(c("a", "b", ""), 180L, replace = TRUE),
    stringsAsFactors = FALSE
  )
  df_long$sbp[sample.int(180L, 35L)] <- NA_real_
  syn_long_imp <- as.data.frame(synth(
    df_long, ~ id / visit,
    tuning = synth_control(missingness = "impute", blank_as_na = TRUE),
    seed = 3
  ))
  expect_equal(sum(is.na(syn_long_imp$sbp)), 0L)
  expect_equal(sum(is.na(syn_long_imp$tag)), 0L)

  # linked rel_schema: lookup table untouched even when blank_as_na = TRUE
  dim_lk <- data.frame(lk_id = 1:3, lbl = c("A", "", "C"), stringsAsFactors = FALSE)
  dim_p  <- data.frame(pid = 1:60, age = stats::rnorm(60, 50, 10))
  dim_p$age[1:12] <- NA_real_
  fact_v <- data.frame(
    vid = 1:100,
    pid = sample(1:60, 100L, replace = TRUE),
    lk_id = sample(1:3, 100L, replace = TRUE),
    score = stats::rnorm(100L, 10, 3),
    txt = sample(c("x", "y", "  "), 100L, replace = TRUE),
    stringsAsFactors = FALSE
  )
  fact_v$score[1:20] <- NA_real_
  sch <- rel_schema(
    tables = list(dim_lk = dim_lk, dim_p = dim_p, fact_v = fact_v),
    roles = list(dim_lk = "lookup", dim_p = "entity", fact_v = "fact"),
    pk = list(dim_lk = "lk_id", dim_p = "pid", fact_v = "vid"),
    fks = list(rel_fk("fact_v", "pid", "dim_p", "pid"),
               rel_fk("fact_v", "lk_id", "dim_lk", "lk_id"))
  )
  res_lk <- synth_linked(sch, tuning = synth_control(missingness = "impute", blank_as_na = TRUE), seed = 4)
  syn_lk <- as.list(res_lk)
  expect_equal(sum(is.na(syn_lk$dim_p$age)), 0L)
  expect_equal(sum(is.na(syn_lk$fact_v$score)), 0L)
  expect_equal(sum(is.na(syn_lk$fact_v$txt)), 0L)
  expect_identical(syn_lk$dim_lk$lbl[2L], "")
})

test_that("Track B dp_control validates na_handling and blank_as_na and prints cleanly", {
  dp_def <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian")
  expect_identical(dp_def$na_handling, "clamp")
  expect_false(isTRUE(dp_def$blank_as_na))

  dp_bin <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian",
                       na_handling = "bin", blank_as_na = TRUE)
  expect_identical(dp_bin$na_handling, "bin")
  expect_true(isTRUE(dp_bin$blank_as_na))

  dp_sub <- dp_control(epsilon = 1, na_handling = c("lab", "grp"))
  expect_identical(dp_sub$na_handling, c("lab", "grp"))

  expect_error(dp_control(epsilon = 1, na_handling = character(0)))
  expect_error(dp_control(epsilon = 1, na_handling = c("lab", "")))
  expect_error(dp_control(epsilon = 1, blank_as_na = NA))

  out <- paste(utils::capture.output(print(dp_bin)), collapse = "\n")
  expect_match(out, "na_handling|NA handling", ignore.case = TRUE)
  expect_match(out, "blank_as_na|blank", ignore.case = TRUE)
})

test_that("Track B DP na_handling = 'bin' emits typed NAs with no lo/level-1 spike across engines", {
  set.seed(6004)
  n <- 300L
  df <- data.frame(
    id   = seq_len(n),
    num  = stats::rnorm(n, 100, 10),
    cnt  = sample(1:20, n, replace = TRUE),
    fac  = factor(sample(c("A", "B", "C"), n, replace = TRUE), levels = c("A", "B", "C")),
    ord  = ordered(sample(c("lo", "mid", "hi"), n, replace = TRUE), levels = c("lo", "mid", "hi")),
    flag = sample(c(FALSE, TRUE), n, replace = TRUE),
    dt   = as.Date("2022-01-01") + sample(0:90, n, replace = TRUE),
    txt  = sample(c("red", "blue", "", "   "), n, replace = TRUE, prob = c(0.4, 0.3, 0.15, 0.15)),
    stringsAsFactors = FALSE
  )
  miss_idx <- seq_len(90L)
  df$num[miss_idx]  <- NA_real_
  df$cnt[miss_idx]  <- NA_integer_
  df$fac[miss_idx]  <- NA
  df$ord[miss_idx]  <- NA
  df$flag[miss_idx] <- NA
  df$dt[miss_idx]   <- as.Date(NA)

  # Flat Gaussian tree with na_handling = "bin" + blank_as_na = TRUE
  dp_g <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                     dependence = "tree", bins = 6L,
                     domain = "dp", na_handling = "bin", blank_as_na = TRUE)
  res_g <- synth(df, ~ id, privacy = dp_g, seed = 11)
  sg <- as.data.frame(res_g)
  expect_true(is.numeric(sg$num) && sum(is.na(sg$num)) > 30L)
  expect_true(is.integer(sg$cnt) && sum(is.na(sg$cnt)) > 30L)
  expect_true(is.factor(sg$fac) && !is.ordered(sg$fac) && sum(is.na(sg$fac)) > 30L)
  expect_true(is.ordered(sg$ord) && sum(is.na(sg$ord)) > 30L)
  expect_true(is.logical(sg$flag) && sum(is.na(sg$flag)) > 30L)
  expect_true(inherits(sg$dt, "Date") && sum(is.na(sg$dt)) > 30L)
  expect_true(is.character(sg$txt) && sum(is.na(sg$txt)) > 30L)
  expect_equal(sum(sg$txt %in% c("", "   "), na.rm = TRUE), 0L)
  expect_s3_class(res_g$privacy, "dp_accounting")
  expect_equal(res_g$privacy$epsilon, 4)

  # Compare against clamp: bin should NOT spike at the minimum numeric value or level 1
  dp_c <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                     dependence = "tree", bins = 6L,
                     domain = "dp", na_handling = "clamp", blank_as_na = TRUE)
  sc <- as.data.frame(synth(df, ~ id, privacy = dp_c, seed = 11))
  expect_equal(sum(is.na(sc$num)), 0L)
  expect_equal(sum(is.na(sc$fac)), 0L)
  # Fraction of fac == "A" in bin mode should be close to 1/3 (well below clamp's ~0.5+)
  expect_lt(mean(sg$fac == "A", na.rm = TRUE), 0.45)

  # Column-subset na_handling: only "num" gets an NA bin
  dp_sub <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                       dependence = "independent", bins = 6L,
                       domain = "dp", na_handling = "num", blank_as_na = TRUE)
  ss <- as.data.frame(synth(df, ~ id, privacy = dp_sub, seed = 12))
  expect_gt(sum(is.na(ss$num)), 30L)
  expect_equal(sum(is.na(ss$cnt)), 0L)

  # Laplace pure-eps with independent & no character column
  df_nochar <- df[setdiff(names(df), "txt")]
  dp_lap <- dp_control(epsilon = 4, delta = 0, mechanism = "laplace",
                       dependence = "independent", bins = 6L,
                       domain = "dp", na_handling = "bin")
  sl <- as.data.frame(synth(df_nochar, ~ id, privacy = dp_lap, seed = 13))
  expect_gt(sum(is.na(sl$num)), 30L)

  # Full AIM with na_handling = "bin"
  df_aim <- df[c("id", "num", "fac", "flag")]
  dp_aim <- dp_control(epsilon = 4, delta = 1e-5, mechanism = "gaussian",
                       select = "aim", treewidth = 1L, bins = 5L,
                       domain = "dp", na_handling = "bin")
  sa <- as.data.frame(synth(df_aim, ~ id, privacy = dp_aim, seed = 14))
  expect_gt(sum(is.na(sa$num)), 20L)
  expect_gt(sum(is.na(sa$fac)), 20L)

  # Fail-closed: domain = "public" still rejects bare character even with na_handling = "bin"
  dp_pub <- dp_control(epsilon = 2, delta = 1e-5, mechanism = "gaussian",
                       domain = "public", na_handling = "bin",
                       bounds = list(num = c(50, 150), cnt = c(1, 20)))
  expect_error(synth(df[c("id", "num", "cnt", "txt")], ~ id, privacy = dp_pub, seed = 15),
               "public|character|factor", ignore.case = TRUE)

  # Longitudinal DP Markov with na_handling = "bin"
  df_lg <- data.frame(
    id = rep(1:150, each = 3L),
    visit = rep(1:3, times = 150L),
    bp = stats::rnorm(450L, 120, 10),
    st = sample(c("a", "b", ""), 450L, replace = TRUE),
    stringsAsFactors = FALSE
  )
  df_lg$bp[sample.int(450L, 120L)] <- NA_real_
  dp_lg <- dp_control(epsilon = 5, delta = 1e-5, mechanism = "gaussian",
                      max_rows_per_person = 3L, bins = 5L,
                      domain = "dp", na_handling = "bin", blank_as_na = TRUE)
  slg <- as.data.frame(synth(df_lg, ~ id / visit, privacy = dp_lg, seed = 16))
  expect_gt(sum(is.na(slg$bp)), 20L)
  expect_equal(sum(slg$st %in% c(""), na.rm = TRUE), 0L)
  expect_gt(sum(is.na(slg$st)), 20L)

  # Linked DP with na_handling = "bin" (using factor for categorical under linked DP)
  p_tab <- data.frame(pid = 1:150, age = stats::rnorm(150, 50, 10))
  p_tab$age[1:45] <- NA_real_
  c_tab <- data.frame(
    cid = 1:300,
    pid = rep(1:150, each = 2L),
    lab = stats::rnorm(300, 5, 1),
    grp = factor(sample(c("X", "Y", ""), 300L, replace = TRUE), levels = c("X", "Y", ""))
  )
  c_tab$lab[1:90] <- NA_real_
  sch <- rel_schema(
    tables = list(p_tab = p_tab, c_tab = c_tab),
    roles = list(p_tab = "entity", c_tab = "fact"),
    pk = list(p_tab = "pid", c_tab = "cid"),
    fks = list(rel_fk("c_tab", "pid", "p_tab", "pid"))
  )
  dp_lk <- dp_control(epsilon = 5, delta = 1e-5, mechanism = "gaussian",
                      max_rows_per_person = 2L, bins = 5L,
                      domain = "dp", na_handling = "bin", blank_as_na = TRUE)
  slk <- as.list(synth_linked(sch, privacy = dp_lk, seed = 17))
  expect_gt(sum(is.na(slk$p_tab$age)), 5L)
  expect_gt(sum(is.na(slk$c_tab$lab)), 10L)
  expect_gt(sum(is.na(slk$c_tab$grp)), 10L)
  expect_false("" %in% levels(slk$c_tab$grp))
})

test_that("diagnose()$missingness reports exact NA/blank rates, complete-case rates, and pattern_tvd", {
  real <- data.frame(
    x = c(1, 2, NA, NA, 5, 6),
    y = c("a", "", "  ", NA, "b", "c"),
    stringsAsFactors = FALSE
  )
  syn <- data.frame(
    x = c(1, 2, 3, NA, 5, 6),
    y = c("a", "", "b", NA, "b", "c"),
    stringsAsFactors = FALSE
  )
  d <- diagnose(real, syn)
  m <- d$missingness
  expect_equal(m$by_var$real_na_rate[m$by_var$variable == "x"], 2 / 6)
  expect_equal(m$by_var$syn_na_rate[m$by_var$variable == "x"], 1 / 6)
  expect_equal(m$by_var$abs_na_diff[m$by_var$variable == "x"], 1 / 6)
  expect_equal(m$by_var$real_blank_rate[m$by_var$variable == "y"], 2 / 6)
  expect_equal(m$by_var$syn_blank_rate[m$by_var$variable == "y"], 1 / 6)
  expect_equal(m$real_complete_rate, 4 / 6)
  expect_equal(m$syn_complete_rate, 5 / 6)
  expect_true(is.finite(m$pattern_tvd) && m$pattern_tvd > 0)
  expect_equal(m$mean_abs_na_diff, mean(m$by_var$abs_na_diff))
  expect_equal(m$max_abs_na_diff, max(m$by_var$abs_na_diff))
  expect_equal(m$mean_abs_blank_diff, mean(m$by_var$abs_blank_diff))
  expect_equal(m$max_abs_blank_diff, max(m$by_var$abs_blank_diff))
})

test_that("check_feasibility reports complete-case, pairwise overlap, MAR hint, DP clamp warning, and bin+1 SNR", {
  set.seed(6005)
  n <- 120L
  df <- data.frame(
    id = seq_len(n),
    g  = factor(rep(c("A", "B"), each = 60L)),
    a  = stats::rnorm(n),
    b  = stats::rnorm(n),
    s  = sample(c("ok", ""), n, replace = TRUE, prob = c(0.8, 0.2)),
    stringsAsFactors = FALSE
  )
  # Disjoint observation: a observed only in rows 1:60, b only in rows 61:120 -> 0 complete cases & 0 overlap
  df$a[61:120] <- NA_real_
  df$b[1:60] <- NA_real_

  f <- check_feasibility(df, ~ id)
  expect_true(any(grepl("blank", f$flags$issue, ignore.case = TRUE)))
  expect_true(any(grepl("complete-case", f$flags$issue, ignore.case = TRUE)))
  expect_true(any(grepl("overlap|disjoint", f$flags$issue, ignore.case = TRUE)))
  expect_equal(f$missingness_summary$n_complete, 0L)
  expect_equal(f$missingness_summary$min_pair_overlap, 0L)
  expect_true(length(f$missingness_summary$mar_vars) >= 1L)

  # Track B clamp warning with real NAs
  dp_clamp <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian",
                         bins = 8L, domain = "public", na_handling = "clamp")
  dp_bin <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian",
                       bins = 8L, domain = "public", na_handling = "bin")
  f_clamp <- check_feasibility(df[c("id", "g", "a")], ~ id, privacy = dp_clamp)
  expect_true(any(grepl("clamp", f_clamp$flags$issue, ignore.case = TRUE)))

  # Metadata mode: na_handling = "bin" increases effective bins by +1L -> higher n_min_units
  m_clamp <- check_feasibility(data = NULL, n_units = 200L, n_vars = 4L, privacy = dp_clamp)
  m_bin   <- check_feasibility(data = NULL, n_units = 200L, n_vars = 4L, privacy = dp_bin)
  expect_equal(m_bin$dp_details$effective_bins, 9L)
  expect_equal(m_clamp$dp_details$effective_bins, 8L)
  expect_gt(m_bin$dp_details$cells_per_query, m_clamp$dp_details$cells_per_query)
  expect_gt(m_bin$n_min_units, m_clamp$n_min_units)
})
