# Regression tests for the 3 bugs uncovered by the v0.3.0 open-source stress test.

test_that("1-class categorical/numeric targets and baseline-complete follow-up-NA indicators do not crash CART/forest/ctree", {
  skip_if_not_installed("rpart")
  set.seed(701)

  # 1) Constant 1-level factor and constant numeric
  df_const <- data.frame(
    id = 1:40,
    x = rnorm(40),
    const_fac = factor(rep("only", 40)),
    const_num = rep(42, 40)
  )
  for (mth in c("cart", "forest", "ctree")) {
    if (mth == "ctree" && !requireNamespace("partykit", quietly = TRUE)) next
    res <- synth(df_const, ~ id, method = mth, seed = 701)
    syn <- as.data.frame(res)
    expect_equal(nrow(syn), 40L)
    expect_true(all(as.character(syn$const_fac) == "only"))
    expect_true(all(syn$const_num == 42))
  }

  # 2) Longitudinal data where column is 100% observed at baseline (visit 1)
  #    and partially NA at follow-up visits (mirrors survival::pbcseq).
  df_long <- do.call(rbind, lapply(1:60, function(i) {
    nv <- 3L
    data.frame(
      id  = i,
      day = c(0L, 180L, 365L),
      age = rep(50 + i * 0.2, nv),
      lab = c(100 + rnorm(1, 0, 10),
              ifelse(i <= 15, NA_real_, 105 + rnorm(1, 0, 10)),
              ifelse(i <= 20, NA_real_, 110 + rnorm(1, 0, 10)))
    )
  }))
  for (cm in c("marginal", "conditional")) {
    r_long <- synth(df_long, ~ id / day, method = "cart",
                    tuning = synth_control(count_model = cm), seed = 702)
    syn_l <- as.data.frame(r_long)
    expect_gt(nrow(syn_l), 0L)
    expect_true(any(is.na(syn_l$lab)))
  }

  # 3) Rare binary target under proper = TRUE (bootstrap may draw 1 class)
  df_rare <- data.frame(
    id = 1:50,
    x  = rnorm(50),
    y  = factor(c("rare", rep("common", 49)))
  )
  for (s in 1:6) {
    r_rare <- synth(df_rare, ~ id, method = "cart",
                    tuning = synth_control(proper = TRUE), seed = s)
    expect_equal(nrow(as.data.frame(r_rare)), 50L)
  }
})

test_that("High-cardinality unordered categorical predictors do not hang CART or linked synthesis", {
  skip_if_not_installed("rpart")
  set.seed(703)

  # Standalone 142-level factor predicting 4-level class
  n <- 426L
  cats <- sprintf("cat_%03d", seq_len(142L))
  df_hc <- data.frame(
    id   = seq_len(n),
    grp  = rep(cats, length.out = n),
    xnum = rnorm(n),
    ycat = factor(sample(c("A", "B", "C", "D"), n, replace = TRUE))
  )
  setTimeLimit(elapsed = 8, transient = TRUE)
  on.exit(setTimeLimit(cpu = Inf, elapsed = Inf), add = TRUE)
  r_hc <- synth(df_hc, ~ id, method = "cart", seed = 703)
  syn_hc <- as.data.frame(r_hc)
  expect_equal(nrow(syn_hc), n)

  # Linked Snowflake + M:N Bridge with 142-level string column carried across joins
  dim_region <- data.frame(reg_id = 1:5, reg_name = paste0("R", 1:5), stringsAsFactors = FALSE)
  dim_entity <- data.frame(ent_id = 1:142, reg_id = rep(1:5, length.out = 142),
                           ent_label = cats, stringsAsFactors = FALSE)
  fact_obs <- data.frame(
    obs_id = 1:284,
    ent_id = rep(1:142, each = 2L),
    tier   = factor(sample(c("T1", "T2", "T3", "T4"), 284, replace = TRUE)),
    val    = rnorm(284)
  )
  dim_tag <- data.frame(tag_id = c("X", "Y", "Z"), wt = 1:3, stringsAsFactors = FALSE)
  bridge <- do.call(rbind, lapply(1:142, function(e) {
    data.frame(ent_id = e, tag_id = sample(dim_tag$tag_id, 2L), stringsAsFactors = FALSE)
  }))
  tabs <- list(dim_region = dim_region, dim_entity = dim_entity, fact_obs = fact_obs,
               dim_tag = dim_tag, bridge = bridge)
  sch <- rel_schema(
    tables = tabs,
    roles = list(dim_region = "lookup", dim_tag = "lookup", dim_entity = "entity",
                 fact_obs = "fact", bridge = "bridge"),
    pk = list(dim_region = "reg_id", dim_tag = "tag_id", dim_entity = "ent_id",
              fact_obs = "obs_id", bridge = c("ent_id", "tag_id")),
    fks = list(
      rel_fk("dim_entity", "reg_id", "dim_region", "reg_id"),
      rel_fk("fact_obs",   "ent_id", "dim_entity", "ent_id", driver = TRUE),
      rel_fk("bridge",     "ent_id", "dim_entity", "ent_id", driver = TRUE),
      rel_fk("bridge",     "tag_id", "dim_tag",    "tag_id")
    )
  )
  r_lnk <- synth_linked(tabs, schema = sch, seed = 704)
  expect_true(attr(check_linkage(r_lnk, verbose = FALSE), "ok"))
})

test_that("diagnose() stacks regenerated factor unit IDs cleanly without warnings", {
  skip_if_not_installed("rpart")
  set.seed(705)
  df <- data.frame(
    unit  = factor(rep(paste0("site_", seq_len(25)), each = 4L)),
    visit = rep(1:4, times = 25L),
    val   = rnorm(100, 10, 2),
    grp   = factor(sample(c("A", "B"), 100, replace = TRUE))
  )
  res <- synth(df, ~ unit / visit, method = "cart", seed = 705)
  d <- expect_no_warning(diagnose(df, res))
  expect_s3_class(d, "flexsynth_diagnostics")
})
