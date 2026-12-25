# ==============================================================================
# R/feasibility.R
# Pre-synthesis sample-size, sparsity, relational active-parent, and Track B DP
# signal-to-noise (SNR) feasibility scanner with concrete row-count advice and
# anti-upsampling safeguards. Base-R Imports only.
# ==============================================================================

.feas_worst_verdict <- function(vs) {
  vs <- as.character(vs[!is.na(vs) & nzchar(vs)])
  if (!length(vs)) return("FEASIBLE")
  if ("INFEASIBLE" %in% vs) return("INFEASIBLE")
  if ("MARGINAL" %in% vs) return("MARGINAL")
  "FEASIBLE"
}

.feas_dp_metrics <- function(n_units, n_vars, privacy, target_snr = 3.0,
                             longitudinal = FALSE) {
  d_var <- max(1L, as.integer(n_vars))
  bins <- as.integer(privacy$bins %||% 8L)
  cap <- as.numeric(if (is.null(privacy$max_rows_per_person)) {
    1
  } else if (is.list(privacy$max_rows_per_person) || length(privacy$max_rows_per_person) > 1L) {
    max(unlist(privacy$max_rows_per_person))
  } else {
    privacy$max_rows_per_person
  })
  if (!is.finite(cap) || cap < 1) cap <- 1

  dom_mode <- privacy$domain %||% "dp"
  dom_frac <- if (identical(dom_mode, "dp")) {
    as.numeric(privacy$domain_frac %||% 0.1)
  } else {
    0
  }
  budget_frac <- max(0.05, min(1.0, 1.0 - dom_frac))

  dep <- privacy$dependence %||% "tree"
  if (isTRUE(longitudinal)) {
    # Length histogram + initial-state marginals + per-variable transitions
    n_marg <- 1L + d_var + d_var
    order_d <- 2L
    sum_sq <- 1 + d_var + d_var * max(1, (cap - 1))^2
    total_l1 <- 1 + d_var + d_var * max(1, (cap - 1))
    calib <- dp_make_noise(privacy, total_l1 = total_l1, sum_sq = sum_sq,
                           budget_frac = budget_frac)
  } else if (identical(dep, "independent") || d_var == 1L) {
    n_marg <- d_var
    order_d <- 1L
    calib <- dp_calibrate(privacy, n_marginals = n_marg, cap = cap,
                          budget_frac = budget_frac)
  } else {
    deg <- as.integer(privacy$degree %||% 1L)
    order_d <- min(d_var, deg + 1L)
    # Pairwise Chow-Liu tree scan (with optional structure_frac note)
    n_marg <- d_var + as.integer(choose(d_var, 2L))
    calib <- dp_calibrate(privacy, n_marginals = n_marg, cap = cap,
                          budget_frac = budget_frac)
  }

  sigma_cell <- if (identical(calib$mechanism, "laplace")) {
    sqrt(2) * calib$scale
  } else {
    calib$sigma
  }
  nh <- privacy$na_handling %||% "clamp"
  eff_bins <- if (identical(nh, "bin")) bins + 1L else bins
  cells <- as.numeric(eff_bins)^order_d
  expected_snr <- (as.numeric(n_units) / cells) / sigma_cell
  n_min <- as.integer(ceiling(target_snr * cells * sigma_cell))

  verdict <- if (expected_snr < 1.0) {
    "INFEASIBLE"
  } else if (expected_snr < target_snr) {
    "MARGINAL"
  } else {
    "FEASIBLE"
  }

  list(
    mechanism = calib$mechanism,
    epsilon = privacy$epsilon,
    delta = privacy$delta,
    dependence = if (isTRUE(longitudinal)) "markov" else dep,
    domain = dom_mode,
    domain_frac = dom_frac,
    bins = bins,
    na_handling = nh,
    effective_bins = eff_bins,
    cap = cap,
    n_marginals = n_marg,
    order_d = order_d,
    cells_per_query = cells,
    sigma_cell = sigma_cell,
    expected_snr = expected_snr,
    target_snr = target_snr,
    n_min_units = n_min,
    verdict = verdict
  )
}

.feas_dp_mitigations <- function(n_units, n_vars, privacy, target_snr, longitudinal) {
  rows <- list()
  cur <- .feas_dp_metrics(n_units, n_vars, privacy, target_snr, longitudinal)
  add_opt <- function(action, mod_dp) {
    alt <- .feas_dp_metrics(n_units, n_vars, mod_dp, target_snr, longitudinal)
    rows[[length(rows) + 1L]] <<- data.frame(
      action = action,
      expected_snr = round(alt$expected_snr, 3),
      n_min_units = alt$n_min_units,
      verdict = alt$verdict,
      stringsAsFactors = FALSE
    )
  }

  if (cur$bins > 4L) {
    p2 <- privacy; p2$bins <- 4L
    add_opt("Reduce bins to 4 (coarser discretization)", p2)
  }
  if (!isTRUE(longitudinal) && identical(privacy$dependence %||% "tree", "tree")) {
    p2 <- privacy; p2$dependence <- "independent"
    add_opt("Switch dependence = 'independent' (1-way marginals only)", p2)
  }
  if (!isTRUE(longitudinal) && identical(privacy$dependence %||% "tree", "tree") && cur$bins > 4L) {
    p2 <- privacy; p2$dependence <- "independent"; p2$bins <- 4L
    add_opt("Combine bins = 4 + dependence = 'independent'", p2)
  }
  if (identical(privacy$domain %||% "dp", "dp")) {
    p2 <- privacy; p2$domain <- "public"; p2$domain_frac <- 0
    add_opt("Provide public domain bounds (domain = 'public', saves domain_frac)", p2)
  }
  if (cur$cap > 1 && !isTRUE(longitudinal)) {
    p2 <- privacy; p2$max_rows_per_person <- 1L
    add_opt("Tighten max_rows_per_person to 1", p2)
  }
  if (is.finite(privacy$epsilon) && privacy$epsilon < 3.0) {
    p2 <- privacy; p2$epsilon <- min(5.0, privacy$epsilon * 2.0)
    add_opt(sprintf("Increase epsilon to %.2g (if governance allows)", p2$epsilon), p2)
  }
  if (cur$n_min_units > n_units) {
    rows[[length(rows) + 1L]] <- data.frame(
      action = sprintf("Collect +%d real unique units (reach n = %d)",
                       cur$n_min_units - as.integer(n_units), cur$n_min_units),
      expected_snr = round(target_snr, 3),
      n_min_units = cur$n_min_units,
      verdict = "FEASIBLE",
      stringsAsFactors = FALSE
    )
  }
  if (!length(rows)) {
    return(data.frame(action = character(0), expected_snr = numeric(0),
                      n_min_units = integer(0), verdict = character(0),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

.feas_scan_missingness <- function(df, cols, table_name = "data") {
  n <- nrow(df)
  flags <- list()
  add_flag <- function(severity, issue, detail) {
    flags[[length(flags) + 1L]] <<- data.frame(
      table = table_name, severity = severity, issue = issue, detail = detail,
      stringsAsFactors = FALSE
    )
  }

  if (!length(cols) || !n) {
    return(list(
      summary = list(
        table = table_name,
        by_var = data.frame(variable = character(0), n_na = integer(0),
                            na_rate = numeric(0), n_blank = integer(0),
                            blank_rate = numeric(0), stringsAsFactors = FALSE),
        n_complete = as.integer(n),
        complete_case_rate = NA_real_,
        min_pair_overlap = as.integer(n),
        mar_vars = character(0),
        mar_predictors = stats::setNames(numeric(0), character(0)),
        has_any_na = FALSE,
        has_any_blank = FALSE
      ),
      flags = data.frame(table = character(0), severity = character(0),
                         issue = character(0), detail = character(0),
                         stringsAsFactors = FALSE)
    ))
  }

  rows <- lapply(cols, function(cn) {
    v <- df[[cn]]
    n_na <- if (is_surv(v)) as.integer(sum(surv_is_na(v))) else as.integer(sum(is.na(v)))
    n_bl <- if (is.character(v) || is.factor(v)) as.integer(sum(is_blank_string(v))) else 0L
    data.frame(
      variable   = cn,
      n_na       = n_na,
      na_rate    = n_na / n,
      n_blank    = n_bl,
      blank_rate = n_bl / n,
      stringsAsFactors = FALSE
    )
  })
  by_var <- do.call(rbind, rows)

  has_any_na <- any(by_var$n_na > 0L)
  has_any_blank <- any(by_var$n_blank > 0L)

  if (has_any_blank) {
    bl_cols <- by_var$variable[by_var$n_blank > 0L]
    for (cn in bl_cols) {
      rr <- by_var[by_var$variable == cn, , drop = FALSE]
      add_flag("MARGINAL", "Blank/whitespace strings detected",
               sprintf("Column '%s' has %d (%.1f%%) empty/whitespace string(s); pass blank_as_na = TRUE to treat as NA.",
                       cn, rr$n_blank[1L], 100 * rr$blank_rate[1L]))
    }
  }

  n_complete <- as.integer(sum(stats::complete.cases(df[cols])))
  cc_rate <- n_complete / n
  if (has_any_na && (n_complete < 30L || cc_rate < 0.25)) {
    add_flag("MARGINAL", "Low complete-case count",
             sprintf("Only %d/%d rows (%.1f%%) are complete across modelled columns.",
                     n_complete, n, 100 * cc_rate))
  }

  na_cols <- by_var$variable[by_var$n_na > 0L]
  min_ov <- as.integer(n)
  sparse_pairs <- character(0)
  if (length(na_cols) && length(cols) >= 2L) {
    obs_mat <- lapply(cols, function(cn) {
      v <- df[[cn]]
      if (is_surv(v)) !surv_is_na(v) else !is.na(v)
    })
    names(obs_mat) <- cols
    cand_other <- if (length(cols) > 40L) unique(c(na_cols, cols[seq_len(20L)])) else cols
    seen <- new.env(parent = emptyenv())
    for (a in na_cols) {
      for (b in cand_other) {
        if (identical(a, b)) next
        key <- paste(sort(c(a, b)), collapse = "\r")
        if (exists(key, envir = seen, inherits = FALSE)) next
        assign(key, TRUE, envir = seen)
        ov <- as.integer(sum(obs_mat[[a]] & obs_mat[[b]]))
        if (ov < min_ov) min_ov <- ov
        if (ov < 5L) sparse_pairs <- c(sparse_pairs, sprintf("%s & %s (%d)", a, b, ov))
      }
    }
  }
  if (length(sparse_pairs)) {
    shown <- utils::head(sparse_pairs, 3L)
    add_flag("MARGINAL", "Sparse/disjoint pairwise observation overlap",
             sprintf("Column pair(s) with <5 jointly observed rows: %s.",
                     paste(shown, collapse = ", ")))
  }

  mar_vars <- character(0)
  mar_scores <- numeric(0)
  if (length(na_cols) && length(cols) >= 2L) {
    for (v in na_cols) {
      rr <- by_var[by_var$variable == v, , drop = FALSE]
      n_na_v <- rr$n_na[1L]
      if (n_na_v < 5L || (n - n_na_v) < 5L) next
      ind <- is.na(df[[v]])
      ind_num <- as.numeric(ind)
      ind_fac <- factor(ind)
      best_a <- 0
      for (u in setdiff(cols, v)) {
        uv <- df[[u]]
        sc <- if (is_ordered_continuous(uv)) {
          un <- if (is_temporal(uv)) temporal_to_numeric(uv) else as.numeric(uv)
          ok <- is.finite(un)
          if (sum(ok) >= 10L && stats::sd(un[ok]) > 0 && stats::sd(ind_num[ok]) > 0) {
            abs(suppressWarnings(stats::cor(ind_num[ok], un[ok])))
          } else NA_real_
        } else if (is.factor(uv) || is.character(uv) || is.logical(uv)) {
          cramers_v(ind_fac, uv)
        } else NA_real_
        if (is.finite(sc) && sc > best_a) best_a <- sc
      }
      if (best_a >= 0.25) {
        mar_vars <- c(mar_vars, v)
        mar_scores <- c(mar_scores, best_a)
      }
    }
    if (length(mar_vars)) names(mar_scores) <- mar_vars
  }

  flags_df <- if (length(flags)) do.call(rbind, flags) else {
    data.frame(table = character(0), severity = character(0),
               issue = character(0), detail = character(0),
               stringsAsFactors = FALSE)
  }

  list(
    summary = list(
      table = table_name,
      by_var = by_var,
      n_complete = n_complete,
      complete_case_rate = cc_rate,
      min_pair_overlap = min_ov,
      mar_vars = mar_vars,
      mar_predictors = mar_scores,
      has_any_na = has_any_na,
      has_any_blank = has_any_blank
    ),
    flags = flags_df
  )
}

.feas_scan_table_cols <- function(df, cols, table_name = "data") {
  flags <- list()
  add_flag <- function(severity, issue, detail) {
    flags[[length(flags) + 1L]] <<- data.frame(
      table = table_name, severity = severity, issue = issue, detail = detail,
      stringsAsFactors = FALSE
    )
  }
  n <- nrow(df)
  for (cn in cols) {
    v <- df[[cn]]
    if (is_surv(v)) {
      na_s <- surv_is_na(v)
      na_rate <- mean(na_s)
      if (na_rate > 0.30) {
        add_flag("MARGINAL", "High missingness rate",
                 sprintf("Column '%s' has %.1f%% NA values (>30%%).", cn, 100 * na_rate))
      }
      if (any(!na_s)) {
        m <- unclass(v)[!na_s, , drop = FALSE]
        st_v <- m[, ncol(m)]
        n_ev <- sum(!is.na(st_v) & st_v > 0)
        if (n_ev < 10L) {
          add_flag("MARGINAL", "Low survival event count (<10 events)",
                   sprintf("Surv column '%s' has only %d observed event(s) (recommended >=10).",
                           cn, as.integer(n_ev)))
        }
      }
      next
    }
    na_rate <- mean(is.na(v))
    if (na_rate > 0.30) {
      add_flag("MARGINAL", "High missingness rate",
               sprintf("Column '%s' has %.1f%% NA values (>30%%).", cn, 100 * na_rate))
    }
    ok <- v[!is.na(v)]
    if (!length(ok)) next
    if (is.factor(ok) || is.character(ok)) {
      tab <- table(as.character(ok))
      k_lv <- length(tab)
      if (k_lv > 20L && k_lv > 0.15 * length(ok)) {
        add_flag("MARGINAL", "High categorical cardinality",
                 sprintf("Column '%s' has %d observed levels for %d non-NA rows.",
                         cn, k_lv, length(ok)))
      }
      if (any(tab < 5L)) {
        n_rare <- sum(tab < 5L)
        add_flag("MARGINAL", "Rare category cells (<5 rows)",
                 sprintf("Column '%s' has %d rare level(s) with <5 observations.", cn, n_rare))
      }
    }
  }
  if (!length(flags)) {
    return(data.frame(table = character(0), severity = character(0),
                      issue = character(0), detail = character(0),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, flags)
}

.feas_check_single_table <- function(df, structure, min_unit_per_var,
                                     min_multi_visit = 50L, table_name = "data") {
  st <- if (!is.null(structure)) {
    parse_structure(structure, df)
  } else {
    list(id = character(0), vars = character(0), nested = character(0))
  }
  is_longi <- length(st$nested) > 0L
  n_rows <- nrow(df)
  n_units <- if (length(st$id)) {
    length(unique(key_string(df, st$id)))
  } else {
    n_rows
  }
  model_cols <- setdiff(names(df), st$vars)
  n_vars <- length(model_cols)
  n_per_var <- if (n_vars > 0L) n_units / n_vars else Inf

  n_multi <- NA_integer_
  if (is_longi && length(st$id)) {
    uk <- key_string(df, st$id)
    ct <- table(uk)
    n_multi <- as.integer(sum(ct >= 2L))
  }

  flags <- .feas_scan_table_cols(df, model_cols, table_name = table_name)
  ms_res <- .feas_scan_missingness(df, model_cols, table_name = table_name)
  if (nrow(ms_res$flags) > 0L) flags <- rbind(flags, ms_res$flags)
  v_parts <- character(0)

  n_min <- max(100L, as.integer(ceiling(min_unit_per_var * max(1L, n_vars))))
  if (is_longi) n_min <- max(n_min, as.integer(min_multi_visit))

  if (n_units < 30L || (n_vars > 0L && n_per_var < 5)) {
    v_parts <- c(v_parts, "INFEASIBLE")
    flags <- rbind(flags, data.frame(
      table = table_name, severity = "INFEASIBLE",
      issue = "Severely insufficient unique units / events-per-variable",
      detail = sprintf("n_units=%d, n_vars=%d (n/p=%.1f). High memorization and correlation-collapse risk.",
                       n_units, n_vars, n_per_var),
      stringsAsFactors = FALSE
    ))
  } else if (n_units < 100L || (n_vars > 0L && n_per_var < min_unit_per_var)) {
    v_parts <- c(v_parts, "MARGINAL")
    flags <- rbind(flags, data.frame(
      table = table_name, severity = "MARGINAL",
      issue = "Moderate sample-size / events-per-variable deficit",
      detail = sprintf("n_units=%d, n_vars=%d (n/p=%.1f; recommended >=100 units and n/p>=%.0f).",
                       n_units, n_vars, n_per_var, min_unit_per_var),
      stringsAsFactors = FALSE
    ))
  }

  if (is_longi) {
    if (n_multi < 20L) {
      v_parts <- c(v_parts, "INFEASIBLE")
      flags <- rbind(flags, data.frame(
        table = table_name, severity = "INFEASIBLE",
        issue = "Too few multi-visit units for longitudinal Markov synthesis",
        detail = sprintf("Only %d unit(s) have >=2 visits (recommended >=%d).", n_multi, min_multi_visit),
        stringsAsFactors = FALSE
      ))
    } else if (n_multi < min_multi_visit) {
      v_parts <- c(v_parts, "MARGINAL")
      flags <- rbind(flags, data.frame(
        table = table_name, severity = "MARGINAL",
        issue = "Limited multi-visit units for lag-1 transitions",
        detail = sprintf("%d unit(s) have >=2 visits (recommended >=%d).", n_multi, min_multi_visit),
        stringsAsFactors = FALSE
      ))
    }
  }

  if (nrow(flags) > 0L) v_parts <- c(v_parts, flags$severity)
  verdict <- .feas_worst_verdict(v_parts)

  list(
    verdict = verdict,
    is_longi = is_longi,
    n_rows = n_rows,
    n_units = n_units,
    n_vars = n_vars,
    n_per_var = n_per_var,
    n_multi_visit = n_multi,
    n_min_units = n_min,
    additional_real_units = max(0L, n_min - as.integer(n_units)),
    flags = flags,
    missingness_summary = ms_res$summary
  )
}

.feas_tracka_mitigations <- function(n_units, n_min, n_vars, is_longi) {
  rows <- list()
  if (n_units < n_min) {
    rows[[length(rows) + 1L]] <- data.frame(
      action = sprintf("Collect +%d real unique units (reach n = %d)", n_min - as.integer(n_units), n_min),
      effect = "Resolves sample-size deficit and lowers memorization risk",
      stringsAsFactors = FALSE
    )
  }
  rows[[length(rows) + 1L]] <- data.frame(
    action = "Use lower-variance parametric methods (norm / logreg / polyreg) or smoothing = 'density'",
    effect = "Reduces overfitting and boosts DCR ratio on small cohorts",
    stringsAsFactors = FALSE
  )
  if (n_vars > 4L) {
    rows[[length(rows) + 1L]] <- data.frame(
      action = "Drop low-value or high-cardinality quasi-identifier columns",
      effect = "Improves n/p ratio and reduces rare-cell memorization",
      stringsAsFactors = FALSE
    )
  }
  if (is_longi) {
    rows[[length(rows) + 1L]] <- data.frame(
      action = "Collapse repeated visits or pool cohorts before lag-1 Markov synthesis",
      effect = "Prevents trajectory fingerprinting with few multi-visit units",
      stringsAsFactors = FALSE
    )
  }
  rows[[length(rows) + 1L]] <- data.frame(
    action = "If collecting more real data is impossible, release aggregate tables with small-cell suppression",
    effect = "Avoids record-level disclosure risk entirely",
    stringsAsFactors = FALSE
  )
  do.call(rbind, rows)
}

#' Pre-synthesis feasibility and sample-size advisor
#'
#' Diagnoses whether a proposed synthesis run is statistically and structurally
#' feasible *before* calling [synth()] or [synth_linked()], returning a
#' traffic-light verdict (`"FEASIBLE"`, `"MARGINAL"`, or `"INFEASIBLE"`),
#' estimated minimum unique real units (`n_min_units`), relational active-parent
#' checks, Track B closed-form differential-privacy SNR calculations, concrete
#' in-place mitigations, and an explicit anti-upsampling warning.
#'
#' For Track B (`privacy = dp_control(...)`), passing `data = NULL` with public
#' metadata (`n_units`, `n_vars`) computes exact noise scale and SNR with **zero
#' access to real records**, avoiding data-dependent budget leakage.
#'
#' @param data A `data.frame`, a [rel_schema()] object, or `NULL` when running
#'   Track B DP in zero-data public metadata mode.
#' @param structure Optional one-sided formula for single-table checks (e.g.
#'   `~ id` or `~ id / visit`).
#' @param privacy `NULL` for Track A, or a [dp_control()] object for Track B.
#' @param n_units Optional positive integer unique privacy-unit count (required
#'   when `data = NULL`).
#' @param n_vars Optional positive integer count of modelled columns (required
#'   when `data = NULL`).
#' @param target_snr Numeric target per-cell signal-to-noise ratio for Track B
#'   DP feasibility (default `3.0`, calibrated against pairwise tree fidelity).
#' @param min_unit_per_var Numeric target ratio of unique units per modelled
#'   variable for Track A (default `15`).
#' @param min_active_parents Integer target active parents per non-lookup FK
#'   edge in relational schemas (default `50L`).
#' @param min_multi_visit Integer target units with `>= 2` visits for
#'   longitudinal tables (default `50L`).
#'
#' @return An S3 object of class `"flexsynth_feasibility"` containing `verdict`,
#'   `track`, `mode`, `metadata_only`, `n_units`, `n_rows`, `n_vars`,
#'   `n_multi_visit`, `n_min_units`, `additional_real_units`, `dp_details`,
#'   `tables`, `edges`, `flags`, `mitigations`, and `anti_upsampling_note`.
#' @export
#' @examples
#' df <- data.frame(id = 1:30, age = rnorm(30, 55, 10), sbp = rnorm(30, 130, 15))
#' check_feasibility(df, ~ id)
#'
#' dp <- dp_control(epsilon = 1, delta = 1e-5, mechanism = "gaussian", bins = 8,
#'                  domain = "public")
#' check_feasibility(data = NULL, n_units = 80, n_vars = 4, privacy = dp)
check_feasibility <- function(data = NULL,
                              structure = NULL,
                              privacy = NULL,
                              n_units = NULL,
                              n_vars = NULL,
                              target_snr = 3.0,
                              min_unit_per_var = 15,
                              min_active_parents = 50L,
                              min_multi_visit = 50L) {
  validate_privacy(privacy)
  if (!is.numeric(target_snr) || length(target_snr) != 1L || !is.finite(target_snr) || target_snr <= 0) {
    stop("`target_snr` must be a single positive number.", call. = FALSE)
  }
  min_active_parents <- as.integer(min_active_parents)
  min_multi_visit <- as.integer(min_multi_visit)
  track <- if (is.null(privacy)) "A" else "B"

  anti_msg <- paste0(
    "Do NOT increase row counts via synthetic upsampling (e.g. synth_control(k > n)) ",
    "or row duplication: upsampling adds zero statistical information, worsens Track A ",
    "memorization/disclosure risk, and duplicating input rows invalidates Track B DP guarantees. ",
    "Increase real unique entities/units, or apply the in-place mitigations below."
  )

  # Mode 1: Zero-data public metadata mode (Track B DP only)
  if (is.null(data)) {
    if (is.null(privacy)) {
      stop("`data` may be NULL only when `privacy = dp_control(...)` is supplied (metadata mode).",
           call. = FALSE)
    }
    if (is.null(n_units) || is.null(n_vars) || n_units < 1 || n_vars < 1) {
      stop("In metadata mode (`data = NULL`), supply positive `n_units` and `n_vars`.",
           call. = FALSE)
    }
    n_u <- as.integer(n_units)
    n_v <- as.integer(n_vars)
    is_longi <- !is.null(structure) && grepl("/", paste(deparse(structure), collapse = " "))
    dp_det <- .feas_dp_metrics(n_u, n_v, privacy, target_snr = target_snr, longitudinal = is_longi)
    flags <- data.frame(table = character(0), severity = character(0),
                        issue = character(0), detail = character(0),
                        stringsAsFactors = FALSE)
    if (!identical(dp_det$verdict, "FEASIBLE")) {
      flags <- data.frame(
        table = "metadata",
        severity = dp_det$verdict,
        issue = "Low Track B DP cell signal-to-noise ratio",
        detail = sprintf("Expected SNR=%.2f (target >=%.2f; sigma_cell=%.2f, cells=%.0f).",
                         dp_det$expected_snr, target_snr, dp_det$sigma_cell, dp_det$cells_per_query),
        stringsAsFactors = FALSE
      )
    }
    mit <- .feas_dp_mitigations(n_u, n_v, privacy, target_snr, is_longi)
    return(structure(
      list(
        verdict = dp_det$verdict,
        track = "B",
        mode = if (is_longi) "longitudinal_dp_metadata" else "flat_dp_metadata",
        metadata_only = TRUE,
        n_units = n_u,
        n_rows = n_u,
        n_vars = n_v,
        n_multi_visit = NA_integer_,
        n_min_units = dp_det$n_min_units,
        additional_real_units = max(0L, dp_det$n_min_units - n_u),
        dp_details = dp_det,
        tables = NULL,
        edges = NULL,
        flags = flags,
        mitigations = mit,
        missingness_summary = NULL,
        anti_upsampling_note = if (identical(dp_det$verdict, "FEASIBLE")) "" else anti_msg
      ),
      class = "flexsynth_feasibility"
    ))
  }

  # Mode 2: Relational schema audit (rel_schema)
  if (inherits(data, "rel_schema")) {
    sch <- data
    t_names <- names(sch$tables)
    tbl_rows <- list()
    all_flags <- list()
    ms_list <- list()
    dp_det <- NULL

    if (!is.null(privacy) && identical(sch$sibling_bridge, "sequential")) {
      all_flags[[length(all_flags) + 1L]] <- data.frame(
        table = "(schema)", severity = "INFEASIBLE",
        issue = "Track B DP incompatible with sibling_bridge = 'sequential'",
        detail = "Set sibling_bridge = 'none' (or use synth_linked_auto()) when supplying `privacy`.",
        stringsAsFactors = FALSE
      )
    }

    for (tn in t_names) {
      role <- sch$roles[[tn]] %||% "entity"
      if (identical(role, "lookup")) next
      df_t <- sch$tables[[tn]]
      pk_t <- sch$pk[[tn]] %||% sch$keys[[tn]]
      st_t <- stats::as.formula(paste("~", paste(pk_t, collapse = " / ")))
      res_t <- .feas_check_single_table(df_t, st_t, min_unit_per_var, min_multi_visit, table_name = tn)
      if (nrow(res_t$flags) > 0L) all_flags[[length(all_flags) + 1L]] <- res_t$flags
      ms_list[[tn]] <- res_t$missingness_summary
      if (!is.null(privacy) && identical(privacy$na_handling %||% "clamp", "clamp") &&
          isTRUE(res_t$missingness_summary$has_any_na)) {
        all_flags[[length(all_flags) + 1L]] <- data.frame(
          table = tn, severity = "MARGINAL",
          issue = "Track B DP na_handling = 'clamp' with NA values",
          detail = "Real NAs will be clamped into lower/first bins; set na_handling = 'bin' to preserve missingness privately.",
          stringsAsFactors = FALSE
        )
      }
      tbl_rows[[length(tbl_rows) + 1L]] <- data.frame(
        table = tn, role = role, n_rows = res_t$n_rows, n_units = res_t$n_units,
        n_vars = res_t$n_vars, n_min_units = res_t$n_min_units,
        additional_real_units = res_t$additional_real_units,
        verdict = res_t$verdict, stringsAsFactors = FALSE
      )
    }
    tbl_df <- if (length(tbl_rows)) do.call(rbind, tbl_rows) else data.frame()

    edge_rows <- list()
    for (fk in sch$fks) {
      p_role <- sch$roles[[fk$parent]] %||% "entity"
      if (identical(p_role, "lookup")) next
      p_keys <- key_string(sch$tables[[fk$parent]], fk$pk)
      c_keys <- key_string(sch$tables[[fk$child]], fk$fk)
      deg <- tabulate(match(c_keys, p_keys), nbins = length(p_keys))
      n_p <- length(p_keys)
      n_act <- sum(deg > 0L)
      z_infl <- 1.0 - n_act / max(1L, n_p)
      e_ver <- if (n_act < 20L) {
        "INFEASIBLE"
      } else if (n_act < min_active_parents) {
        "MARGINAL"
      } else {
        "FEASIBLE"
      }
      if (!identical(e_ver, "FEASIBLE")) {
        all_flags[[length(all_flags) + 1L]] <- data.frame(
          table = fk$child, severity = e_ver,
          issue = sprintf("Sparse FK edge %s -> %s", fk$child, fk$parent),
          detail = sprintf("%d/%d active parents (%.1f%% zero-child; recommended >=%d active parents).",
                           n_act, n_p, 100 * z_infl, min_active_parents),
          stringsAsFactors = FALSE
        )
      }
      edge_rows[[length(edge_rows) + 1L]] <- data.frame(
        parent = fk$parent, child = fk$child,
        n_parents = n_p, n_active_parents = n_act,
        zero_inflation = round(z_infl, 3),
        min_active_target = min_active_parents,
        verdict = e_ver, stringsAsFactors = FALSE
      )
    }
    edge_df <- if (length(edge_rows)) do.call(rbind, edge_rows) else data.frame()
    flags_df <- if (length(all_flags)) do.call(rbind, all_flags) else {
      data.frame(table = character(0), severity = character(0),
                 issue = character(0), detail = character(0), stringsAsFactors = FALSE)
    }

    if (!is.null(privacy) && nrow(tbl_df) > 0L) {
      root_nm <- sch$privacy_root %||% tbl_df$table[1L]
      r_row <- tbl_df[tbl_df$table == root_nm, , drop = FALSE]
      if (nrow(r_row) == 0L) r_row <- tbl_df[1L, , drop = FALSE]
      dp_det <- .feas_dp_metrics(r_row$n_units[1L], max(1L, r_row$n_vars[1L]),
                                 privacy, target_snr = target_snr, longitudinal = FALSE)
      flags_df <- rbind(flags_df, data.frame(
        table = root_nm, severity = dp_det$verdict,
        issue = "Custodian-only DP check (real data inspected)",
        detail = sprintf("Prefer check_feasibility(data = NULL, n_units = ..., n_vars = ..., privacy = ...) for public planning. Root SNR=%.2f.",
                         dp_det$expected_snr),
        stringsAsFactors = FALSE
      ))
    }

    all_v <- c(if (nrow(tbl_df)) tbl_df$verdict else character(0),
               if (nrow(edge_df)) edge_df$verdict else character(0),
               if (nrow(flags_df)) flags_df$severity else character(0))
    verdict <- .feas_worst_verdict(all_v)
    n_u_tot <- if (nrow(tbl_df)) min(tbl_df$n_units) else 0L
    n_r_tot <- if (nrow(tbl_df)) sum(tbl_df$n_rows) else 0L
    n_min_tot <- if (nrow(tbl_df)) max(tbl_df$n_min_units) else 100L
    if (!is.null(dp_det)) n_min_tot <- max(n_min_tot, dp_det$n_min_units)

    mit <- if (!is.null(privacy) && !is.null(dp_det)) {
      .feas_dp_mitigations(n_u_tot, max(1L, tbl_df$n_vars[1L]), privacy, target_snr, FALSE)
    } else {
      .feas_tracka_mitigations(n_u_tot, n_min_tot, max(tbl_df$n_vars), FALSE)
    }

    return(structure(
      list(
        verdict = verdict,
        track = track,
        mode = "relational",
        metadata_only = FALSE,
        n_units = as.integer(n_u_tot),
        n_rows = as.integer(n_r_tot),
        n_vars = if (nrow(tbl_df)) as.integer(sum(tbl_df$n_vars)) else 0L,
        n_multi_visit = NA_integer_,
        n_min_units = as.integer(n_min_tot),
        additional_real_units = max(0L, as.integer(n_min_tot) - as.integer(n_u_tot)),
        dp_details = dp_det,
        tables = tbl_df,
        edges = edge_df,
        flags = flags_df,
        mitigations = mit,
        missingness_summary = ms_list,
        anti_upsampling_note = if (identical(verdict, "FEASIBLE")) "" else anti_msg
      ),
      class = "flexsynth_feasibility"
    ))
  }

  # Mode 3: Single data.frame (flat or longitudinal, Track A or Track B)
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame, a rel_schema object, or NULL (Track B metadata mode).",
         call. = FALSE)
  }
  res <- .feas_check_single_table(data, structure, min_unit_per_var, min_multi_visit, table_name = "data")
  flags_df <- res$flags
  dp_det <- NULL
  verdict <- res$verdict
  n_min_out <- res$n_min_units

  if (!is.null(privacy)) {
    dp_det <- .feas_dp_metrics(res$n_units, max(1L, res$n_vars), privacy,
                               target_snr = target_snr, longitudinal = res$is_longi)
    n_min_out <- max(n_min_out, dp_det$n_min_units)
    flags_df <- rbind(flags_df, data.frame(
      table = "data", severity = dp_det$verdict,
      issue = "Custodian-only DP scan (real data inspected)",
      detail = sprintf("Expected SNR=%.2f (target >=%.2f). Use data = NULL with public metadata to avoid data-dependent tuning.",
                       dp_det$expected_snr, target_snr),
      stringsAsFactors = FALSE
    ))
    if (identical(privacy$na_handling %||% "clamp", "clamp") &&
        isTRUE(res$missingness_summary$has_any_na)) {
      flags_df <- rbind(flags_df, data.frame(
        table = "data", severity = "MARGINAL",
        issue = "Track B DP na_handling = 'clamp' with NA values",
        detail = "Real NAs will be clamped into lower/first bins; set na_handling = 'bin' to preserve missingness privately.",
        stringsAsFactors = FALSE
      ))
    }
    verdict <- .feas_worst_verdict(c(verdict, dp_det$verdict, flags_df$severity))
    mit <- .feas_dp_mitigations(res$n_units, max(1L, res$n_vars), privacy, target_snr, res$is_longi)
  } else {
    mit <- .feas_tracka_mitigations(res$n_units, n_min_out, res$n_vars, res$is_longi)
  }

  structure(
    list(
      verdict = verdict,
      track = track,
      mode = if (res$is_longi) "longitudinal" else "flat",
      metadata_only = FALSE,
      n_units = as.integer(res$n_units),
      n_rows = as.integer(res$n_rows),
      n_vars = as.integer(res$n_vars),
      n_multi_visit = res$n_multi_visit,
      n_min_units = as.integer(n_min_out),
      additional_real_units = max(0L, as.integer(n_min_out) - as.integer(res$n_units)),
      dp_details = dp_det,
      tables = data.frame(table = "data", role = "entity", n_rows = res$n_rows,
                          n_units = res$n_units, n_vars = res$n_vars,
                          n_min_units = as.integer(n_min_out),
                          additional_real_units = max(0L, as.integer(n_min_out) - as.integer(res$n_units)),
                          verdict = verdict, stringsAsFactors = FALSE),
      edges = NULL,
      flags = flags_df,
      mitigations = mit,
      missingness_summary = res$missingness_summary,
      anti_upsampling_note = if (identical(verdict, "FEASIBLE")) "" else anti_msg
    ),
    class = "flexsynth_feasibility"
  )
}

#' @export
print.flexsynth_feasibility <- function(x, ...) {
  cat(sprintf("<flexsynth_feasibility> Track %s | mode: %s | metadata_only: %s\n",
              x$track, x$mode, x$metadata_only))
  cat(sprintf("  Verdict               : %s\n", x$verdict))
  cat(sprintf("  Real unique units     : %d (recommended min: %d; +%d needed)\n",
              x$n_units, x$n_min_units, x$additional_real_units))
  if (!is.na(x$n_multi_visit)) {
    cat(sprintf("  Multi-visit units     : %d\n", x$n_multi_visit))
  }
  if (!is.null(x$dp_details)) {
    d <- x$dp_details
    cat(sprintf("  DP SNR (cell-level)   : %.2f (target >=%.2f; sigma=%.2f, cells=%.0f, eps=%.3g)\n",
                d$expected_snr, d$target_snr, d$sigma_cell, d$cells_per_query, d$epsilon))
  }
  if (!is.null(x$flags) && nrow(x$flags) > 0L) {
    cat("\nFlags:\n")
    print(x$flags, row.names = FALSE)
  }
  if (!is.null(x$mitigations) && nrow(x$mitigations) > 0L) {
    cat("\nRecommended actions:\n")
    print(x$mitigations, row.names = FALSE)
  }
  if (nzchar(x$anti_upsampling_note)) {
    cat("\nIMPORTANT: ", x$anti_upsampling_note, "\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.flexsynth_feasibility <- function(object, ...) {
  print(object, ...)
  invisible(object)
}

#' @export
as.data.frame.flexsynth_feasibility <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (!is.null(x$tables) && nrow(x$tables) > 0L) {
    return(x$tables)
  }
  data.frame(
    track = x$track,
    mode = x$mode,
    verdict = x$verdict,
    n_units = x$n_units,
    n_vars = x$n_vars,
    n_min_units = x$n_min_units,
    additional_real_units = x$additional_real_units,
    expected_snr = if (!is.null(x$dp_details)) x$dp_details$expected_snr else NA_real_,
    stringsAsFactors = FALSE
  )
}

#' Plot a pre-synthesis feasibility assessment
#'
#' Renders a base-R horizontal bar chart comparing observed unique units (or
#' active parents per FK edge) against the recommended minimum threshold.
#'
#' @param x A `flexsynth_feasibility` object from [check_feasibility()].
#' @param ... Additional arguments passed to [graphics::barplot()].
#'
#' @return Invisibly returns `x`. Restores user `par()` settings on exit.
#' @export
#' @examples
#' df <- data.frame(id = 1:40, x1 = rnorm(40), x2 = rnorm(40))
#' f <- check_feasibility(df, ~ id)
#' plot(f)
plot.flexsynth_feasibility <- function(x, ...) {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(4.5, 9.0, 3.2, 1.5))

  if (!is.null(x$edges) && nrow(x$edges) > 0L) {
    vals <- rbind(Observed = x$edges$n_active_parents, Target = x$edges$min_active_target)
    labs <- paste0(x$edges$child, "->", x$edges$parent)
    cols <- c("#3b82f6", "#cbd5e1")
    graphics::barplot(vals, beside = TRUE, horiz = TRUE, names.arg = labs,
                      las = 1, col = cols, xlab = "Active parents",
                      main = sprintf("Feasibility: %s (FK Active Parents)", x$verdict), ...)
    graphics::legend("bottomright", legend = c("Observed", "Target"), fill = cols, bty = "n")
  } else {
    vals <- c(Observed = x$n_units, `Min Target` = x$n_min_units)
    bar_col <- switch(x$verdict,
                      FEASIBLE = "#16a34a",
                      MARGINAL = "#f59e0b",
                      INFEASIBLE = "#dc2626",
                      "#3b82f6")
    graphics::barplot(vals, horiz = TRUE, las = 1, col = c(bar_col, "#94a3b8"),
                      xlab = "Unique real units",
                      main = sprintf("Feasibility: %s (Track %s, %s)", x$verdict, x$track, x$mode), ...)
  }
  invisible(x)
}
