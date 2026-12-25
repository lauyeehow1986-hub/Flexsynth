# Utility diagnostics: how close is the synthetic data to the real data?
# Track A carries no formal guarantee, so honest utility (and, in disclosure.R,
# risk) diagnostics are how quality is judged.

# --- input coercion -------------------------------------------------------

# Coerce a synth object or data.frame to a plain data.frame; leave lists alone.
as_diag_frame <- function(x) {
  if (inherits(x, "synth_result")) return(as.data.frame(x))
  if (inherits(x, "synth_linked_result")) return(as.list(x))
  x
}

# The columns present in both frames (order follows `real`).
common_columns <- function(real, syn) {
  intersect(names(real), names(syn))
}

# --- per-variable (marginal) comparison -----------------------------------

# Kolmogorov-Smirnov style max ECDF gap between two numeric samples (optionally weighted).
ecdf_gap <- function(xr, xs) {
  xr <- xr[!is.na(xr)]; xs <- xs[!is.na(xs)]
  if (!length(xr) || !length(xs)) return(NA_real_)
  grid <- sort(unique(c(xr, xs)))
  max(abs(stats::ecdf(xr)(grid) - stats::ecdf(xs)(grid)))
}

ecdf_gap_w <- function(xr, xs, wr = NULL, ws = NULL) {
  if (is.null(wr) && is.null(ws)) return(ecdf_gap(xr, xs))
  ok_r <- !is.na(xr)
  ok_s <- !is.na(xs)
  if (!any(ok_r) || !any(ok_s)) return(NA_real_)
  xr <- xr[ok_r]; xs <- xs[ok_s]
  wr <- if (is.null(wr)) rep(1, length(xr)) else wr[ok_r]
  ws <- if (is.null(ws)) rep(1, length(xs)) else ws[ok_s]
  w_ecdf <- function(x, w, g) {
    ord <- order(x)
    xo <- x[ord]; wo <- w[ord]
    cw <- cumsum(wo) / sum(wo)
    idx <- findInterval(g, xo)
    ifelse(idx == 0L, 0, cw[idx])
  }
  grid <- sort(unique(c(xr, xs)))
  max(abs(w_ecdf(xr, wr, grid) - w_ecdf(xs, ws, grid)))
}

# Total variation distance between two categorical distributions (optionally weighted).
tv_distance <- function(xr, xs) {
  xr <- as.character(xr); xs <- as.character(xs)
  lev <- union(unique(xr), unique(xs))
  pr <- tabulate(match(xr, lev), length(lev)) / length(xr)
  ps <- tabulate(match(xs, lev), length(lev)) / length(xs)
  0.5 * sum(abs(pr - ps))
}

tv_distance_w <- function(xr, xs, wr = NULL, ws = NULL) {
  if (is.null(wr) && is.null(ws)) return(tv_distance(xr, xs))
  xr <- as.character(xr); xs <- as.character(xs)
  wr <- if (is.null(wr)) rep(1, length(xr)) else as.numeric(wr)
  ws <- if (is.null(ws)) rep(1, length(xs)) else as.numeric(ws)
  lev <- union(unique(xr), unique(xs))
  wprop <- function(x, w) {
    s <- as.numeric(tapply(w, factor(x, levels = lev), sum))
    s[is.na(s)] <- 0
    s / sum(s)
  }
  0.5 * sum(abs(wprop(xr, wr) - wprop(xs, ws)))
}

univariate_diagnostics <- function(real, syn, vars, wr = NULL, ws = NULL) {
  w_mean <- function(x, w) {
    ok <- !is.na(x)
    if (!any(ok)) return(NA_real_)
    if (is.null(w)) mean(x[ok]) else sum(w[ok] * x[ok]) / sum(w[ok])
  }
  w_sd <- function(x, w) {
    ok <- !is.na(x)
    if (sum(ok) < 2L) return(NA_real_)
    if (is.null(w)) stats::sd(x[ok]) else weighted_sd(x[ok], w[ok])
  }
  rows <- lapply(vars, function(v) {
    xr <- real[[v]]; xs <- syn[[v]]
    if (is_surv(xr) && is_surv(xs)) {
      sp <- surv_spec(xr)
      mr <- unclass(xr); ms <- unclass(xs)
      tcol <- if (sp$ncol == 3L) 2L else 1L
      scol <- sp$ncol
      tr <- as.numeric(mr[, tcol]); tr[surv_is_na(xr)] <- NA_real_
      ts <- as.numeric(ms[, tcol]); ts[surv_is_na(xs)] <- NA_real_
      dist <- if (sp$type %in% c("right", "mright", "mstate")) {
        km_curve_gap(xr, xs)
      } else {
        ecdf_gap_w(tr, ts, wr, ws)
      }
      data.frame(
        variable  = v,
        type      = "survival",
        real_mean = w_mean(tr, wr),
        syn_mean  = w_mean(ts, ws),
        real_sd   = w_sd(tr, wr),
        syn_sd    = w_sd(ts, ws),
        distance  = dist,
        metric    = if (sp$type %in% c("right", "mright", "mstate")) "km" else "ks",
        stringsAsFactors = FALSE
      )
    } else if (is_temporal(xr)) {
      nr <- temporal_to_numeric(xr)
      ns <- temporal_to_numeric(xs)
      data.frame(
        variable  = v,
        type      = "temporal",
        real_mean = w_mean(nr, wr),
        syn_mean  = w_mean(ns, ws),
        real_sd   = w_sd(nr, wr),
        syn_sd    = w_sd(ns, ws),
        distance  = ecdf_gap_w(nr, ns, wr, ws),
        metric    = "ks",
        stringsAsFactors = FALSE
      )
    } else if (is.numeric(xr)) {
      xr <- as.numeric(xr)
      xs <- as.numeric(xs)
      data.frame(
        variable  = v,
        type      = "numeric",
        real_mean = w_mean(xr, wr),
        syn_mean  = w_mean(xs, ws),
        real_sd   = w_sd(xr, wr),
        syn_sd    = w_sd(xs, ws),
        distance  = ecdf_gap_w(xr, xs, wr, ws),
        metric    = "ks",
        stringsAsFactors = FALSE
      )
    } else {
      data.frame(
        variable  = v,
        type      = if (is.logical(xr)) "logical" else "categorical",
        real_mean = NA_real_, syn_mean = NA_real_,
        real_sd   = NA_real_, syn_sd   = NA_real_,
        distance  = tv_distance_w(xr, xs, wr, ws),
        metric    = "tvd",
        stringsAsFactors = FALSE
      )
    }
  })
  do.call(rbind, rows)
}

# --- correlation structure ------------------------------------------------

correlation_diagnostics <- function(real, syn, vars, wr = NULL, ws = NULL) {
  num <- vars[vapply(vars, function(v) is_ordered_continuous(real[[v]]), logical(1))]
  if (length(num) < 2L) return(NULL)
  to_num_df <- function(df) {
    cols <- lapply(num, function(v)
      if (is_temporal(df[[v]])) temporal_to_numeric(df[[v]]) else as.numeric(df[[v]]))
    as.data.frame(stats::setNames(cols, num))
  }
  cor_one <- function(df_n, w) {
    if (is.null(w)) return(suppressWarnings(stats::cor(df_n, use = "pairwise.complete.obs")))
    cc <- stats::complete.cases(df_n)
    if (sum(cc) < 3L) return(suppressWarnings(stats::cor(df_n, use = "pairwise.complete.obs")))
    suppressWarnings(stats::cov.wt(df_n[cc, , drop = FALSE], wt = w[cc], cor = TRUE)$cor)
  }
  cr <- cor_one(to_num_df(real), wr)
  cs <- cor_one(to_num_df(syn),  ws)
  ut <- upper.tri(cr)
  diff <- (cr - cs)[ut]
  diff <- diff[is.finite(diff)]
  list(
    vars          = num,
    real          = cr,
    syn           = cs,
    # The matrix is symmetric and `diff` contains one triangle.  Count both
    # off-diagonal entries to return the actual full-matrix Frobenius norm.
    frobenius     = sqrt(2 * sum(diff^2)),
    mean_abs_diff = mean(abs(diff)),
    max_abs_diff  = if (length(diff)) max(abs(diff)) else NA_real_
  )
}

# --- categorical association (Cramer's V) ---------------------------------

# Bias-corrected Cramer's V between two categorical vectors, in [0, 1].
cramers_v <- function(a, b) {
  tab <- table(a, b)
  if (length(tab) == 0L) return(NA_real_)
  tab <- tab[rowSums(tab) > 0L, colSums(tab) > 0L, drop = FALSE]
  n   <- sum(tab)
  if (nrow(tab) < 2L || ncol(tab) < 2L || n <= 1L) return(NA_real_)
  chi <- suppressWarnings(stats::chisq.test(tab, correct = FALSE)$statistic)
  if (!is.finite(chi)) return(NA_real_)
  phi2 <- chi / n
  r <- nrow(tab); k <- ncol(tab)
  phi2c <- max(0, phi2 - (r - 1) * (k - 1) / (n - 1))
  rc <- r - (r - 1)^2 / (n - 1); kc <- k - (k - 1)^2 / (n - 1)
  denom <- min(rc - 1, kc - 1)
  if (!is.finite(denom) || denom <= 0) return(NA_real_)
  sqrt(phi2c / denom)
}

# Compare the pairwise categorical-association (Cramer's V) matrices of the real
# and synthetic data, mirroring correlation_diagnostics for numeric variables.
association_diagnostics <- function(real, syn, vars) {
  cat_v <- vars[vapply(vars, function(v)
    is.factor(real[[v]]) || is.character(real[[v]]) || is.logical(real[[v]]),
    logical(1))]
  if (length(cat_v) < 2L) return(NULL)
  vmat <- function(df) {
    m <- matrix(NA_real_, length(cat_v), length(cat_v),
                dimnames = list(cat_v, cat_v))
    for (i in seq_along(cat_v)) for (j in seq_along(cat_v)) if (i < j) {
      v <- cramers_v(df[[cat_v[i]]], df[[cat_v[j]]])
      m[i, j] <- m[j, i] <- v
    }
    m
  }
  vr <- vmat(real); vs <- vmat(syn)
  ut <- upper.tri(vr)
  diff <- (vr - vs)[ut]; diff <- diff[is.finite(diff)]
  list(vars = cat_v, real = vr, syn = vs,
       mean_abs_diff = if (length(diff)) mean(abs(diff)) else NA_real_,
       max_abs_diff  = if (length(diff)) max(abs(diff)) else NA_real_)
}

# --- propensity score utility (pMSE) --------------------------------------

# General utility: fit a model discriminating real from synthetic; if the two
# are indistinguishable the fitted propensities all sit at c = n_syn / N and the
# pMSE is near its null expectation (ratio ~ 1).
pmse_diagnostics <- function(real, syn, vars, propensity = "logistic") {
  if (!is.character(propensity) || length(propensity) != 1L ||
      is.na(propensity) || !propensity %in% c("logistic", "cart"))
    stop("`propensity` must be either \"logistic\" or \"cart\".", call. = FALSE)
  keep <- vars[vapply(vars, function(v)
    length(unique(c(as.character(real[[v]]), as.character(syn[[v]])))) > 1L,
    logical(1))]
  if (!length(keep)) return(NULL)

  r_sub <- surv_unpack_df(real, keep)
  s_sub <- surv_unpack_df(syn, keep)
  for (v in names(r_sub)) {
    if (is_temporal(r_sub[[v]]) || is_temporal(s_sub[[v]])) {
      r_sub[[v]] <- temporal_to_numeric(r_sub[[v]])
      s_sub[[v]] <- temporal_to_numeric(s_sub[[v]])
    } else if (stats::is.ts(r_sub[[v]]) || stats::is.ts(s_sub[[v]]) ||
               (is.matrix(r_sub[[v]]) && ncol(r_sub[[v]]) == 1L) ||
               (is.matrix(s_sub[[v]]) && ncol(s_sub[[v]]) == 1L)) {
      r_sub[[v]] <- as.numeric(r_sub[[v]])
      s_sub[[v]] <- as.numeric(s_sub[[v]])
    } else if (is.factor(r_sub[[v]]) || is.factor(s_sub[[v]]) ||
               is.character(r_sub[[v]]) || is.character(s_sub[[v]])) {
      rc <- as.character(r_sub[[v]])
      sc <- as.character(s_sub[[v]])
      lev <- union(unique(rc[!is.na(rc)]), unique(sc[!is.na(sc)]))
      if (length(lev) > 32L) {
        tab <- sort(table(c(rc[!is.na(rc)], sc[!is.na(sc)])), decreasing = TRUE)
        top_levs <- names(tab)[seq_len(min(length(tab), 31L))]
        rc <- ifelse(is.na(rc) | rc %in% top_levs, rc, ".flexsynth_other")
        sc <- ifelse(is.na(sc) | sc %in% top_levs, sc, ".flexsynth_other")
        lev <- c(top_levs, ".flexsynth_other")
      }
      r_sub[[v]] <- factor(rc, levels = lev)
      s_sub[[v]] <- factor(sc, levels = lev)
    }
  }
  stacked <- rbind(r_sub, s_sub)
  z <- c(rep(0L, nrow(real)), rep(1L, nrow(syn)))
  N <- length(z)
  cc <- nrow(syn) / N

  fit_ok <- FALSE
  if (identical(propensity, "cart")) {
    if (!requireNamespace("rpart", quietly = TRUE))
      stop("`propensity = \"cart\"` needs the 'rpart' package.", call. = FALSE)
    m <- tryCatch(
      rpart::rpart(z ~ ., data = cbind(z = z, stacked), method = "class"),
      error = function(e) NULL)
    if (!is.null(m)) {
      ph <- stats::predict(m)[, 2L]
      npar <- NA_integer_; n_used <- length(ph); fit_ok <- TRUE
    }
  }
  if (!fit_ok) {                            # default: main-effects logistic
    m <- tryCatch(
      suppressWarnings(stats::glm(z ~ ., data = cbind(z = z, stacked),
                                  family = stats::binomial())),
      error = function(e) NULL)
    if (is.null(m)) return(NULL)
    ph     <- stats::fitted(m)
    n_used <- stats::nobs(m)
    npar   <- m$rank
    cc     <- mean(stats::model.response(stats::model.frame(m)))
    propensity <- "logistic"
  }

  pmse <- mean((ph - cc)^2)
  # Snoke et al. (2018) null expectation for a logistic model with npar terms.
  expected <- if (!is.na(npar))
    (npar - 1) * (1 - cc)^2 * cc / n_used else NA_real_
  list(
    method     = propensity,
    pmse       = pmse,
    expected   = expected,
    ratio      = if (!is.na(expected) && expected > 0) pmse / expected else NA_real_,
    c          = cc,
    npar       = npar,
    n_used     = n_used,
    n_vars     = length(keep)
  )
}

# --- missingness & blank-string diagnostics -------------------------------

missingness_diagnostics <- function(real, syn, vars, wr = NULL, ws = NULL) {
  w_rate <- function(flag, w) {
    if (!length(flag)) return(NA_real_)
    if (is.null(w)) mean(flag) else sum(w * flag) / sum(w)
  }
  rows <- lapply(vars, function(v) {
    xr <- real[[v]]; xs <- syn[[v]]
    r_flag <- if (is_surv(xr)) surv_is_na(xr) else is.na(xr)
    s_flag <- if (is_surv(xs)) surv_is_na(xs) else is.na(xs)
    r_na <- w_rate(r_flag, wr)
    s_na <- w_rate(s_flag, ws)
    r_bl <- if (length(xr) && (is.character(xr) || is.factor(xr)))
      w_rate(is_blank_string(xr), wr) else 0
    s_bl <- if (length(xs) && (is.character(xs) || is.factor(xs)))
      w_rate(is_blank_string(xs), ws) else 0
    data.frame(
      variable        = v,
      real_na_rate    = r_na,
      syn_na_rate     = s_na,
      abs_na_diff     = abs(r_na - s_na),
      real_blank_rate = r_bl,
      syn_blank_rate  = s_bl,
      abs_blank_diff  = abs(r_bl - s_bl),
      stringsAsFactors = FALSE
    )
  })
  tbl <- do.call(rbind, rows)
  r_comp <- if (nrow(real)) w_rate(stats::complete.cases(real[vars]), wr) else NA_real_
  s_comp <- if (nrow(syn))  w_rate(stats::complete.cases(syn[vars]), ws)  else NA_real_

  na_cols <- vars[tbl$real_na_rate > 0 | tbl$syn_na_rate > 0]
  na_cols <- na_cols[!is.na(na_cols)]
  pattern_tvd <- if (!length(na_cols)) {
    0
  } else if (!nrow(real) || !nrow(syn)) {
    NA_real_
  } else {
    if (length(na_cols) > 16L) {
      rates <- pmax(tbl$real_na_rate, tbl$syn_na_rate, na.rm = TRUE)
      names(rates) <- tbl$variable
      na_cols <- names(sort(rates[na_cols], decreasing = TRUE))[seq_len(16L)]
    }
    pr <- do.call(paste0, lapply(na_cols, function(v)
      as.integer(if (is_surv(real[[v]])) surv_is_na(real[[v]]) else is.na(real[[v]]))))
    ps <- do.call(paste0, lapply(na_cols, function(v)
      as.integer(if (is_surv(syn[[v]])) surv_is_na(syn[[v]]) else is.na(syn[[v]]))))
    tv_distance_w(pr, ps, wr, ws)
  }

  list(
    by_var              = tbl,
    mean_abs_na_diff    = mean(tbl$abs_na_diff, na.rm = TRUE),
    max_abs_na_diff     = if (any(is.finite(tbl$abs_na_diff))) max(tbl$abs_na_diff, na.rm = TRUE) else NA_real_,
    mean_abs_blank_diff = mean(tbl$abs_blank_diff, na.rm = TRUE),
    max_abs_blank_diff  = if (any(is.finite(tbl$abs_blank_diff))) max(tbl$abs_blank_diff, na.rm = TRUE) else NA_real_,
    real_complete_rate  = r_comp,
    syn_complete_rate   = s_comp,
    pattern_tvd         = pattern_tvd
  )
}

# --- public entry point ---------------------------------------------------

#' Utility diagnostics comparing synthetic data to the real data
#'
#' Quantifies how faithfully synthetic data reproduces the real data's
#' distributions and dependence structure. Because Track A output carries no
#' formal privacy guarantee, these utility diagnostics (and the risk
#' diagnostics in [disclosure_risk()]) are how synthesis quality is judged.
#'
#' Four views are reported:
#' \itemize{
#'   \item **Univariate** -- per-variable marginal fit: a Kolmogorov-Smirnov
#'     statistic for numeric variables and a total-variation distance for
#'     categorical ones (both in \eqn{[0, 1]}; smaller is better).
#'   \item **Correlation** -- the Frobenius and mean absolute difference between
#'     the real and synthetic numeric correlation matrices.
#'   \item **Association** -- the mean and maximum absolute difference between the
#'     real and synthetic categorical association (Cramer's V) matrices, so
#'     dependence between factor variables is checked, not just numeric ones.
#'   \item **Propensity (pMSE)** -- a descriptive utility score: a model is fitted to
#'     tell real from synthetic records; when they are indistinguishable the
#'     propensity mean squared error sits near its null expectation, so the
#'     logistic model's `ratio` is near 1 (larger means more distinguishable).
#'     This is an in-sample, row-level diagnostic: the default logistic model has
#'     main effects only, and repeated rows in longitudinal data are not treated
#'     as independent inferential evidence. CART does not have an analytic null
#'     ratio. Treat all results as descriptive rather than hypothesis tests.
#' }
#'
#' If `real` and `syn` are named lists (or `syn` is a `synth_linked_result`),
#' each table is diagnosed and a per-table result is returned.
#'
#' @param real The real `data.frame` (or a named list of them for linked data).
#' @param syn The synthetic data: a `data.frame`, a [synth()] `synth_result`, a
#'   named list of tables, or a [synth_linked()] `synth_linked_result`.
#' @param vars Optional character vector restricting the variables compared;
#'   defaults to all columns present in both.
#' @param propensity Propensity model for the pMSE, `"logistic"` (default) or
#'   `"cart"` (needs the `rpart` package).
#' @param weights Optional positive numeric vector (or column name in `real`)
#'   of survey weights for the real dataset.
#' @param syn_weights Optional positive numeric vector (or column name in `syn`)
#'   of calibration/survey weights for the synthetic dataset (e.g. from
#'   `weights(rake_weights(...))`).
#' @param ... Unused.
#'
#' @return A `flexsynth_diagnostics` object (or a `flexsynth_diagnostics_list`
#'   for linked / list input). Has `print()` and `plot()` methods.
#' @seealso [disclosure_risk()] for privacy risk.
#' @export
#' @examples
#' df <- data.frame(
#'   id  = 1:200,
#'   age = round(rnorm(200, 60, 10)),
#'   sbp = round(rnorm(200, 130, 15))
#' )
#' res <- synth(df, ~ id, seed = 1)
#' diagnose(df, res)
diagnose <- function(real, syn, vars = NULL, propensity = "logistic",
                     weights = NULL, syn_weights = NULL, ...) {
  if (!is.character(propensity) || length(propensity) != 1L ||
      is.na(propensity) || !propensity %in% c("logistic", "cart"))
    stop("`propensity` must be either \"logistic\" or \"cart\".", call. = FALSE)
  hier <- if (inherits(syn, "synth_linked_result")) syn$hierarchy else NULL
  syn <- as_diag_frame(syn)

  if (is.list(real) && !is.data.frame(real) &&
      is.list(syn) && !is.data.frame(syn)) {
    tbls <- intersect(names(real), names(syn))
    if (!length(tbls)) stop("`real` and `syn` share no table names.", call. = FALSE)
    out <- stats::setNames(lapply(tbls, function(t)
      diagnose(real[[t]], syn[[t]], vars = vars, propensity = propensity)), tbls)
    ct <- data.frame(
      table    = tbls,
      n_real   = vapply(tbls, function(t) nrow(real[[t]]), integer(1)),
      n_syn    = vapply(tbls, function(t) nrow(syn[[t]]), integer(1)),
      count_ks = NA_real_,
      stringsAsFactors = FALSE
    )
    if (!is.null(hier)) {
      ppk_map <- hier$parent_pk %||% hier$fk
      for (i in seq_along(tbls)) {
        t <- tbls[i]
        p <- hier$parent[[t]]
        if (!is.na(p) && p %in% tbls) {
          cr <- tabulate(match(key_string(real[[t]], hier$fk[[t]]),
                               key_string(real[[p]], ppk_map[[t]])),
                         nbins = nrow(real[[p]]))
          cs <- tabulate(match(key_string(syn[[t]], hier$fk[[t]]),
                               key_string(syn[[p]], ppk_map[[t]])),
                         nbins = nrow(syn[[p]]))
          ct$count_ks[i] <- ecdf_gap(cr, cs)
        }
      }
    }
    attr(out, "cross_table") <- ct
    return(structure(out, class = "flexsynth_diagnostics_list"))
  }

  if (!is.data.frame(real)) stop("`real` must be a data.frame.", call. = FALSE)
  if (!is.data.frame(syn))  stop("`syn` must be a data.frame or synth result.",
                                 call. = FALSE)

  cols <- common_columns(real, syn)
  if (!is.null(vars)) {
    miss <- setdiff(vars, cols)
    if (length(miss))
      stop(sprintf("`vars` not present in both frames: %s",
                   paste(miss, collapse = ", ")), call. = FALSE)
    cols <- intersect(vars, cols)
  }
  if (!length(cols)) stop("`real` and `syn` share no columns.", call. = FALSE)

  wr <- resolve_row_weights(real, weights)$w
  ws <- resolve_row_weights(syn, syn_weights)$w

  structure(
    list(
      univariate  = univariate_diagnostics(real, syn, cols, wr = wr, ws = ws),
      correlation = correlation_diagnostics(real, syn, cols, wr = wr, ws = ws),
      association = association_diagnostics(real, syn, cols),
      pmse        = pmse_diagnostics(real, syn, cols, propensity),
      missingness = missingness_diagnostics(real, syn, cols, wr = wr, ws = ws),
      weighted    = !is.null(wr) || !is.null(ws),
      vars        = cols,
      n_real      = nrow(real),
      n_syn       = nrow(syn),
      real        = real[cols],
      syn         = syn[cols]
    ),
    class = "flexsynth_diagnostics"
  )
}

#' @export
print.flexsynth_diagnostics <- function(x, ...) {
  cat("<flexsynth_diagnostics>\n")
  cat("  rows        : real", x$n_real, " synthetic", x$n_syn, "\n")
  cat("  variables   :", length(x$vars), "\n\n")

  u <- x$univariate
  cat("Univariate fit (smaller = closer):\n")
  disp <- data.frame(
    variable = u$variable,
    type     = u$type,
    metric   = u$metric,
    distance = round(u$distance, 4),
    stringsAsFactors = FALSE
  )
  print(disp, row.names = FALSE)
  cat(sprintf("  mean distance: %.4f   worst: %s (%.4f)\n",
              mean(u$distance, na.rm = TRUE),
              u$variable[which.max(u$distance)], max(u$distance, na.rm = TRUE)))

  if (!is.null(x$correlation)) {
    cr <- x$correlation
    cat(sprintf("\nCorrelation structure (%d numeric vars):\n", length(cr$vars)))
    cat(sprintf("  Frobenius diff: %.4f   mean |diff|: %.4f   max |diff|: %.4f\n",
                cr$frobenius, cr$mean_abs_diff, cr$max_abs_diff))
  }

  if (!is.null(x$association)) {
    a <- x$association
    cat(sprintf("\nCategorical association (Cramer's V, %d vars):\n", length(a$vars)))
    cat(sprintf("  mean |diff|: %.4f   max |diff|: %.4f\n",
                a$mean_abs_diff, a$max_abs_diff))
  }

  if (!is.null(x$pmse)) {
    p <- x$pmse
    cat(sprintf("\nPropensity utility (pMSE, %s; descriptive, in-sample):\n",
                p$method))
    cat(sprintf("  pMSE: %.5f", p$pmse))
    if (!is.na(p$ratio))
      cat(sprintf("   expected: %.5f   ratio: %.2f (1 = indistinguishable)",
                  p$expected, p$ratio))
    cat("\n")
  }

  if (!is.null(x$missingness)) {
    ms <- x$missingness
    mt <- ms$by_var
    has_any <- any(mt$real_na_rate > 0 | mt$syn_na_rate > 0 |
                     mt$real_blank_rate > 0 | mt$syn_blank_rate > 0, na.rm = TRUE)
    if (isTRUE(has_any)) {
      cat("\nMissingness & blank-string fidelity:\n")
      cat(sprintf("  complete cases: real %.1f%%   syn %.1f%%   pattern TVD: %.4f\n",
                  100 * ms$real_complete_rate, 100 * ms$syn_complete_rate,
                  ms$pattern_tvd))
      cat(sprintf("  NA rate |diff|: mean %.4f   max %.4f\n",
                  ms$mean_abs_na_diff, ms$max_abs_na_diff))
      if (any(mt$real_blank_rate > 0 | mt$syn_blank_rate > 0, na.rm = TRUE)) {
        cat(sprintf("  blank   |diff|: mean %.4f   max %.4f\n",
                    ms$mean_abs_blank_diff, ms$max_abs_blank_diff))
      }
    }
  }
  invisible(x)
}

#' @export
print.flexsynth_diagnostics_list <- function(x, ...) {
  cat("<flexsynth_diagnostics_list>", length(x), "tables\n\n")
  for (nm in names(x)) {
    cat("== ", nm, " ==\n", sep = "")
    print(x[[nm]])
    cat("\n")
  }
  invisible(x)
}

#' Plot utility diagnostics
#'
#' Overlays the real and synthetic marginal distribution of each variable
#' (density for numeric, side-by-side bars for categorical) using base graphics.
#'
#' @param x A `flexsynth_diagnostics` object from [diagnose()].
#' @param vars Optional subset of variables to plot.
#' @param max_panels Maximum number of variables to draw (default 12).
#' @param ... Passed to the underlying plotting calls.
#' @return `x`, invisibly.
#' @export
#' @examples
#' df <- data.frame(id = 1:30, x = rnorm(30))
#' res <- synth(df, ~ id, method = "sample", seed = 1)
#' d <- diagnose(df, res, vars = "x")
#' plot(d)
plot.flexsynth_diagnostics <- function(x, vars = NULL, max_panels = 12L, ...) {
  vv <- vars %||% x$vars
  vv <- intersect(vv, x$vars)
  if (!length(vv)) return(invisible(x))
  if (length(vv) > max_panels) vv <- vv[seq_len(max_panels)]

  op <- graphics::par(mfrow = grDevices::n2mfrow(length(vv)),
                      mar = c(3.2, 3.2, 2, 0.8), mgp = c(2, 0.7, 0))
  on.exit(graphics::par(op), add = TRUE)

  plot_empty <- function(title) {
    graphics::plot.new()
    graphics::title(main = title)
    graphics::text(0.5, 0.5, "Insufficient non-NA values", cex = 0.8)
  }

  cr <- grDevices::adjustcolor("#1f77b4", alpha.f = 0.5)   # real
  cs <- grDevices::adjustcolor("#d62728", alpha.f = 0.5)   # synthetic
  for (v in vv) {
    xr <- x$real[[v]]; xs <- x$syn[[v]]
    if (is_surv(xr) && is_surv(xs)) {
      sp <- surv_spec(xr)
      mr <- unclass(xr); ms <- unclass(xs)
      tcol <- if (sp$ncol == 3L) 2L else 1L
      scol <- sp$ncol
      nr <- !surv_is_na(xr); ns <- !surv_is_na(xs)
      if (!any(nr) || !any(ns)) {
        plot_empty(v)
        next
      }
      kr <- km_curve_points(mr[nr, tcol], mr[nr, scol])
      ks <- km_curve_points(ms[ns, tcol], ms[ns, scol])
      xrng <- range(c(0, kr$time, ks$time), finite = TRUE)
      graphics::plot(xrng, c(0, 1), type = "n", xlab = v, ylab = "S(t)", main = v)
      graphics::lines(c(0, kr$time), c(1, kr$surv), type = "s", col = "#1f77b4", lwd = 2)
      graphics::lines(c(0, ks$time), c(1, ks$surv), type = "s", col = "#d62728", lwd = 2, lty = 2)
    } else if (is_temporal(xr)) {
      nr <- temporal_to_numeric(xr); ns <- temporal_to_numeric(xs)
      nr <- nr[is.finite(nr)]; ns <- ns[is.finite(ns)]
      if (length(nr) < 2L || length(ns) < 2L) {
        plot_empty(v)
        next
      }
      dr <- stats::density(nr); ds <- stats::density(ns)
      graphics::plot(range(dr$x, ds$x), range(0, dr$y, ds$y), type = "n",
                     xlab = v, ylab = "density", main = v, xaxt = "n")
      sp <- temporal_spec(xr)
      at_x <- pretty(range(dr$x, ds$x), n = 4)
      lbls <- format(temporal_from_numeric(at_x, sp, snap = FALSE))
      graphics::axis(1, at = at_x, labels = lbls, cex.axis = 0.75)
      graphics::polygon(dr$x, dr$y, col = cr, border = NA)
      graphics::polygon(ds$x, ds$y, col = cs, border = NA)
    } else if (is.numeric(xr)) {
      xr_f <- as.numeric(xr); xs_f <- as.numeric(xs)
      xr_f <- xr_f[is.finite(xr_f)]; xs_f <- xs_f[is.finite(xs_f)]
      if (length(xr_f) < 2L || length(xs_f) < 2L) {
        plot_empty(v)
        next
      }
      dr <- stats::density(xr_f); ds <- stats::density(xs_f)
      graphics::plot(range(dr$x, ds$x), range(0, dr$y, ds$y), type = "n",
                     xlab = v, ylab = "density", main = v)
      graphics::polygon(dr$x, dr$y, col = cr, border = NA)
      graphics::polygon(ds$x, ds$y, col = cs, border = NA)
    } else {
      lev <- union(unique(as.character(xr)), unique(as.character(xs)))
      if (length(xr) == 0L || length(xs) == 0L || !length(lev)) {
        plot_empty(v)
        next
      }
      pr <- tabulate(match(as.character(xr), lev), length(lev)) / length(xr)
      ps <- tabulate(match(as.character(xs), lev), length(lev)) / length(xs)
      disp_lev <- iconv(lev, from = "", to = "ASCII", sub = "?")
      disp_lev[is.na(disp_lev)] <- "?"
      disp_lev <- gsub("[[:cntrl:]]+", " ", disp_lev, useBytes = TRUE)
      disp_lev <- ifelse(nchar(disp_lev, type = "bytes") > 40L,
                         paste0(substr(disp_lev, 1L, 37L), "..."), disp_lev)
      graphics::barplot(rbind(pr, ps), beside = TRUE, names.arg = disp_lev,
                        col = c(cr, cs), border = NA, main = v, ylab = "prop",
                        las = 2, cex.names = 0.7)
    }
    graphics::legend("topright", c("real", "syn"), fill = c(cr, cs),
                     bty = "n", cex = 0.7)
  }
  invisible(x)
}
