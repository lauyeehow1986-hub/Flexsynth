# Survey weights resolution and exported post-synthesis IPF raking.
# Pure base R (zero non-base Imports).

# Resolve `weights` (NULL, single column name, or numeric vector) against `data`.
resolve_row_weights <- function(data, weights) {
  if (is.null(weights)) return(list(w = NULL, col = character(0)))
  n <- nrow(data)
  if (is.character(weights) && length(weights) == 1L && !is.na(weights) && nzchar(weights)) {
    if (!(weights %in% names(data))) {
      stop(sprintf("`weights` column '%s' not found in `data`.", weights), call. = FALSE)
    }
    wv <- data[[weights]]
    if (!is.numeric(wv) || any(!is.finite(wv)) || any(wv <= 0)) {
      stop(sprintf("`weights` column '%s' must contain finite strictly positive numbers.",
                   weights), call. = FALSE)
    }
    return(list(w = as.numeric(wv), col = weights))
  }
  if (is.numeric(weights)) {
    if (length(weights) != n) {
      stop(sprintf("`weights` vector length (%d) must equal nrow(data) (%d).",
                   length(weights), n), call. = FALSE)
    }
    if (any(!is.finite(weights)) || any(weights <= 0)) {
      stop("`weights` must contain finite strictly positive numbers.", call. = FALSE)
    }
    return(list(w = as.numeric(weights), col = character(0)))
  }
  stop("`weights` must be NULL, a column name, or a positive numeric vector.", call. = FALSE)
}

# Weighted mean and SD helpers (for diagnostics / parametric methods).
weighted_sd <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (sum(ok) < 2L) return(NA_real_)
  xw <- x[ok]; ww <- w[ok]
  sw <- sum(ww)
  if (sw <= 0) return(NA_real_)
  mu <- sum(ww * xw) / sw
  sqrt(max(0, sum(ww * (xw - mu)^2) / sw))
}

# Kitagawa low-variance systematic PPS index sampler (returns length-`n` indices).
systematic_pps_sample <- function(w, n) {
  p <- as.numeric(w) / sum(w)
  cp <- cumsum(p)
  cp[length(cp)] <- 1
  u0 <- stats::runif(1L) / n
  pts <- u0 + (seq_len(n) - 1) / n
  pmin(findInterval(pts, cp) + 1L, length(w))
}

# Normalise a single target margin entry into list(vars, cells_df).
# Supports:
#   - 1-way named numeric vector (names = category levels)
#   - contingency `table` or `array` with dimnames
#   - `data.frame` containing variable columns + `Freq` column
normalise_rake_target <- function(nm, spec, df) {
  if (is.numeric(spec) && is.null(dim(spec))) {
    if (is.null(names(spec)) || any(!nzchar(names(spec)))) {
      stop(sprintf("1-way target '%s' must be a named numeric vector.", nm), call. = FALSE)
    }
    if (!(nm %in% names(df))) {
      stop(sprintf("Target variable '%s' not found in `syn`.", nm), call. = FALSE)
    }
    if (any(!is.finite(spec)) || any(spec < 0) || sum(spec) <= 0) {
      stop(sprintf("Target '%s' must contain finite non-negative values summing to > 0.", nm),
           call. = FALSE)
    }
    cells <- stats::setNames(data.frame(names(spec), as.numeric(spec),
                                        stringsAsFactors = FALSE),
                             c(nm, "Freq"))
    return(list(vars = nm, cells = cells))
  }

  if (is.table(spec) || is.array(spec)) {
    dn <- dimnames(spec)
    if (is.null(dn) || is.null(names(dn)) || any(!nzchar(names(dn)))) {
      stop(sprintf("Table/array target '%s' must have named dimnames matching columns in `syn`.", nm),
           call. = FALSE)
    }
    cells <- as.data.frame(as.table(spec), stringsAsFactors = FALSE)
    tvars <- names(dn)
    miss <- setdiff(tvars, names(df))
    if (length(miss)) {
      stop(sprintf("Target '%s' names column(s) not in `syn`: %s",
                   nm, paste(miss, collapse = ", ")), call. = FALSE)
    }
    if (any(!is.finite(cells$Freq)) || any(cells$Freq < 0) || sum(cells$Freq) <= 0) {
      stop(sprintf("Target '%s' must contain finite non-negative counts summing to > 0.", nm),
           call. = FALSE)
    }
    return(list(vars = tvars, cells = cells))
  }

  if (is.data.frame(spec)) {
    if (!("Freq" %in% names(spec))) {
      stop(sprintf("Data-frame target '%s' must include a `Freq` column.", nm), call. = FALSE)
    }
    tvars <- setdiff(names(spec), "Freq")
    if (!length(tvars)) {
      stop(sprintf("Data-frame target '%s' must include at least one variable column.", nm),
           call. = FALSE)
    }
    miss <- setdiff(tvars, names(df))
    if (length(miss)) {
      stop(sprintf("Target '%s' names column(s) not in `syn`: %s",
                   nm, paste(miss, collapse = ", ")), call. = FALSE)
    }
    if (any(!is.finite(spec$Freq)) || any(spec$Freq < 0) || sum(spec$Freq) <= 0) {
      stop(sprintf("Target '%s' `Freq` must be finite non-negative and sum to > 0.", nm),
           call. = FALSE)
    }
    cells <- spec[c(tvars, "Freq")]
    for (v in tvars) cells[[v]] <- as.character(cells[[v]])
    return(list(vars = tvars, cells = cells))
  }

  stop(sprintf("Unsupported target format for '%s'. Supply a named numeric vector, table, or data.frame with `Freq`.", nm),
       call. = FALSE)
}

#' Calibrate synthetic data weights via iterative proportional fitting (raking)
#'
#' Reweights (or systematically PPS-resamples) a synthetic `data.frame` or
#' [synth()] result so weighted marginal or joint distributions match supplied
#' population control totals or proportions. Because raking uses only **public**
#' population margins, applying `rake_weights()` to a Track B differentially
#' private synthetic dataset is pure **budget-free post-processing**.
#'
#' @param syn A synthetic `data.frame` or `synth_result` object.
#' @param targets Non-empty named list of target margins. Each entry may be a
#'   1-way named numeric vector (proportions summing to 1, or population counts),
#'   a `table`/`array` with named `dimnames`, or a `data.frame` with variable
#'   columns plus a `Freq` column.
#' @param base_weights Optional positive numeric vector of starting weights
#'   (length `nrow(syn)`). Defaults to uniform weights of 1.
#' @param max_iter Maximum IPF iterations (default `50L`).
#' @param tol Convergence tolerance on maximum relative margin error (default
#'   `1e-6`).
#' @param cap Optional upper weight bound for trimming each iteration.
#' @param floor Optional lower weight bound for trimming each iteration.
#' @param resample Logical; if `TRUE`, draw an unweighted calibrated dataset via
#'   Kitagawa systematic PPS sampling (`n %||% nrow(syn)` rows).
#' @param n Optional resampled row count when `resample = TRUE`.
#' @param seed Optional integer seed for reproducible resampling.
#'
#' @return An S3 object of class `"flexsynth_raked"` with components `data`,
#'   `weights`, `converged`, `iterations`, `max_rel_error`, `n_eff`, `deff`,
#'   `total_target`, `resampled`, and `margins`. Supports [print()],
#'   [summary()], [as.data.frame()], and [stats::weights()].
#' @importFrom stats weights
#' @export
#' @examples
#' set.seed(1)
#' syn <- data.frame(
#'   sex = factor(sample(c("F", "M"), 100, TRUE, prob = c(0.4, 0.6))),
#'   x   = rnorm(100)
#' )
#' rk <- rake_weights(syn, list(sex = c(F = 0.52, M = 0.48)))
#' print(rk)
#' head(weights(rk))
rake_weights <- function(syn,
                         targets,
                         base_weights = NULL,
                         max_iter = 50L,
                         tol = 1e-6,
                         cap = NULL,
                         floor = NULL,
                         resample = FALSE,
                         n = NULL,
                         seed = NULL) {
  df <- if (inherits(syn, "synth_result")) as.data.frame(syn) else syn
  if (!is.data.frame(df) || !nrow(df)) {
    stop("`syn` must be a non-empty data.frame or synth_result.", call. = FALSE)
  }
  if (!is.list(targets) || !length(targets) || is.null(names(targets)) ||
      any(!nzchar(names(targets)))) {
    stop("`targets` must be a non-empty named list of marginal or joint targets.",
         call. = FALSE)
  }
  if (!is.numeric(max_iter) || length(max_iter) != 1L || is.na(max_iter) || max_iter < 1) {
    stop("`max_iter` must be a single positive integer.", call. = FALSE)
  }
  max_iter <- as.integer(max_iter)
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`tol` must be a single positive finite number.", call. = FALSE)
  }
  if (!is.null(cap) && (!is.numeric(cap) || length(cap) != 1L || !is.finite(cap) || cap <= 0)) {
    stop("`cap` must be NULL or a single positive finite number.", call. = FALSE)
  }
  if (!is.null(floor) && (!is.numeric(floor) || length(floor) != 1L || !is.finite(floor) || floor <= 0)) {
    stop("`floor` must be NULL or a single positive finite number.", call. = FALSE)
  }
  if (!is.null(cap) && !is.null(floor) && floor > cap) {
    stop("`floor` must be <= `cap`.", call. = FALSE)
  }
  if (!is.logical(resample) || length(resample) != 1L || is.na(resample)) {
    stop("`resample` must be a single TRUE or FALSE.", call. = FALSE)
  }

  nr <- nrow(df)
  w <- if (is.null(base_weights)) {
    rep(1, nr)
  } else {
    if (!is.numeric(base_weights) || length(base_weights) != nr ||
        any(!is.finite(base_weights)) || any(base_weights <= 0)) {
      stop("`base_weights` must be a positive finite numeric vector of length nrow(syn).",
           call. = FALSE)
    }
    as.numeric(base_weights)
  }

  # Parse and scale targets to a common total (proportions summing to 1 scale to sum(w))
  parsed <- lapply(names(targets), function(nm) normalise_rake_target(nm, targets[[nm]], df))
  names(parsed) <- names(targets)
  raw_totals <- vapply(parsed, function(t) sum(t$cells$Freq), numeric(1))
  is_prop <- all(abs(raw_totals - 1) < 1e-6)
  total_target <- if (is_prop) sum(w) else raw_totals[1L]

  for (nm in names(parsed)) {
    t_sum <- sum(parsed[[nm]]$cells$Freq)
    parsed[[nm]]$cells$Freq <- parsed[[nm]]$cells$Freq * (total_target / t_sum)
  }

  # Precompute row-to-cell mapping and fail cleanly on populated mismatch / structural zeros
  cell_maps <- stats::setNames(vector("list", length(parsed)), names(parsed))
  for (nm in names(parsed)) {
    tp <- parsed[[nm]]
    key_syn <- if (length(tp$vars) == 1L) {
      as.character(df[[tp$vars]])
    } else {
      do.call(paste, c(lapply(tp$vars, function(v) as.character(df[[v]])), sep = "\r"))
    }
    key_tgt <- if (length(tp$vars) == 1L) {
      as.character(tp$cells[[tp$vars]])
    } else {
      do.call(paste, c(lapply(tp$vars, function(v) as.character(tp$cells[[v]])), sep = "\r"))
    }
    # Check structural zeros (nonzero target cell with zero matching synthetic rows)
    nz <- tp$cells$Freq > 0
    absent <- key_tgt[nz][!(key_tgt[nz] %in% key_syn)]
    if (length(absent)) {
      stop(sprintf("Target '%s' has nonzero margin cell(s) absent from `syn`: %s",
                   nm, paste(gsub("\r", ":", absent, fixed = TRUE), collapse = ", ")),
           call. = FALSE)
    }
    idx <- match(key_syn, key_tgt)
    cell_maps[[nm]] <- list(idx = idx, tgt = tp$cells$Freq, keys = key_tgt)
  }

  # Initialise scale to total_target
  w <- w * (total_target / sum(w))

  converged <- FALSE
  max_err <- Inf
  iter_done <- 0L
  for (it in seq_len(max_iter)) {
    iter_done <- it
    for (nm in names(cell_maps)) {
      cm <- cell_maps[[nm]]
      obs <- as.numeric(tapply(w, factor(cm$idx, levels = seq_along(cm$tgt)), sum))
      obs[is.na(obs)] <- 0
      ratio <- ifelse(obs > 0, cm$tgt / obs, 1)
      valid <- !is.na(cm$idx)
      w[valid] <- w[valid] * ratio[cm$idx[valid]]
    }
    if (!is.null(floor) || !is.null(cap)) {
      if (!is.null(floor)) w <- pmax(w, floor)
      if (!is.null(cap))   w <- pmin(w, cap)
      # Only renormalise if doing so does not immediately violate bounds
      cand <- w * (total_target / sum(w))
      ok_f <- is.null(floor) || all(cand >= floor - 1e-12)
      ok_c <- is.null(cap) || all(cand <= cap + 1e-12)
      if (ok_f && ok_c) w <- cand
    }

    errs <- numeric(0)
    for (nm in names(cell_maps)) {
      cm <- cell_maps[[nm]]
      obs <- as.numeric(tapply(w, factor(cm$idx, levels = seq_along(cm$tgt)), sum))
      obs[is.na(obs)] <- 0
      nz <- cm$tgt > 0
      errs <- c(errs, abs(obs[nz] - cm$tgt[nz]) / cm$tgt[nz])
    }
    max_err <- if (length(errs)) max(errs) else 0
    if (is.finite(max_err) && max_err <= tol) {
      converged <- TRUE
      break
    }
  }

  # Final margin comparison table
  marg_out <- stats::setNames(lapply(names(cell_maps), function(nm) {
    cm <- cell_maps[[nm]]
    obs <- as.numeric(tapply(w, factor(cm$idx, levels = seq_along(cm$tgt)), sum))
    obs[is.na(obs)] <- 0
    data.frame(
      cell = gsub("\r", ":", cm$keys, fixed = TRUE),
      target = cm$tgt,
      achieved = obs,
      rel_error = ifelse(cm$tgt > 0, abs(obs - cm$tgt) / cm$tgt, 0),
      stringsAsFactors = FALSE
    )
  }), names(cell_maps))

  n_eff <- sum(w)^2 / sum(w^2)
  deff <- nr / n_eff

  out_data <- df
  if (isTRUE(resample)) {
    n_out <- if (is.null(n)) nr else as.integer(n)
    if (!is.null(seed)) set.seed(seed)
    idx_rs <- systematic_pps_sample(w, n_out)
    out_data <- df[idx_rs, , drop = FALSE]
    rownames(out_data) <- NULL
  }

  structure(
    list(
      data          = out_data,
      weights       = w,
      converged     = converged,
      iterations    = iter_done,
      max_rel_error = max_err,
      n_eff         = n_eff,
      deff          = deff,
      total_target  = total_target,
      resampled     = isTRUE(resample),
      margins       = marg_out
    ),
    class = "flexsynth_raked"
  )
}

#' @export
weights.flexsynth_raked <- function(object, ...) {
  object$weights
}

#' @export
as.data.frame.flexsynth_raked <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$data
}

#' @export
print.flexsynth_raked <- function(x, ...) {
  cat("<flexsynth_raked>\n")
  cat(sprintf("  rows         : %d (resampled: %s)\n", nrow(x$data), x$resampled))
  cat(sprintf("  converged    : %s (%d iter, max rel err: %.2e)\n",
              x$converged, x$iterations, x$max_rel_error))
  cat(sprintf("  Kish n_eff   : %.1f (DEFF: %.2f)\n", x$n_eff, x$deff))
  cat(sprintf("  weight range : [%.3f, %.3f] (sum: %.1f)\n",
              min(x$weights), max(x$weights), sum(x$weights)))
  invisible(x)
}

#' @export
summary.flexsynth_raked <- function(object, ...) {
  print(object, ...)
  for (nm in names(object$margins)) {
    cat(sprintf("\nMargin: %s\n", nm))
    print(object$margins[[nm]], row.names = FALSE)
  }
  invisible(object)
}
