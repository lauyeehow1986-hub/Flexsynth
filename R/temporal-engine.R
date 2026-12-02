#' Temporal synthesis controls
#'
#' Configures native handling of `Date`, `POSIXct`, `POSIXlt`, `difftime`,
#' `hms`, and `ITime` columns in [synth()] and [synth_linked()], without
#' requiring manual conversion to numeric.
#'
#' @param mode `"auto"` (default) converts temporal columns losslessly,
#'   automatically detects intra-row chronological chains, longitudinal monotone
#'   trajectories, and parent-interval bounds, and adds cyclical calendar
#'   context predictors; `"codec_only"` preserves temporal classes and quanta
#'   without automatic chain/interval reparameterisation; `"off"` disables
#'   temporal encoding.
#' @param chains Optional explicit intra-row ordering specification: a named
#'   list mapping each downstream column to its predecessor (`list(discharge_date = "admit_date")`)
#'   or a list of length-2 character vectors `c(anchor, follower)`. `NULL`
#'   (default) auto-detects empirical `a <= b` ordering.
#' @param intervals Optional explicit parent-interval mapping for child tables:
#'   a named list mapping a child temporal column to `c(parent_start, parent_end)`.
#'   `NULL` (default) auto-detects empirical containment.
#' @param monotone `"auto"` (default) models non-decreasing longitudinal
#'   timestamps as non-negative inter-visit waiting times; `TRUE` forces this
#'   for all time-varying temporal columns; `FALSE` disables it; or supply a
#'   character vector of column names.
#' @param calendar_features Logical; if `TRUE` (default), derives transient
#'   day-of-week, month, and (for sub-day classes) diurnal predictors from
#'   temporal anchor columns so downstream variables retain calendar patterns.
#' @param snap Logical; if `TRUE` (default), snaps synthesised temporal values
#'   to each column's empirical resolution quantum (e.g. whole days, hours, or
#'   minutes).
#'
#' @return An object of class `temporal_control`.
#' @export
#' @examples
#' temporal_control(mode = "auto", calendar_features = TRUE)
temporal_control <- function(mode = c("auto", "codec_only", "off"),
                             chains = NULL,
                             intervals = NULL,
                             monotone = "auto",
                             calendar_features = TRUE,
                             snap = TRUE) {
  mode <- match.arg(mode)
  if (!is.null(chains) && !is.list(chains)) {
    stop("`chains` must be NULL or a list.", call. = FALSE)
  }
  if (!is.null(intervals) && !is.list(intervals)) {
    stop("`intervals` must be NULL or a named list.", call. = FALSE)
  }
  ok_mono <- (is.character(monotone) && length(monotone) >= 1L) ||
    (is.logical(monotone) && length(monotone) == 1L && !is.na(monotone))
  if (!ok_mono) {
    stop("`monotone` must be \"auto\", TRUE, FALSE, or a character vector.",
         call. = FALSE)
  }
  if (!is.logical(calendar_features) || length(calendar_features) != 1L ||
      is.na(calendar_features)) {
    stop("`calendar_features` must be a single TRUE/FALSE.", call. = FALSE)
  }
  if (!is.logical(snap) || length(snap) != 1L || is.na(snap)) {
    stop("`snap` must be a single TRUE/FALSE.", call. = FALSE)
  }
  structure(
    list(
      mode = mode,
      chains = chains,
      intervals = intervals,
      monotone = monotone,
      calendar_features = calendar_features,
      snap = snap
    ),
    class = "temporal_control"
  )
}

normalise_temporal_control <- function(x) {
  if (is.null(x)) return(temporal_control())
  if (inherits(x, "temporal_control")) return(x)
  if (is.character(x) && length(x) == 1L && x %in% c("auto", "codec_only", "off")) {
    return(temporal_control(mode = x))
  }
  stop("`temporal` must be a temporal_control() object or \"auto\"/\"codec_only\"/\"off\".",
       call. = FALSE)
}

# Family grouping so Date columns only chain with Date columns, and POSIXct /
# POSIXlt share the POSIXt seconds scale.
temporal_family <- function(kind) {
  if (kind == "Date") return("Date")
  if (kind %in% c("POSIXct", "POSIXlt")) return("POSIXt")
  kind
}

# Detect intra-row chronological chains a -> b where num(a) <= num(b).
# Returns a named list mapping follower -> anchor in topological order.
detect_temporal_chains <- function(num_df, temp_cols, specs, chains_user = NULL,
                                   exclude = character(0)) {
  cand <- setdiff(temp_cols, exclude)
  if (length(cand) < 2L && is.null(chains_user)) return(list())

  if (!is.null(chains_user)) {
    out <- list()
    if (!is.null(names(chains_user)) && all(nzchar(names(chains_user)))) {
      for (b in names(chains_user)) {
        a <- chains_user[[b]]
        if (b %in% cand && a %in% temp_cols && a != b) out[[b]] <- a
      }
    } else {
      for (pair in chains_user) {
        if (length(pair) == 2L && pair[2L] %in% cand &&
            pair[1L] %in% temp_cols && pair[1L] != pair[2L]) {
          out[[pair[2L]]] <- pair[1L]
        }
      }
    }
    return(out)
  }

  # Group by compatible temporal family (only Date / POSIXt chains automatically).
  fams <- vapply(cand, function(v) temporal_family(specs[[v]]$kind), character(1))
  parent_map <- list()

  for (fam in unique(fams[fams %in% c("Date", "POSIXt")])) {
    cols <- cand[fams == fam]
    if (length(cols) < 2L) next
    k <- length(cols)
    valid <- matrix(FALSE, k, k, dimnames = list(cols, cols))
    mean_gap <- matrix(Inf, k, k, dimnames = list(cols, cols))

    for (i in seq_len(k)) {
      vi <- num_df[[cols[i]]]
      for (j in seq_len(k)) {
        if (i == j) next
        vj <- num_df[[cols[j]]]
        ok <- is.finite(vi) & is.finite(vj)
        if (sum(ok) < 2L) next
        d <- vj[ok] - vi[ok]
        # Require strictly non-negative everywhere and break exact ties by col order.
        if (all(d >= -1e-9)) {
          if (all(abs(d) <= 1e-9) && i > j) next
          valid[i, j] <- TRUE
          mean_gap[i, j] <- mean(pmax(d, 0))
        }
      }
    }

    # For each follower j, pick the tightest valid predecessor i (smallest gap).
    # Cycle-free because strictly positive mean gaps form a strict partial order,
    # and zero-gap ties only point from earlier column index to later index.
    for (j in seq_len(k)) {
      inc <- which(valid[, j])
      if (!length(inc)) next
      # Exclude any candidate that would create a cycle with already chosen edges
      gaps <- mean_gap[inc, j]
      best_i <- inc[order(gaps, -inc)][1L]
      a <- cols[best_i]; b <- cols[j]
      # Cycle check
      cur <- a
      cyc <- FALSE
      seen <- b
      while (!is.null(cur)) {
        if (cur %in% seen) { cyc <- TRUE; break }
        seen <- c(seen, cur)
        cur <- parent_map[[cur]]
      }
      if (!cyc) parent_map[[b]] <- a
    }
  }

  # Sort parent_map topologically so anchors precede followers.
  ordered <- list()
  rem <- names(parent_map)
  while (length(rem)) {
    ready <- rem[vapply(rem, function(b) !(parent_map[[b]] %in% rem), logical(1))]
    if (!length(ready)) break
    for (b in ready) ordered[[b]] <- parent_map[[b]]
    rem <- setdiff(rem, ready)
  }
  ordered
}

# Detect parent interval bounds (parent_start <= child <= parent_end) for
# child temporal columns. Returns named list per encoded child column.
detect_parent_intervals <- function(child_num, parent_real, child_temp_cols,
                                    specs, pidx, intervals_user = NULL) {
  if (is.null(parent_real) || !length(child_temp_cols)) return(list())
  p_temp <- names(parent_real)[vapply(parent_real, is_temporal, logical(1))]
  if (!length(p_temp)) return(list())

  p_num <- stats::setNames(lapply(p_temp, function(v) temporal_to_numeric(parent_real[[v]])), p_temp)
  p_fam <- stats::setNames(vapply(p_temp, function(v) temporal_family(temporal_kind(parent_real[[v]])), character(1)), p_temp)

  # Candidate ordered pairs (ps, pe) in parent_real with ps <= pe everywhere
  pairs <- list()
  for (fam in unique(p_fam[p_fam %in% c("Date", "POSIXt")])) {
    pc <- p_temp[p_fam == fam]
    if (length(pc) < 2L) next
    for (i in seq_along(pc)) {
      for (j in seq_along(pc)) {
        if (i == j) next
        vs <- p_num[[pc[i]]]; ve <- p_num[[pc[j]]]
        ok <- is.finite(vs) & is.finite(ve)
        if (!any(ok)) next
        if (all(vs[ok] <= ve[ok] + 1e-9)) {
          w <- mean(ve[ok] - vs[ok])
          if (w > 0 || i < j) {
            pairs[[length(pairs) + 1L]] <- list(start = pc[i], end = pc[j],
                                                fam = fam, width = w)
          }
        }
      }
    }
  }
  if (!length(pairs) && is.null(intervals_user)) return(list())

  out <- list()
  for (v in child_temp_cols) {
    vfam <- temporal_family(specs[[v]]$kind)
    if (!is.null(intervals_user[[v]]) && length(intervals_user[[v]]) == 2L) {
      ps <- intervals_user[[v]][1L]; pe <- intervals_user[[v]][2L]
      if (ps %in% p_temp && pe %in% p_temp) {
        out[[v]] <- list(start = ps, end = pe)
      }
      next
    }
    vc <- child_num[[v]]
    best <- NULL
    for (pr in pairs) {
      if (pr$fam != vfam) next
      vs <- p_num[[pr$start]][pidx]
      ve <- p_num[[pr$end]][pidx]
      ok <- is.finite(vc) & is.finite(vs) & is.finite(ve)
      if (sum(ok) < 2L) next
      if (all(vc[ok] >= vs[ok] - 1e-9 & vc[ok] <= ve[ok] + 1e-9)) {
        if (is.null(best) || pr$width < best$width) best <- pr
      }
    }
    if (!is.null(best)) {
      out[[v]] <- list(start = best$start, end = best$end)
    }
  }
  out
}

# Detect longitudinal monotone temporal columns (~ id / visit) that satisfy
# diff(v) >= 0 inside every unit.
detect_monotone_temporal <- function(data, st, temp_cols, mono_opt = "auto") {
  if (!length(temp_cols) || !length(st$nested)) return(character(0))
  if (isFALSE(mono_opt)) return(character(0))
  if (is.character(mono_opt) && !identical(mono_opt, "auto")) {
    return(intersect(mono_opt, temp_cols))
  }
  if (isTRUE(mono_opt)) return(temp_cols)

  ord <- order_rows(data, st)
  rdat <- data[ord, , drop = FALSE]
  ids  <- rdat[[st$id]]
  keep <- character(0)
  for (v in temp_cols) {
    x <- rdat[[v]]
    if (anyDuplicated(ids) == 0L) next
    ok_mono <- all(vapply(split(x, ids, drop = TRUE), function(u) {
      u <- u[is.finite(u)]
      length(u) < 2L || all(diff(u) >= -1e-9)
    }, logical(1)))
    has_inc <- any(vapply(split(x, ids, drop = TRUE), function(u) {
      u <- u[is.finite(u)]
      length(u) >= 2L && any(diff(u) > 1e-9)
    }, logical(1)))
    if (ok_mono && has_inc) keep <- c(keep, v)
  }
  keep
}

# Compute deterministic calendar predictor values from a numeric temporal vector.
compute_calendar_predictors <- function(num_vec, spec, prefix) {
  pct <- if (spec$kind == "Date") {
    as.POSIXct(as.Date(num_vec, origin = "1970-01-01"), tz = "UTC")
  } else if (spec$kind %in% c("POSIXct", "POSIXlt")) {
    tz <- if (is.null(spec$tzone) || !length(spec$tzone) || identical(spec$tzone[1L], ""))
      "UTC" else spec$tzone[1L]
    as.POSIXct(num_vec, origin = "1970-01-01", tz = tz)
  } else {
    return(list())
  }
  lt <- as.POSIXlt(pct)
  wday <- factor(lt$wday + 1L, levels = 1:7)
  mon  <- factor(lt$mon + 1L, levels = 1:12)
  res <- stats::setNames(list(wday, mon),
                         paste0(prefix, c("_wday", "_mon")))
  if (spec$kind %in% c("POSIXct", "POSIXlt")) {
    hr <- lt$hour + lt$min / 60 + lt$sec / 3600
    ang <- 2 * pi * hr / 24
    res[[paste0(prefix, "_hsin")]] <- sin(ang)
    res[[paste0(prefix, "_hcos")]] <- cos(ang)
  }
  res
}

# Prepare a data.frame's temporal columns prior to missingness / synthesis:
#   - converts temporal columns to numeric epoch values;
#   - applies parent-interval [0, 1] encoding (for linked children);
#   - applies intra-row non-negative delta encoding (for chains);
#   - computes a topological visit_sequence ensuring anchors precede followers.
temporal_prepare_table <- function(data, synth_cols, control,
                                   parent_real = NULL, pidx = NULL) {
  tc <- normalise_temporal_control(control$temporal)
  temp_cols <- synth_cols[vapply(synth_cols, function(v) is_temporal(data[[v]]), logical(1))]
  if (tc$mode == "off" || !length(temp_cols)) {
    return(list(data = data, synth_cols = synth_cols, active = FALSE,
                temp_cols = character(0), specs = list(), chains = list(),
                intervals = list(), tc = tc))
  }

  specs <- stats::setNames(lapply(temp_cols, function(v) temporal_spec(data[[v]])), temp_cols)
  df <- data
  for (v in temp_cols) df[[v]] <- temporal_to_numeric(df[[v]])

  intervals <- list()
  chains    <- list()
  if (tc$mode == "auto") {
    intervals <- detect_parent_intervals(df, parent_real, temp_cols, specs, pidx,
                                         tc$intervals)
    for (v in names(intervals)) {
      iv <- intervals[[v]]
      ps <- temporal_to_numeric(parent_real[[iv$start]])[pidx]
      pe <- temporal_to_numeric(parent_real[[iv$end]])[pidx]
      span <- pmax(pe - ps, 0)
      raw_v <- df[[v]]
      u <- ifelse(is.na(raw_v), NA_real_,
                  ifelse(span > 0, pmin(pmax((raw_v - ps) / span, 0), 1), 0))
      df[[v]] <- u
    }
    chains <- detect_temporal_chains(df, temp_cols, specs, tc$chains,
                                     exclude = names(intervals))
    if (length(chains)) {
      orig_num <- df[temp_cols]
      for (b in names(chains)) {
        a <- chains[[b]]
        va <- orig_num[[a]]; vb <- orig_num[[b]]
        df[[b]] <- ifelse(is.na(vb), NA_real_,
                          ifelse(is.na(va), vb, pmax(0, vb - va)))
      }
      # Ensure every anchor precedes its followers in synth_cols
      for (b in names(chains)) {
        a <- chains[[b]]
        pa <- match(a, synth_cols); pb <- match(b, synth_cols)
        if (!is.na(pa) && !is.na(pb) && pb < pa) {
          synth_cols <- synth_cols[synth_cols != a]
          pb2 <- match(b, synth_cols)
          synth_cols <- append(synth_cols, a, after = pb2 - 1L)
        }
      }
    }
  }

  list(
    data       = df,
    synth_cols = synth_cols,
    active     = TRUE,
    temp_cols  = temp_cols,
    specs      = specs,
    chains     = chains,
    intervals  = intervals,
    tc         = tc
  )
}

# Reconstruct chained offsets, parent-interval positions, quantum snapping,
# and original S3 temporal classes on a synthesised data.frame.
temporal_restore_table <- function(syn, tprep, parent_syn = NULL, rep_rows = NULL) {
  if (!isTRUE(tprep$active)) return(syn)
  snap <- isTRUE(tprep$tc$snap)

  # 1. Parent-interval [0, 1] -> absolute epoch
  if (length(tprep$intervals) && !is.null(parent_syn) && !is.null(rep_rows)) {
    for (v in names(tprep$intervals)) {
      iv <- tprep$intervals[[v]]
      ps <- temporal_to_numeric(parent_syn[[iv$start]])[rep_rows]
      pe <- temporal_to_numeric(parent_syn[[iv$end]])[rep_rows]
      span <- pmax(pe - ps, 0)
      u <- pmin(pmax(as.numeric(syn[[v]]), 0), 1)
      val <- ps + u * span
      if (snap) {
        q <- tprep$specs[[v]]$quantum
        val <- snap_to_quantum(val, q)
        val <- pmin(pmax(val, ps), pe)
      }
      val[is.na(syn[[v]])] <- NA_real_
      syn[[v]] <- val
    }
  }

  # 2. Intra-row chains in topological order: hat_B = hat_A + max(0, hat_delta)
  for (b in names(tprep$chains)) {
    a <- tprep$chains[[b]]
    va <- as.numeric(syn[[a]])
    db <- as.numeric(syn[[b]])
    # Non-negative offset whenever anchor is finite; preserve NA when db is NA
    val <- ifelse(is.na(db), NA_real_,
                  ifelse(is.na(va), db, va + pmax(0, db)))
    syn[[b]] <- val
  }

  # 3. Restore S3 classes, timezones, units, and quantum snapping
  for (v in tprep$temp_cols) {
    if (v %in% names(syn)) {
      do_snap <- snap && !(v %in% names(tprep$intervals))
      syn[[v]] <- temporal_from_numeric(syn[[v]], tprep$specs[[v]], snap = do_snap)
    }
  }
  syn
}
