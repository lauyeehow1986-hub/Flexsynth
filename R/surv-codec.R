# Internal: lossless codec for native survival::Surv columns.
# Not exported. Pure base R (never requires survival to be loaded).
#
# Unpacks Surv matrices (right, left, counting, interval, mright/mstate,
# mcounting) into atomic status-factor + numeric time/duration columns so
# Track A, Track B DP, missingness, diagnostics, disclosure risk, and
# feasibility scanning handle survival endpoints natively, then restores the
# exact Surv S3 matrix (class, type, colnames, states, NA rows) on output.

is_surv <- function(x) {
  inherits(x, "Surv") && is.matrix(x)
}

surv_is_na <- function(x) {
  if (!is_surv(x)) return(is.na(x))
  m <- unclass(x)
  if (!nrow(m)) return(logical(0))
  rowSums(is.na(m)) > 0L
}

surv_spec <- function(x) {
  m <- unclass(x)
  tp <- attr(x, "type")
  if (is.null(tp) || !length(tp)) tp <- if (ncol(m) == 3L) "counting" else "right"
  states <- attr(x, "states")
  cnames <- colnames(m)
  if (is.null(cnames)) {
    cnames <- if (ncol(m) == 3L) c("start", "stop", "status") else c("time", "status")
  }
  na_rows <- surv_is_na(x)
  obs_m <- m[!na_rows, , drop = FALSE]

  st_col <- ncol(m)
  st_vals <- if (nrow(obs_m)) as.integer(round(obs_m[, st_col])) else integer(0)
  st_levels <- if (!is.null(states) && length(states)) {
    as.character(sort(unique(c(0L, seq_along(states), st_vals))))
  } else if (identical(tp, "interval")) {
    as.character(sort(unique(c(0:3, st_vals))))
  } else {
    as.character(sort(unique(c(0L, 1L, st_vals))))
  }

  strict_pos <- FALSE
  min_pos_dur <- 0
  if (tp %in% c("counting", "mcounting") && nrow(obs_m)) {
    durs <- obs_m[, 2L] - obs_m[, 1L]
    durs <- durs[is.finite(durs)]
    if (length(durs) && all(durs > 0)) {
      strict_pos <- TRUE
      min_pos_dur <- min(durs)
    }
  }

  list(
    type        = tp,
    states      = states,
    colnames    = cnames,
    ncol        = ncol(m),
    status_lev  = st_levels,
    strict_pos  = strict_pos,
    min_pos_dur = min_pos_dur,
    is_asis     = inherits(x, "AsIs")
  )
}

surv_unique_name <- function(base, existing) {
  nm <- base
  while (nm %in% existing) nm <- paste0(nm, "_")
  nm
}

# Unpack all Surv columns in `synth_cols` into hidden atomic columns.
# Status factor precedes numeric time/duration so trees condition time on
# censoring/event status by default.
surv_prepare_table <- function(data, synth_cols) {
  surv_cols <- synth_cols[vapply(synth_cols, function(v) is_surv(data[[v]]), logical(1))]
  if (!length(surv_cols)) {
    return(list(
      data       = data,
      synth_cols = synth_cols,
      active     = FALSE,
      surv_cols  = character(0),
      specs      = list(),
      col_map    = list()
    ))
  }

  df <- data
  specs <- stats::setNames(vector("list", length(surv_cols)), surv_cols)
  col_map <- stats::setNames(vector("list", length(surv_cols)), surv_cols)
  new_order <- character(0)
  used_names <- names(df)

  for (v in synth_cols) {
    if (!(v %in% surv_cols)) {
      new_order <- c(new_order, v)
      next
    }
    x <- df[[v]]
    sp <- surv_spec(x)
    m <- unclass(x)
    na_rows <- surv_is_na(x)
    specs[[v]] <- sp

    if (sp$ncol == 2L) {
      st_nm <- surv_unique_name(paste0(".surv_", v, "_status"), used_names)
      tm_nm <- surv_unique_name(paste0(".surv_", v, "_time"), c(used_names, st_nm))
      used_names <- c(used_names, st_nm, tm_nm)

      st_chr <- as.character(as.integer(round(m[, 2L])))
      st_chr[na_rows] <- NA_character_
      tm_num <- as.numeric(m[, 1L])
      tm_num[na_rows] <- NA_real_

      df[[st_nm]] <- factor(st_chr, levels = sp$status_lev)
      df[[tm_nm]] <- tm_num
      col_map[[v]] <- list(kind = "2col", status = st_nm, time = tm_nm,
                           num_roles = c(time = tm_nm))
      new_order <- c(new_order, st_nm, tm_nm)
    } else if (sp$type %in% c("counting", "mcounting")) {
      a_nm  <- surv_unique_name(paste0(".surv_", v, "_start"), used_names)
      st_nm <- surv_unique_name(paste0(".surv_", v, "_status"), c(used_names, a_nm))
      d_nm  <- surv_unique_name(paste0(".surv_", v, "_dur"), c(used_names, a_nm, st_nm))
      used_names <- c(used_names, a_nm, st_nm, d_nm)

      start_v <- as.numeric(m[, 1L]); start_v[na_rows] <- NA_real_
      dur_v   <- pmax(0, as.numeric(m[, 2L]) - as.numeric(m[, 1L])); dur_v[na_rows] <- NA_real_
      st_chr  <- as.character(as.integer(round(m[, 3L]))); st_chr[na_rows] <- NA_character_

      df[[a_nm]]  <- start_v
      df[[st_nm]] <- factor(st_chr, levels = sp$status_lev)
      df[[d_nm]]  <- dur_v
      col_map[[v]] <- list(kind = "counting", start = a_nm, status = st_nm, dur = d_nm,
                           num_roles = c(start = a_nm, dur = d_nm))
      new_order <- c(new_order, a_nm, st_nm, d_nm)
    } else if (identical(sp$type, "interval")) {
      st_nm <- surv_unique_name(paste0(".surv_", v, "_status"), used_names)
      t1_nm <- surv_unique_name(paste0(".surv_", v, "_time1"), c(used_names, st_nm))
      g_nm  <- surv_unique_name(paste0(".surv_", v, "_gap"), c(used_names, st_nm, t1_nm))
      used_names <- c(used_names, st_nm, t1_nm, g_nm)

      st_int <- as.integer(round(m[, 3L]))
      t1_v   <- as.numeric(m[, 1L]); t1_v[na_rows] <- NA_real_
      t2_v   <- as.numeric(m[, 2L])
      gap_v  <- ifelse(!is.na(st_int) & st_int == 3L, pmax(0, t2_v - t1_v), 0)
      gap_v[na_rows] <- NA_real_
      st_chr <- as.character(st_int); st_chr[na_rows] <- NA_character_

      df[[st_nm]] <- factor(st_chr, levels = sp$status_lev)
      df[[t1_nm]] <- t1_v
      df[[g_nm]]  <- gap_v
      col_map[[v]] <- list(kind = "interval", status = st_nm, time1 = t1_nm, gap = g_nm,
                           num_roles = c(time1 = t1_nm, gap = g_nm))
      new_order <- c(new_order, st_nm, t1_nm, g_nm)
    } else {
      # Generic 3-col Surv fallback
      c1_nm <- surv_unique_name(paste0(".surv_", v, "_c1"), used_names)
      c2_nm <- surv_unique_name(paste0(".surv_", v, "_c2"), c(used_names, c1_nm))
      st_nm <- surv_unique_name(paste0(".surv_", v, "_status"), c(used_names, c1_nm, c2_nm))
      used_names <- c(used_names, c1_nm, c2_nm, st_nm)

      c1_v <- as.numeric(m[, 1L]); c1_v[na_rows] <- NA_real_
      c2_v <- as.numeric(m[, 2L]); c2_v[na_rows] <- NA_real_
      st_chr <- as.character(as.integer(round(m[, 3L]))); st_chr[na_rows] <- NA_character_

      df[[c1_nm]] <- c1_v
      df[[c2_nm]] <- c2_v
      df[[st_nm]] <- factor(st_chr, levels = sp$status_lev)
      col_map[[v]] <- list(kind = "3col", c1 = c1_nm, c2 = c2_nm, status = st_nm,
                           num_roles = c(c1 = c1_nm, c2 = c2_nm))
      new_order <- c(new_order, c1_nm, c2_nm, st_nm)
    }
    df[[v]] <- NULL
  }

  list(
    data       = df,
    synth_cols = new_order,
    active     = TRUE,
    surv_cols  = surv_cols,
    specs      = specs,
    col_map    = col_map
  )
}

# Reconstruct exact survival::Surv matrices from hidden atomic columns.
surv_restore_table <- function(syn, sprep) {
  if (!isTRUE(sprep$active)) return(syn)
  n <- nrow(syn)

  for (v in sprep$surv_cols) {
    sp <- sprep$specs[[v]]
    cm <- sprep$col_map[[v]]

    if (identical(cm$kind, "2col")) {
      tm <- as.numeric(syn[[cm$time]])
      st <- suppressWarnings(as.numeric(as.character(syn[[cm$status]])))
      na_r <- is.na(tm) | is.na(st)
      tm[na_r] <- NA_real_; st[na_r] <- NA_real_
      mat <- cbind(tm, st)
      syn[[cm$status]] <- NULL
      syn[[cm$time]] <- NULL
    } else if (identical(cm$kind, "counting")) {
      a  <- as.numeric(syn[[cm$start]])
      dr <- pmax(0, as.numeric(syn[[cm$dur]]))
      if (isTRUE(sp$strict_pos)) {
        eps <- if (is.finite(sp$min_pos_dur) && sp$min_pos_dur > 0) sp$min_pos_dur else 1e-6
        dr <- ifelse(!is.na(dr) & dr <= 0, eps, dr)
      }
      b  <- a + dr
      st <- suppressWarnings(as.numeric(as.character(syn[[cm$status]])))
      na_r <- is.na(a) | is.na(b) | is.na(st)
      a[na_r] <- NA_real_; b[na_r] <- NA_real_; st[na_r] <- NA_real_
      mat <- cbind(a, b, st)
      syn[[cm$start]] <- NULL
      syn[[cm$status]] <- NULL
      syn[[cm$dur]] <- NULL
    } else if (identical(cm$kind, "interval")) {
      st <- suppressWarnings(as.numeric(as.character(syn[[cm$status]])))
      t1 <- as.numeric(syn[[cm$time1]])
      gp <- pmax(0, as.numeric(syn[[cm$gap]]))
      t2 <- ifelse(!is.na(st) & st == 3, t1 + gp, 1)
      na_r <- is.na(st) | is.na(t1) | (!is.na(st) & st == 3 & is.na(gp))
      t1[na_r] <- NA_real_; t2[na_r] <- NA_real_; st[na_r] <- NA_real_
      mat <- cbind(t1, t2, st)
      syn[[cm$status]] <- NULL
      syn[[cm$time1]] <- NULL
      syn[[cm$gap]] <- NULL
    } else {
      c1 <- as.numeric(syn[[cm$c1]])
      c2 <- as.numeric(syn[[cm$c2]])
      st <- suppressWarnings(as.numeric(as.character(syn[[cm$status]])))
      na_r <- is.na(c1) | is.na(c2) | is.na(st)
      c1[na_r] <- NA_real_; c2[na_r] <- NA_real_; st[na_r] <- NA_real_
      mat <- cbind(c1, c2, st)
      syn[[cm$c1]] <- NULL
      syn[[cm$c2]] <- NULL
      syn[[cm$status]] <- NULL
    }

    if (n == 0L) mat <- matrix(numeric(0), nrow = 0L, ncol = sp$ncol)
    colnames(mat) <- sp$colnames
    attr(mat, "type") <- sp$type
    if (!is.null(sp$states)) attr(mat, "states") <- sp$states
    class(mat) <- if (isTRUE(sp$is_asis)) c("AsIs", "Surv") else "Surv"
    syn[[v]] <- mat
  }

  syn
}

# Lightweight Surv -> numeric/factor unpacker for pmse_diagnostics().
surv_unpack_df <- function(df, vars) {
  out <- df[vars]
  for (v in vars) {
    if (!is_surv(out[[v]])) next
    m <- unclass(out[[v]])
    na_r <- surv_is_na(out[[v]])
    sp <- surv_spec(out[[v]])
    tm <- as.numeric(m[, if (sp$ncol == 3L) 2L else 1L])
    tm[na_r] <- NA_real_
    st <- as.character(as.integer(round(m[, sp$ncol])))
    st[na_r] <- NA_character_
    out[[paste0(v, "_time")]] <- tm
    out[[paste0(v, "_status")]] <- factor(st, levels = sp$status_lev)
    out[[v]] <- NULL
  }
  out
}

# Map original Surv column names back from unpacked hidden column names (for
# synth_result metadata / visit_sequence).
surv_reported_names <- function(cols, sprep) {
  if (!isTRUE(sprep$active)) return(cols)
  rev_map <- list()
  for (v in sprep$surv_cols) {
    cm <- sprep$col_map[[v]]
    hidden <- unlist(cm[setdiff(names(cm), c("kind", "num_roles"))], use.names = FALSE)
    for (h in hidden) rev_map[[h]] <- v
  }
  out <- character(0)
  for (c_nm in cols) {
    mapped <- if (!is.null(rev_map[[c_nm]])) rev_map[[c_nm]] else c_nm
    if (!(mapped %in% out)) out <- c(out, mapped)
  }
  out
}

# Expand dp$bounds[[surv_col]] (either c(lo, hi) or named list of component
# bounds) onto hidden numeric component column names. Leaves missing bounds
# absent so domain = "public" still fails closed.
dp_expand_surv_bounds <- function(dp, sprep) {
  if (!isTRUE(sprep$active) || is.null(dp$bounds)) return(dp)
  bnew <- dp$bounds
  for (v in sprep$surv_cols) {
    bv <- bnew[[v]]
    if (is.null(bv)) next
    roles <- sprep$col_map[[v]]$num_roles
    if (is.numeric(bv) && length(bv) == 2L && is.null(names(bv))) {
      # Shared numeric range c(lo, hi) applies to time/start/time1; dur/gap get c(0, hi - lo)
      span <- max(bv[2L] - bv[1L], 1)
      for (rname in names(roles)) {
        hname <- roles[[rname]]
        if (rname %in% c("dur", "gap")) {
          bnew[[hname]] <- c(0, span)
        } else {
          bnew[[hname]] <- bv
        }
      }
      bnew[[v]] <- NULL
    } else if (is.list(bv)) {
      for (rname in intersect(names(bv), names(roles))) {
        bnew[[roles[[rname]]]] <- bv[[rname]]
      }
      bnew[[v]] <- NULL
    }
  }
  dp$bounds <- bnew
  dp
}

# Pure base-R Kaplan-Meier survival curve estimator for right-censored data.
km_curve_points <- function(time, status) {
  ok <- is.finite(time) & !is.na(status)
  t <- as.numeric(time[ok])
  d <- as.integer(status[ok] > 0)
  if (!length(t)) return(list(time = numeric(0), surv = numeric(0)))
  ev_times <- sort(unique(t[d == 1L]))
  if (!length(ev_times)) return(list(time = sort(unique(t)), surv = rep(1, length(unique(t)))))
  surv_vals <- numeric(length(ev_times))
  s <- 1
  for (i in seq_along(ev_times)) {
    ti <- ev_times[i]
    n_risk <- sum(t >= ti)
    d_i <- sum(t == ti & d == 1L)
    if (n_risk > 0L) s <- s * (1 - d_i / n_risk)
    surv_vals[i] <- s
  }
  list(time = ev_times, surv = surv_vals)
}

# Max absolute difference between two Kaplan-Meier curves over the union of
# event times (0 if both have zero events, NA if either is empty).
km_curve_gap <- function(sr, ss) {
  mr <- unclass(sr); ms <- unclass(ss)
  nr <- !surv_is_na(sr); ns <- !surv_is_na(ss)
  if (!any(nr) || !any(ns)) return(NA_real_)
  spr <- surv_spec(sr)
  tcol <- if (spr$ncol == 3L) 2L else 1L
  scol <- spr$ncol
  kr <- km_curve_points(mr[nr, tcol], mr[nr, scol])
  ks <- km_curve_points(ms[ns, tcol], ms[ns, scol])
  grid <- sort(unique(c(kr$time, ks$time)))
  if (!length(grid)) return(0)
  eval_step <- function(k, g) {
    if (!length(k$time)) return(rep(1, length(g)))
    idx <- findInterval(g, k$time)
    ifelse(idx == 0L, 1, k$surv[idx])
  }
  max(abs(eval_step(kr, grid) - eval_step(ks, grid)))
}
