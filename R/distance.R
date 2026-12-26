# Mixed-type (Gower-style) distance helpers used by the disclosure-risk
# diagnostics. Not exported.

# Learn per-column scaling from a reference frame: numeric columns are scaled by
# their observed range, categorical columns compared by (in)equality.
distance_scales <- function(ref, vars) {
  stats::setNames(lapply(vars, function(v) {
    x <- ref[[v]]
    if (is_surv(x)) {
      m <- unclass(x)
      sp <- surv_spec(x)
      tcol <- if (sp$ncol == 3L) 2L else 1L
      tv <- as.numeric(m[, tcol])
      tv[surv_is_na(x)] <- NA_real_
      rng <- suppressWarnings(diff(range(tv, na.rm = TRUE)))
      list(type = "survival", temporal = FALSE, tcol = tcol, scol = sp$ncol,
           range = if (is.finite(rng) && rng > 0) rng else 1)
    } else if (is_ordered_continuous(x)) {
      xv <- if (is_temporal(x)) temporal_to_numeric(x) else as.numeric(x)
      rng <- suppressWarnings(diff(range(xv, na.rm = TRUE)))
      list(type = "numeric", temporal = is_temporal(x),
           range = if (is.finite(rng) && rng > 0) rng else 1)
    } else {
      list(type = "categorical", temporal = FALSE)
    }
  }), vars)
}

# For each row of `a`, the minimum Gower distance to any row of `b`.
# `exclude_self = TRUE` (used only when `a` and `b` are the same frame) ignores
# the trivial zero-distance match of a row to itself.
nn_distance <- function(a, b, vars, scales, exclude_self = FALSE) {
  nb <- nrow(b)
  p  <- length(vars)
  out <- numeric(nrow(a))
  bcols <- lapply(seq_along(vars), function(j) {
    col <- b[[vars[j]]]
    if (isTRUE(scales[[j]]$temporal)) temporal_to_numeric(col)
    else if (identical(scales[[j]]$type, "numeric")) as.numeric(col)
    else col
  })
  acols <- lapply(seq_along(vars), function(j) {
    col <- a[[vars[j]]]
    if (isTRUE(scales[[j]]$temporal)) temporal_to_numeric(col)
    else if (identical(scales[[j]]$type, "numeric")) as.numeric(col)
    else col
  })
  for (i in seq_len(nrow(a))) {
    di <- numeric(nb)
    for (j in seq_len(p)) {
      s  <- scales[[j]]
      av <- acols[[j]][i]
      bv <- bcols[[j]]
      if (identical(s$type, "survival")) {
        am <- unclass(acols[[j]]); bm <- unclass(bcols[[j]])
        at <- as.numeric(am[i, s$tcol]); bt <- as.numeric(bm[, s$tcol])
        ast <- am[i, s$scol]; bst <- bm[, s$scol]
        dt <- pmin(abs(bt - at) / s$range, 1)
        ds <- as.numeric(bst != ast)
        dj <- 0.5 * dt + 0.5 * ds
      } else if (identical(s$type, "numeric")) {
        dj <- abs(bv - av) / s$range
      } else {
        dj <- as.numeric(as.character(bv) != as.character(av))
      }
      dj[is.na(dj)] <- 1                 # NA / mismatch counts as max distance
      di <- di + dj
    }
    di <- di / p
    if (exclude_self) di[i] <- Inf
    out[i] <- min(di)
  }
  out
}

# Rank-based (Mann-Whitney) AUC of `score` separating positives from negatives.
# Larger score should indicate a positive. Returns 0.5 when uninformative.
auc_mw <- function(score, positive) {
  positive <- as.logical(positive)
  np <- sum(positive)
  nn <- sum(!positive)
  if (np == 0L || nn == 0L) return(NA_real_)
  r <- rank(score)
  (sum(r[positive]) - np * (np + 1) / 2) / (np * nn)
}
