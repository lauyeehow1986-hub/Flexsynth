# Internal: build a discrete domain for DP marginal synthesis, and enforce the
# per-person contribution bound. Not exported.
#
# DP marginals live over a discrete grid. Numeric variables are cut into
# equal-width bins; categorical variables use their level set. Each column's
# domain object knows how to encode real values to integer cell indices and how
# to decode synthetic indices back to typed values.

# Resolve the single-table (flat / longitudinal) per-person row cap from a
# dp_control. A named per-table cap is only meaningful for linked DP, so reject
# it here with a clear message rather than letting a vector leak into `cap`.
dp_scalar_cap <- function(dp) {
  mrp <- dp$max_rows_per_person
  if (is.null(mrp)) return(1L)
  if (!is.null(names(mrp)) || length(mrp) != 1L) {
    stop(paste0("A named per-table `max_rows_per_person` is only for linked DP ",
                "(synth_linked()); pass a single positive integer to synth()."),
         call. = FALSE)
  }
  as.integer(mrp)
}

# Subsample each person's rows down to at most `cap`, so one person changes any
# marginal by at most `cap`. Returns the capped data and the number of rows
# dropped. Rows are chosen at random within each over-cap person.
dp_contribution_bound <- function(data, id, cap) {
  gid <- data[[id]]
  idx <- seq_len(nrow(data))
  groups <- split(idx, gid, drop = TRUE)
  over <- lengths(groups) > cap
  if (!any(over)) return(list(data = data, dropped = 0L))
  keep <- unlist(lapply(groups, function(rows) {
    if (length(rows) <= cap) rows
    else rows[sort(sample.int(length(rows), cap))]
  }), use.names = FALSE)
  keep <- sort(keep)
  list(data = data[keep, , drop = FALSE], dropped = nrow(data) - length(keep))
}

# Classify columns and enforce the Track B domain contract (fail-closed on
# unrecognised S3 classes under rigorous domains).
dp_classify_columns <- function(cdata, vars, dp, table = NULL,
                                allow_char_setunion = FALSE) {
  prefix <- if (is.null(table)) "" else sprintf("table '%s': ", table)

  bad_cols <- character(0)
  bad_cls  <- character(0)
  for (v in vars) {
    col <- cdata[[v]]
    ok <- (is.numeric(col) && !is.object(col)) ||
      is_temporal(col) ||
      is.factor(col) ||
      (is.logical(col) && !is.object(col)) ||
      (is.character(col) && !is.object(col))
    if (!ok) {
      bad_cols <- c(bad_cols, v)
      bad_cls  <- c(bad_cls, paste(class(col), collapse = "/"))
    }
  }
  if (dp$domain %in% c("public", "dp") && length(bad_cols)) {
    stop(sprintf(paste0(
      "DP synthesis with domain = \"%s\" (%s) does not support column(s) %s ",
      "of class %s. Convert to numeric, Date/POSIXct/difftime/hms, factor, or logical."),
      dp$domain, if (nzchar(prefix)) trimws(prefix) else "flat/longitudinal",
      paste(bad_cols, collapse = ", "),
      paste(unique(bad_cls), collapse = ", ")), call. = FALSE)
  }

  is_num  <- vapply(vars, function(v) is.numeric(cdata[[v]]) && !is.object(cdata[[v]]), logical(1))
  is_temp <- vapply(vars, function(v) is_temporal(cdata[[v]]), logical(1))
  is_char <- vapply(vars, function(v) is.character(cdata[[v]]) && !is.object(cdata[[v]]), logical(1))

  ordered_vars <- vars[is_num | is_temp]
  char_vars    <- vars[is_char]

  if (length(char_vars)) {
    if (!allow_char_setunion && dp$domain %in% c("dp", "public")) {
      stop(sprintf(paste0(
        "DP synthesis with domain = \"%s\" (%s) needs a public category set for %s: ",
        "convert the character column(s) to factors (with their full `levels`), ",
        "or use domain = \"data\" (not accounted)."),
        dp$domain, if (nzchar(prefix)) trimws(prefix) else "longitudinal",
        paste(char_vars, collapse = ", ")), call. = FALSE)
    }
    if (allow_char_setunion && dp$domain == "public") {
      stop(sprintf(paste0(
        "DP synthesis with domain = \"public\" needs a public category set for %s: ",
        "convert the character column(s) to factors (with their full `levels`)."),
        paste(char_vars, collapse = ", ")), call. = FALSE)
    }
    if (allow_char_setunion && dp$domain == "dp" && dp$delta <= 0) {
      stop(sprintf(paste0(
        "DP set-union discovery of the category set for %s needs delta > 0 ",
        "(a pure-epsilon threshold cannot hide a lone category's presence): set ",
        "delta > 0, or convert the character column(s) to factors with public ",
        "`levels`, or use domain = \"data\" (not accounted)."),
        paste(char_vars, collapse = ", ")), call. = FALSE)
    }
  }

  has_bound <- vapply(ordered_vars, function(v) !is.null(dp$bounds[[v]]), logical(1))
  missing_bound <- ordered_vars[!has_bound]
  if (dp$domain == "public" && length(missing_bound)) {
    stop(sprintf(paste0(
      "%sdomain = \"public\" requires `bounds` for every numeric (or temporal) ",
      "variable; missing: %s. Supply public ranges, or use the default ",
      "domain = \"dp\" to estimate them privately."),
      prefix, paste(missing_bound, collapse = ", ")), call. = FALSE)
  }

  list(
    ordered_vars  = ordered_vars,
    numeric_vars  = vars[is_num],
    temporal_vars = vars[is_temp],
    char_vars     = char_vars,
    missing_bound = missing_bound
  )
}

# Helper: does column `col` get a reserved NA bin under `dp$na_handling`?
dp_col_uses_na_bin <- function(dp, col) {
  nh <- dp$na_handling
  if (is.null(nh) || identical(nh, "clamp")) return(FALSE)
  if (identical(nh, "bin")) return(TRUE)
  is.character(nh) && col %in% nh
}

# Build the domain object for one column. `levels` supplies a DP-discovered
# category set for a character column (from dp_discover_categories); an "(other)"
# catch-all cell is appended so undiscovered categories have a home. When
# `na_bin = TRUE`, a reserved `na_cell = n_obs + 1L` is appended so missing
# values are modelled privately and decoded back to typed NAs.
dp_domain_column <- function(v, nbin, bound = NULL, levels = NULL,
                             na_bin = FALSE) {
  if (is_temporal(v)) {
    spec <- temporal_spec(v)
    num  <- temporal_to_numeric(v)
    if (!is.null(bound)) {
      bnum <- temporal_bound_to_numeric(bound, spec)
      lo <- bnum[1L]; hi <- bnum[2L]; derived <- FALSE
    } else {
      rng <- suppressWarnings(range(num, na.rm = TRUE))
      lo <- rng[1L]; hi <- rng[2L]; derived <- TRUE
    }
    if (!is.finite(lo) || !is.finite(hi) || lo == hi) {
      lo <- if (is.finite(lo)) lo else 0
      hi <- lo + 1
      edges <- c(lo, hi)
    } else {
      edges <- seq(lo, hi, length.out = nbin + 1L)
    }
    n_obs <- length(edges) - 1L
    na_cell <- if (isTRUE(na_bin)) n_obs + 1L else NULL
    list(kind = "temporal", spec = spec, lo = lo, hi = hi,
         edges = edges, n_obs = n_obs, na_cell = na_cell,
         nbin = n_obs + as.integer(isTRUE(na_bin)), derived = derived)
  } else if (is.numeric(v) && !is.object(v)) {
    vf <- v[!is.na(v)]
    is_int <- is.integer(v) || (length(vf) > 0L &&
      all(is.finite(vf) & vf == round(vf) & abs(vf) <= .Machine$integer.max))
    if (!is.null(bound)) {
      lo <- bound[1L]; hi <- bound[2L]; derived <- FALSE
    } else {
      rng <- suppressWarnings(range(v, na.rm = TRUE))
      lo <- rng[1L]; hi <- rng[2L]; derived <- TRUE
    }
    if (!is.finite(lo) || !is.finite(hi) || lo == hi) {
      # Degenerate / constant column: a single cell holding the value.
      lo <- if (is.finite(lo)) lo else 0
      hi <- lo + 1
      edges <- c(lo, hi)
    } else {
      edges <- seq(lo, hi, length.out = nbin + 1L)
    }
    n_obs <- length(edges) - 1L
    na_cell <- if (isTRUE(na_bin)) n_obs + 1L else NULL
    list(kind = "numeric", is_integer = is_int, lo = lo, hi = hi,
         edges = edges, n_obs = n_obs, na_cell = na_cell,
         nbin = n_obs + as.integer(isTRUE(na_bin)), derived = derived)
  } else if (is.factor(v)) {
    lv <- levels(v)
    n_obs <- length(lv)
    na_cell <- if (isTRUE(na_bin)) n_obs + 1L else NULL
    list(kind = "factor", levels = lv, ordered = is.ordered(v),
         n_obs = n_obs, na_cell = na_cell,
         nbin = n_obs + as.integer(isTRUE(na_bin)), derived = FALSE)
  } else if (is.logical(v)) {
    n_obs <- 2L
    na_cell <- if (isTRUE(na_bin)) 3L else NULL
    list(kind = "logical", levels = c("FALSE", "TRUE"),
         n_obs = n_obs, na_cell = na_cell,
         nbin = n_obs + as.integer(isTRUE(na_bin)), derived = FALSE)
  } else if (!is.null(levels)) {
    # DP-discovered character domain: the private level set plus an "(other)"
    # catch-all for undiscovered categories. Public (accounted), so not derived.
    lv <- c(as.character(levels), "(other)")
    n_obs <- length(lv)
    na_cell <- if (isTRUE(na_bin)) n_obs + 1L else NULL
    list(kind = "character", levels = lv, n_obs = n_obs, na_cell = na_cell,
         nbin = n_obs + as.integer(isTRUE(na_bin)), derived = FALSE,
         other_cell = n_obs)
  } else {
    lv <- sort(unique(as.character(v[!is.na(v)])))
    n_obs <- length(lv)
    na_cell <- if (isTRUE(na_bin)) n_obs + 1L else NULL
    list(kind = "character", levels = lv, n_obs = n_obs, na_cell = na_cell,
         nbin = n_obs + as.integer(isTRUE(na_bin)), derived = TRUE)
  }
}

# Estimate one quantile of `x` under the exponential mechanism, clamp-free: the
# output is one of the observed values, chosen with probability proportional to
# exp(eps_q * u / (2 * cap)) where the utility u = -|rank - target| favours the
# value whose rank is closest to `prob * n`. This is eps_q-DP at person
# sensitivity `cap` (adding / removing one person's <= cap rows shifts any rank
# by at most cap). Using an inner quantile (small `prob`, or 1 - small) rather
# than the exact extreme keeps a lone outlier from dominating the choice; values
# beyond the returned edge are clamped into the end bin by dp_encode().
dp_exp_quantile <- function(x, prob, eps_q, cap) {
  if (is_temporal(x)) x <- temporal_to_numeric(x)
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0L) return(NA_real_)
  if (n == 1L) return(x[1L])
  xs <- sort(x)
  target <- prob * n
  u <- -abs(seq_len(n) - target)              # rank utility per sorted value
  logw <- (eps_q * u) / (2 * cap)
  logw <- logw - max(logw)                    # stabilise before exp()
  xs[sample.int(n, 1L, prob = exp(logw))]
}

# Inner tail probability used to estimate a numeric variable's working range
# under DP. The 5th / 95th percentiles are robust to a single extreme record;
# values outside are clamped into the end bins.
DP_DOMAIN_ALPHA <- 0.05

# DP-estimate public-style bin edges c(lo, hi) for one numeric variable, at a
# per-query budget of `eps_q` (two queries: the lower and upper inner quantile).
# Guarantees lo < hi so seq() produces valid edges.
dp_estimate_bounds <- function(x, eps_q, cap) {
  lo <- dp_exp_quantile(x, DP_DOMAIN_ALPHA, eps_q, cap)
  hi <- dp_exp_quantile(x, 1 - DP_DOMAIN_ALPHA, eps_q, cap)
  b <- sort(c(lo, hi))
  if (!all(is.finite(b)) || b[1L] == b[2L]) {
    lo <- if (is.finite(b[1L])) b[1L] else 0
    b <- c(lo, lo + 1)
  }
  b
}

# DP set-union: privately discover the category set of a character column via a
# stability histogram. Each present category's count gets Laplace(cap / eps_op)
# noise; a category is kept only if its noisy count clears a threshold that hides
# any category a single person (contributing <= cap rows) could have created:
#   tau = cap + (cap / eps_op) * log(C * cap / (2 * delta_cat))
# where `C` is the number of character columns sharing the `delta_cat` budget (the
# union bound runs over those columns and over the <= cap categories one person can
# seed in a column). This is (eps_op, delta_cat)-DP by the standard unknown-domain
# histogram argument. Returns the surviving levels, sorted; NA is dropped. Needs
# delta_cat > 0 (a threshold cannot hide a lone category's presence at delta = 0).
dp_discover_categories <- function(x, eps_op, delta_cat, C, cap) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(character(0))
  tab <- table(x)
  counts <- as.numeric(tab)
  noisy <- counts + rlaplace(length(counts), scale = cap / eps_op)
  tau <- cap + (cap / eps_op) * log((C * cap) / (2 * delta_cat))
  sort(names(tab)[noisy >= tau])
}

# Build the full domain (a named list of column-domain objects) for `vars`.
# `est_bounds` supplies DP-estimated numeric ranges (from dp_estimate_bounds);
# together with the public `dp$bounds` these cover every numeric variable in the
# rigorous modes. A warning fires only in the legacy `domain = "data"` mode,
# where some edges are still read from the data and left out of the accounting.
dp_build_domain <- function(data, vars, dp, est_bounds = NULL, est_levels = NULL) {
  dom <- stats::setNames(vector("list", length(vars)), vars)
  for (v in vars) {
    bound <- dp$bounds[[v]]
    if (is.null(bound)) bound <- est_bounds[[v]]
    dom[[v]] <- dp_domain_column(data[[v]], dp$bins, bound, est_levels[[v]],
                                 na_bin = dp_col_uses_na_bin(dp, v))
  }
  derived <- vapply(dom, function(d) isTRUE(d$derived), logical(1))
  if (any(derived)) {
    warning(sprintf(
      paste0("DP: bin edges / category sets for %s were derived from the data. ",
             "These are not included in the (epsilon, delta) accounting; supply ",
             "`bounds` (and factor levels) from public knowledge, or use the ",
             "default `domain = \"dp\"`, for a fully accounted release."),
      paste(names(dom)[derived], collapse = ", ")), call. = FALSE)
  }
  dom
}

# Encode a column's values to integer cell indices in 1..nbin (clamped, or
# routed to `col_dom$na_cell` when a reserved NA bin is active).
dp_encode <- function(col_dom, v) {
  n_obs <- col_dom$n_obs %||% col_dom$nbin
  has_na_bin <- !is.null(col_dom$na_cell)
  if (col_dom$kind %in% c("numeric", "temporal")) {
    x <- if (col_dom$kind == "temporal") temporal_to_numeric(v) else as.numeric(v)
    is_na_in <- is.na(x)
    x_fill <- x
    x_fill[is_na_in] <- col_dom$lo
    x_fill <- pmin(pmax(x_fill, col_dom$lo), col_dom$hi)
    code <- findInterval(x_fill, col_dom$edges, rightmost.closed = TRUE,
                         all.inside = TRUE)
    code <- as.integer(pmin(pmax(code, 1L), n_obs))
    if (has_na_bin && any(is_na_in)) code[is_na_in] <- as.integer(col_dom$na_cell)
    code
  } else {
    is_na_in <- is.na(v)
    key <- if (col_dom$kind == "logical") as.character(as.logical(v))
           else as.character(v)
    code <- match(key, col_dom$levels)
    # Non-NA unseen -> "(other)" catch-all for DP-discovered character domains,
    # else cell 1L (when n_obs >= 1L).
    unseen <- if (!is.null(col_dom$other_cell)) col_dom$other_cell else 1L
    code[is.na(code)] <- unseen
    if (has_na_bin && any(is_na_in)) code[is_na_in] <- as.integer(col_dom$na_cell)
    as.integer(code)
  }
}

# Decode integer cell indices back to typed values. Numeric cells draw a value
# uniformly within the bin (rounded for integer columns). Reserved NA cells
# decode back to typed NA values.
dp_decode <- function(col_dom, codes) {
  n <- length(codes)
  has_na_bin <- !is.null(col_dom$na_cell)
  is_na <- if (has_na_bin) !is.na(codes) & codes == col_dom$na_cell else logical(n)
  safe_codes <- if (has_na_bin && any(is_na)) {
    sc <- codes
    sc[is_na] <- 1L
    sc
  } else {
    codes
  }

  if (col_dom$kind == "temporal") {
    val <- rep(NA_real_, n)
    obs <- !is_na
    if (any(obs)) {
      sc_obs <- safe_codes[obs]
      lo <- col_dom$edges[sc_obs]
      hi <- col_dom$edges[sc_obs + 1L]
      v_obs <- stats::runif(length(sc_obs), lo, hi)
      v_obs <- snap_to_quantum(v_obs, col_dom$spec$quantum)
      val[obs] <- pmin(pmax(v_obs, col_dom$lo), col_dom$hi)
    }
    temporal_from_numeric(val, col_dom$spec, snap = FALSE)
  } else if (col_dom$kind == "numeric") {
    val <- rep(NA_real_, n)
    obs <- !is_na
    if (any(obs)) {
      sc_obs <- safe_codes[obs]
      lo <- col_dom$edges[sc_obs]
      hi <- col_dom$edges[sc_obs + 1L]
      v_obs <- stats::runif(length(sc_obs), lo, hi)
      if (col_dom$is_integer) {
        v_obs <- round(v_obs)
        v_obs <- pmin(pmax(v_obs, round(col_dom$lo)), round(col_dom$hi))
      }
      val[obs] <- v_obs
    }
    if (col_dom$is_integer &&
        is.finite(col_dom$lo) && is.finite(col_dom$hi) &&
        col_dom$lo >= -.Machine$integer.max && col_dom$hi <= .Machine$integer.max) {
      storage.mode(val) <- "integer"
    }
    val
  } else if (col_dom$kind == "logical") {
    out <- col_dom$levels[safe_codes] == "TRUE"
    if (has_na_bin && any(is_na)) out[is_na] <- NA
    out
  } else if (col_dom$kind == "factor") {
    if (!length(col_dom$levels)) {
      return(factor(rep(NA_character_, n), levels = character(0),
                    ordered = isTRUE(col_dom$ordered)))
    }
    out <- factor(col_dom$levels[safe_codes], levels = col_dom$levels,
                  ordered = isTRUE(col_dom$ordered))
    if (has_na_bin && any(is_na)) out[is_na] <- NA
    out
  } else {
    if (!length(col_dom$levels)) return(rep(NA_character_, n))
    out <- col_dom$levels[safe_codes]
    if (has_na_bin && any(is_na)) out[is_na] <- NA_character_
    out
  }
}
