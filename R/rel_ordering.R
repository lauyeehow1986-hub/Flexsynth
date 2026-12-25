# ==============================================================================
# R/rel_ordering.R
# Automatic driver = TRUE scoring, greedy CMI foreign-key ordering, and
# sequential sibling-summary conditioning engine for flexsynth (>= 0.4.0).
# Base-R Imports only (stats, utils); zero extra mandatory dependencies.
# ==============================================================================

#' Control Parameters for Sequential Sibling-Summary Conditioning & CMI Scoring
#'
#' Configures how compact parent-level summaries from earlier sibling spokes
#' are extracted and appended to parent conditioning tables when
#' \code{rel_schema(..., sibling_bridge = "sequential")} is active, and sets
#' discretization / subsampling bounds for Miller-Madow MI/CMI estimation.
#'
#' @param max_summary_cols Positive integer; maximum number of feature-summary
#'   columns propagated per sibling spoke (in addition to count and presence
#'   indicators). Default \code{8L}.
#' @param numeric_stats Character vector of numeric/temporal summary statistics
#'   to compute per parent: subset of \code{c("mean", "max", "min", "sd", "sum")}.
#'   Default \code{c("mean", "max")}.
#' @param include_mode Logical; whether to include modal category summaries for
#'   character/factor child columns (with \code{"__NONE__"} for zero-child
#'   parents). Default \code{TRUE}.
#' @param include_entropy Logical; whether to include per-parent categorical
#'   Shannon entropy for child factor/character columns. Default \code{FALSE}.
#' @param n_bins Integer \eqn{\ge 2}; maximum equal-frequency quantile bins used
#'   by Miller-Madow mutual information / CMI estimation. Default \code{8L}.
#' @param max_levels Integer \eqn{\ge 2}; maximum distinct categorical levels
#'   retained before lumping rare levels into \code{"__OTHER__"} during MI/CMI
#'   estimation. Default \code{16L}.
#' @param max_rows Integer \eqn{\ge 50}; deterministic row subsampling cap when
#'   computing driver scores and CMI ordering on large tables. Default \code{5000L}.
#'
#' @return An S3 list of class \code{"sibling_control"}.
#' @export
sibling_control <- function(
    max_summary_cols = 8L,
    numeric_stats = c("mean", "max"),
    include_mode = TRUE,
    include_entropy = FALSE,
    n_bins = 8L,
    max_levels = 16L,
    max_rows = 5000L
) {
  max_summary_cols <- as.integer(max_summary_cols)
  n_bins <- as.integer(n_bins)
  max_levels <- as.integer(max_levels)
  max_rows <- as.integer(max_rows)

  if (is.na(max_summary_cols) || max_summary_cols < 1L) {
    stop("'max_summary_cols' must be an integer >= 1.", call. = FALSE)
  }
  valid_stats <- c("mean", "max", "min", "sd", "sum")
  numeric_stats <- unique(as.character(numeric_stats))
  bad <- setdiff(numeric_stats, valid_stats)
  if (length(bad) > 0L) {
    stop("Unsupported 'numeric_stats': ", paste(bad, collapse = ", "), call. = FALSE)
  }
  if (is.na(n_bins) || n_bins < 2L) stop("'n_bins' must be >= 2.", call. = FALSE)
  if (is.na(max_levels) || max_levels < 2L) stop("'max_levels' must be >= 2.", call. = FALSE)
  if (is.na(max_rows) || max_rows < 50L) stop("'max_rows' must be >= 50.", call. = FALSE)

  structure(
    list(
      max_summary_cols = max_summary_cols,
      numeric_stats = numeric_stats,
      include_mode = isTRUE(include_mode),
      include_entropy = isTRUE(include_entropy),
      n_bins = n_bins,
      max_levels = max_levels,
      max_rows = max_rows
    ),
    class = "sibling_control"
  )
}

# ==============================================================================
# Information-Theoretic Primitives (Miller-Madow Bias-Corrected Entropy / MI / CMI)
# ==============================================================================

.rel_is_temporal <- function(x) {
  inherits(x, c("Date", "POSIXct", "POSIXlt", "difftime", "hms"))
}

.rel_to_num <- function(x) {
  if (inherits(x, "POSIXlt")) return(as.numeric(as.POSIXct(x)))
  if (inherits(x, "difftime")) return(as.numeric(x, units = "secs"))
  as.numeric(x)
}

.discretize_vector <- function(x, n_bins = 8L, max_levels = 16L) {
  n <- length(x)
  if (n == 0L) return(character(0L))

  if (is.numeric(x) || .rel_is_temporal(x)) {
    xn <- .rel_to_num(x)
    out <- rep("__MISSING__", n)
    ok <- is.finite(xn)
    if (!any(ok)) return(out)
    vals <- xn[ok]
    uniq <- unique(vals)
    if (length(uniq) <= n_bins) {
      out[ok] <- paste0("v_", as.character(vals))
      return(out)
    }
    b_eff <- max(2L, min(as.integer(n_bins), as.integer(floor(length(vals)^(1 / 3)))))
    qs <- unique(as.numeric(stats::quantile(
      vals,
      probs = seq(0, 1, length.out = b_eff + 1L),
      names = FALSE,
      type = 7L
    )))
    if (length(qs) < 2L) {
      out[ok] <- "b_1"
    } else {
      bins <- cut(vals, breaks = qs, include.lowest = TRUE, labels = FALSE)
      out[ok] <- paste0("b_", bins)
    }
    return(out)
  }

  xc <- as.character(x)
  xc[is.na(xc)] <- "__MISSING__"
  tb <- sort(table(xc), decreasing = TRUE)
  if (length(tb) > max_levels) {
    keep <- names(tb)[seq_len(max_levels - 1L)]
    xc[!(xc %in% keep)] <- "__OTHER__"
  }
  xc
}

.encode_joint_keys <- function(vec_list) {
  if (length(vec_list) == 0L) return(character(0L))
  if (length(vec_list) == 1L) return(as.character(vec_list[[1L]]))
  encoded <- lapply(vec_list, function(v) {
    s <- as.character(v)
    paste0(nchar(s, type = "bytes"), ":", s)
  })
  do.call(paste, c(encoded, list(sep = "|")))
}

.entropy_mm <- function(x) {
  n <- length(x)
  if (n <= 1L) return(0.0)
  counts <- as.numeric(tabulate(match(x, unique(x))))
  counts <- counts[counts > 0]
  m_plus <- length(counts)
  if (m_plus <= 1L) return(0.0)
  p <- counts / n
  h_emp <- -sum(p * log(p))
  max(0.0, h_emp + (m_plus - 1.0) / (2.0 * n))
}

.mi_mm <- function(x, y, normalize = FALSE) {
  if (length(x) <= 1L || length(y) != length(x)) return(0.0)
  hx <- .entropy_mm(x)
  hy <- .entropy_mm(y)
  if (hx <= 1e-12 || hy <= 1e-12) return(0.0)
  hxy <- .entropy_mm(.encode_joint_keys(list(x, y)))
  mi <- max(0.0, hx + hy - hxy)
  if (!normalize) return(mi)
  min(1.0, mi / max(min(hx, hy), 1e-12))
}

.cmi_mm <- function(x, y, z = NULL, normalize = FALSE) {
  if (is.null(z) || length(z) == 0L) {
    return(.mi_mm(x, y, normalize = normalize))
  }
  if (length(x) <= 1L || length(y) != length(x) || length(z) != length(x)) return(0.0)
  hz   <- .entropy_mm(z)
  hxz  <- .entropy_mm(.encode_joint_keys(list(x, z)))
  hyz  <- .entropy_mm(.encode_joint_keys(list(y, z)))
  hxyz <- .entropy_mm(.encode_joint_keys(list(x, y, z)))
  cmi  <- max(0.0, hxz + hyz - hz - hxyz)
  if (!normalize) return(cmi)
  hx_z <- max(0.0, hxz - hz)
  hy_z <- max(0.0, hyz - hz)
  denom <- min(hx_z, hy_z)
  if (denom <= 1e-12) return(0.0)
  min(1.0, cmi / denom)
}

.table_discrete_signature <- function(
    df, drop_cols = character(0L), n_bins = 8L, max_levels = 16L, max_cols = 3L
) {
  n <- nrow(df)
  if (n == 0L) return(character(0L))
  cand <- setdiff(names(df), drop_cols)
  if (length(cand) == 0L) return(rep("const", n))

  disc_list <- lapply(cand, function(cn) {
    .discretize_vector(df[[cn]], n_bins = n_bins, max_levels = max_levels)
  })
  ent <- vapply(disc_list, .entropy_mm, numeric(1L))
  keep <- order(ent, decreasing = TRUE)
  keep <- keep[ent[keep] > 1e-8]
  if (length(keep) == 0L) return(rep("const", n))
  keep <- keep[seq_len(min(length(keep), as.integer(max_cols)))]

  sig <- .encode_joint_keys(disc_list[keep])
  .discretize_vector(sig, n_bins = n_bins, max_levels = max_levels)
}

# ==============================================================================
# Pillar 1: Automatic driver = TRUE Scoring for Multi-Parent Child Tables
# ==============================================================================

#' Score Candidate Foreign Keys to Select the Cardinality Driver (`driver = TRUE`)
#'
#' @param child_name Character; name of the child table.
#' @param tables Named list of \code{data.frame} tables.
#' @param fks List of incoming normalized \code{\link{rel_fk}} specs for
#'   \code{child_name}.
#' @param roles Named list/character vector of table roles
#'   (\code{"entity"}, \code{"fact"}, \code{"bridge"}, \code{"lookup"}).
#' @param pk Named list of primary key column names per table.
#' @param control A \code{\link{sibling_control}} object.
#'
#' @return A \code{data.frame} with one row per incoming FK, sorted descending
#'   by \code{driver_score}, including logical \code{selected_driver} and
#'   \code{driver_source}.
#' @export
score_driver_fks <- function(child_name, tables, fks, roles, pk, control = sibling_control()) {
  if (length(fks) == 0L) return(data.frame())

  child_df <- tables[[child_name]]
  n_c <- nrow(child_df)
  fk_cols_all <- unique(vapply(fks, `[[`, character(1L), "fk"))
  child_attr_cols <- setdiff(names(child_df), unique(c(as.character(pk[[child_name]]), fk_cols_all)))

  c_idx <- if (n_c > control$max_rows) {
    unique(as.integer(round(seq(1, n_c, length.out = control$max_rows))))
  } else {
    seq_len(n_c)
  }
  child_sub <- child_df[c_idx, , drop = FALSE]
  child_disc <- lapply(child_attr_cols, function(cn) {
    .discretize_vector(child_sub[[cn]], n_bins = control$n_bins, max_levels = control$max_levels)
  })
  names(child_disc) <- child_attr_cols

  role_weights <- c(entity = 1.00, fact = 0.75, bridge = 0.40, lookup = 0.05)

  rows <- lapply(seq_along(fks), function(i) {
    fk <- fks[[i]]
    p_nm <- fk$parent
    p_df <- tables[[p_nm]]
    n_p <- nrow(p_df)
    p_role <- if (!is.null(roles[[p_nm]])) as.character(roles[[p_nm]])[[1L]] else "entity"
    s_role <- if (p_role %in% names(role_weights)) unname(role_weights[[p_role]]) else 0.50

    is_coherent <- !is.null(fk$coherent_via) && nzchar(as.character(fk$coherent_via)[[1L]])

    fk_vec <- child_df[[fk$fk]]
    s_nonnull <- if (n_c > 0L) mean(!is.na(fk_vec)) else 0.0

    p_keys <- as.character(p_df[[fk$pk]])
    c_keys <- as.character(fk_vec[!is.na(fk_vec)])
    m_idx <- match(c_keys, p_keys)
    deg <- as.numeric(tabulate(m_idx[!is.na(m_idx)], nbins = n_p))
    active_ratio <- if (n_p > 0L) mean(deg > 0) else 0.0
    non_degen <- if (n_p <= 1L) 0.0 else min(1.0, log(n_p) / log(max(10.0, n_p)))
    s_cov <- active_ratio * non_degen

    p_attr_cols <- setdiff(names(p_df), unique(c(as.character(pk[[p_nm]]), fk$pk)))
    s_deg <- 0.0
    if (n_p >= 4L && length(p_attr_cols) > 0L && stats::sd(deg) > 0) {
      p_sub_idx <- if (n_p > control$max_rows) {
        unique(as.integer(round(seq(1, n_p, length.out = control$max_rows))))
      } else {
        seq_len(n_p)
      }
      deg_d <- .discretize_vector(deg[p_sub_idx], n_bins = control$n_bins, max_levels = control$max_levels)
      deg_nmis <- vapply(p_attr_cols, function(cn) {
        pd <- .discretize_vector(p_df[[cn]][p_sub_idx], n_bins = control$n_bins, max_levels = control$max_levels)
        .mi_mm(deg_d, pd, normalize = TRUE)
      }, numeric(1L))
      s_deg <- if (length(deg_nmis) > 0L) max(deg_nmis, na.rm = TRUE) else 0.0
    } else if (n_p >= 2L && stats::sd(deg) > 0) {
      s_deg <- 0.25
    }

    s_attr <- 0.0
    if (nrow(child_sub) >= 4L && length(child_attr_cols) > 0L && length(p_attr_cols) > 0L) {
      j_idx <- match(as.character(child_sub[[fk$fk]]), p_keys)
      p_sig <- .table_discrete_signature(
        p_df, drop_cols = unique(c(as.character(pk[[p_nm]]), fk$pk)),
        n_bins = control$n_bins, max_levels = control$max_levels, max_cols = 3L
      )
      p_sig_joined <- ifelse(is.na(j_idx), "__MISSING__", p_sig[j_idx])
      attr_nmis <- vapply(child_disc, function(cd) .mi_mm(p_sig_joined, cd, normalize = TRUE), numeric(1L))
      s_attr <- if (length(attr_nmis) > 0L) mean(attr_nmis, na.rm = TRUE) else 0.0
    }

    total_score <- if (is_coherent) {
      -Inf
    } else {
      0.30 * s_role + 0.15 * s_nonnull + 0.15 * s_cov + 0.20 * s_deg + 0.20 * s_attr
    }

    data.frame(
      fk_index = i,
      child = child_name,
      fk = fk$fk,
      parent = p_nm,
      pk = fk$pk,
      parent_role = p_role,
      parent_nrow = n_p,
      coherent_derived = is_coherent,
      explicit_driver = isTRUE(fk$driver),
      score_role = s_role,
      score_nonnull = s_nonnull,
      score_coverage = s_cov,
      score_degree_nmi = s_deg,
      score_attr_nmi = s_attr,
      driver_score = total_score,
      stringsAsFactors = FALSE
    )
  })

  df <- do.call(rbind, rows)

  n_exp <- sum(df$explicit_driver)
  if (n_exp > 1L) {
    stop(sprintf(
      "Table '%s' has %d FKs marked driver = TRUE; at most one cardinality driver is allowed.",
      child_name, n_exp
    ), call. = FALSE)
  }
  if (n_exp == 1L) {
    exp_row <- which(df$explicit_driver)[[1L]]
    if (isTRUE(df$coherent_derived[[exp_row]])) {
      stop(sprintf(
        "FK '%s.%s -> %s' cannot be both driver = TRUE and coherent_via = '%s'.",
        child_name, df$fk[[exp_row]], df$parent[[exp_row]], fks[[exp_row]]$coherent_via
      ), call. = FALSE)
    }
    df$selected_driver <- df$explicit_driver
    df$driver_source <- ifelse(df$selected_driver, "explicit", "secondary")
  } else {
    ord <- order(
      -df$driver_score,
      -(df$parent_role != "lookup"),
      -df$parent_nrow,
      df$parent,
      df$fk
    )
    df <- df[ord, , drop = FALSE]
    if (!is.finite(df$driver_score[[1L]])) {
      stop(sprintf(
        "Table '%s' has no eligible cardinality driver FK (all FKs are coherent_via derived).",
        child_name
      ), call. = FALSE)
    }
    df$selected_driver <- seq_len(nrow(df)) == 1L
    df$driver_source <- ifelse(df$selected_driver, "auto_scored", "secondary")
  }

  rownames(df) <- NULL
  df
}

# ==============================================================================
# Pillar 2: Conditional Mutual-Information (CMI) Foreign-Key Ordering
# ==============================================================================

#' Order Non-Driver Foreign Keys via Greedy Conditional Mutual Information (CMI)
#'
#' @param child_name Character; name of the child table.
#' @param tables Named list of \code{data.frame} tables.
#' @param fks List of incoming normalized \code{\link{rel_fk}} specs for
#'   \code{child_name} (with exactly one FK having \code{driver = TRUE}).
#' @param pk Named list of primary key column names per table.
#' @param alpha Numeric in \eqn{[0, 1]}; weight on CMI with child attributes
#'   (\code{alpha}) vs. CMI with remaining unsynthesized FKs (\code{1 - alpha}).
#'   Default \code{0.6}.
#' @param control A \code{\link{sibling_control}} object.
#'
#' @return A list with \code{ordered_fks}, \code{fk_order}, and \code{cmi_trace}.
#' @export
order_fks_cmi <- function(
    child_name, tables, fks, pk, alpha = 0.6, control = sibling_control()
) {
  if (length(fks) <= 1L) {
    ord_cols <- if (length(fks) == 1L) fks[[1L]]$fk else character(0L)
    return(list(ordered_fks = fks, fk_order = ord_cols, cmi_trace = data.frame()))
  }

  drv_idx <- which(vapply(fks, function(x) isTRUE(x$driver), logical(1L)))
  if (length(drv_idx) != 1L) {
    stop(sprintf("Table '%s' must have exactly one driver FK before CMI ordering.", child_name), call. = FALSE)
  }

  child_df <- tables[[child_name]]
  n_c <- nrow(child_df)
  c_idx <- if (n_c > control$max_rows) {
    unique(as.integer(round(seq(1, n_c, length.out = control$max_rows))))
  } else {
    seq_len(n_c)
  }
  child_sub <- child_df[c_idx, , drop = FALSE]

  fk_cols_all <- unique(vapply(fks, `[[`, character(1L), "fk"))
  child_attr_cols <- setdiff(names(child_df), unique(c(as.character(pk[[child_name]]), fk_cols_all)))

  child_disc <- lapply(child_attr_cols, function(cn) {
    .discretize_vector(child_sub[[cn]], n_bins = control$n_bins, max_levels = control$max_levels)
  })
  names(child_disc) <- child_attr_cols

  fk_repr <- lapply(fks, function(fk) {
    p_df <- tables[[fk$parent]]
    p_drop <- unique(c(as.character(pk[[fk$parent]]), fk$pk))
    p_attrs <- setdiff(names(p_df), p_drop)
    if (length(p_attrs) > 0L) {
      p_sig <- .table_discrete_signature(
        p_df, drop_cols = p_drop,
        n_bins = control$n_bins, max_levels = control$max_levels, max_cols = 3L
      )
      j <- match(as.character(child_sub[[fk$fk]]), as.character(p_df[[fk$pk]]))
      ifelse(is.na(j), "__MISSING__", p_sig[j])
    } else {
      .discretize_vector(child_sub[[fk$fk]], n_bins = control$n_bins, max_levels = control$max_levels)
    }
  })

  depends_on <- lapply(seq_along(fks), function(i) {
    cv <- fks[[i]]$coherent_via
    if (is.null(cv) || !nzchar(as.character(cv)[[1L]])) return(integer(0L))
    cv_chr <- as.character(cv)[[1L]]
    which(vapply(fks, function(other) identical(other$parent, cv_chr) || identical(other$fk, cv_chr), logical(1L)))
  })

  selected <- drv_idx
  remaining <- setdiff(seq_along(fks), drv_idx)
  ctx_z <- fk_repr[[drv_idx]]

  trace_rows <- list(data.frame(
    step = 1L,
    child = child_name,
    fk = fks[[drv_idx]]$fk,
    parent = fks[[drv_idx]]$parent,
    role = "driver",
    cmi_child_attrs = NA_real_,
    cmi_other_fks = NA_real_,
    cmi_score = NA_real_,
    stringsAsFactors = FALSE
  ))

  step_num <- 1L
  while (length(remaining) > 0L) {
    step_num <- step_num + 1L
    admissible <- remaining[vapply(remaining, function(idx) {
      all(depends_on[[idx]] %in% selected)
    }, logical(1L))]
    if (length(admissible) == 0L) admissible <- remaining

    cand_scores <- lapply(admissible, function(idx) {
      xr <- fk_repr[[idx]]
      cmi_attrs <- if (length(child_disc) > 0L) {
        mean(vapply(child_disc, function(yc) .cmi_mm(xr, yc, ctx_z, normalize = TRUE), numeric(1L)), na.rm = TRUE)
      } else {
        0.0
      }
      others <- setdiff(remaining, idx)
      cmi_fks <- if (length(others) > 0L) {
        mean(vapply(others, function(oi) .cmi_mm(xr, fk_repr[[oi]], ctx_z, normalize = TRUE), numeric(1L)), na.rm = TRUE)
      } else {
        0.0
      }
      is_coh <- length(depends_on[[idx]]) > 0L
      score <- alpha * cmi_attrs + (1.0 - alpha) * cmi_fks
      list(
        idx = idx,
        is_coh = is_coh,
        cmi_attrs = cmi_attrs,
        cmi_fks = cmi_fks,
        score = score,
        fk = fks[[idx]]$fk
      )
    })

    ord <- order(
      -vapply(cand_scores, `[[`, numeric(1L), "score"),
      vapply(cand_scores, `[[`, logical(1L), "is_coh"),
      vapply(cand_scores, `[[`, character(1L), "fk")
    )
    best <- cand_scores[[ord[[1L]]]]
    pick <- best$idx

    selected <- c(selected, pick)
    remaining <- setdiff(remaining, pick)

    ctx_z <- .discretize_vector(
      .encode_joint_keys(list(ctx_z, fk_repr[[pick]])),
      n_bins = control$n_bins,
      max_levels = control$max_levels
    )

    trace_rows[[length(trace_rows) + 1L]] <- data.frame(
      step = step_num,
      child = child_name,
      fk = fks[[pick]]$fk,
      parent = fks[[pick]]$parent,
      role = if (best$is_coh) "coherent" else "secondary",
      cmi_child_attrs = best$cmi_attrs,
      cmi_other_fks = best$cmi_fks,
      cmi_score = best$score,
      stringsAsFactors = FALSE
    )
  }

  ordered_fks <- fks[selected]
  list(
    ordered_fks = ordered_fks,
    fk_order = vapply(ordered_fks, `[[`, character(1L), "fk"),
    cmi_trace = do.call(rbind, trace_rows)
  )
}

# ==============================================================================
# Pillar 3: Sequential Sibling-Summary Conditioning (Fan Chasm-Trap Solver)
# ==============================================================================

.extract_sibling_summaries <- function(
    parent_df, child_df, fk, child_pk = character(0L),
    all_child_fks = character(0L), control = sibling_control(), spec = NULL
) {
  p_keys <- as.character(parent_df[[fk$pk]])
  n_p <- length(p_keys)
  c_keys <- as.character(child_df[[fk$fk]])
  grp_idx <- match(c_keys, p_keys)
  valid <- !is.na(grp_idx)

  pref <- paste0("..sib_", fk$child, "__")
  deg <- as.integer(tabulate(grp_idx[valid], nbins = n_p))
  out <- list()
  out[[paste0(pref, "n")]] <- deg
  out[[paste0(pref, "has")]] <- factor(ifelse(deg > 0L, "yes", "no"), levels = c("no", "yes"))

  if (is.null(spec)) {
    drop_cols <- unique(c(as.character(child_pk), as.character(all_child_fks), fk$fk))
    cand_cols <- setdiff(names(child_df), drop_cols)

    col_specs <- list()
    if (length(cand_cols) > 0L) {
      ent <- vapply(cand_cols, function(cn) {
        .entropy_mm(.discretize_vector(child_df[[cn]], n_bins = control$n_bins, max_levels = control$max_levels))
      }, numeric(1L))
      ord_idx <- order(ent, decreasing = TRUE)
      ord_c <- cand_cols[ord_idx][ent[ord_idx] > 1e-8]

      budget <- control$max_summary_cols
      for (cn in ord_c) {
        if (budget <= 0L) break
        v <- child_df[[cn]]
        if (is.numeric(v) || .rel_is_temporal(v)) {
          stats_use <- control$numeric_stats[seq_len(min(length(control$numeric_stats), budget))]
          if (length(stats_use) == 0L) next
          vn <- .rel_to_num(v)
          ok <- vn[is.finite(vn)]
          fill_val <- if (length(ok) > 0L) stats::median(ok) else 0.0
          col_specs[[cn]] <- list(type = "numeric", stats = stats_use, fill = fill_val)
          budget <- budget - length(stats_use)
        } else {
          need <- as.integer(isTRUE(control$include_mode)) + as.integer(isTRUE(control$include_entropy))
          if (need == 0L || budget < 1L) next
          vc <- as.character(v[!is.na(v)])
          tb <- sort(table(vc), decreasing = TRUE)
          lvls <- names(tb)[seq_len(min(length(tb), control$max_levels))]
          lvls <- unique(c("__NONE__", lvls, "__OTHER__"))
          use_mode <- isTRUE(control$include_mode) && budget >= 1L
          use_ent  <- isTRUE(control$include_entropy) && budget >= (1L + as.integer(use_mode))
          col_specs[[cn]] <- list(type = "categorical", mode = use_mode, entropy = use_ent, levels = lvls)
          budget <- budget - (as.integer(use_mode) + as.integer(use_ent))
        }
      }
    }
    spec <- list(prefix = pref, col_specs = col_specs)
  }

  valid_rows <- which(valid)
  by_parent <- if (length(valid_rows) > 0L) split(valid_rows, grp_idx[valid]) else list()
  active_p <- if (length(by_parent) > 0L) as.integer(names(by_parent)) else integer(0L)

  for (cn in names(spec$col_specs)) {
    cs <- spec$col_specs[[cn]]
    has_col <- cn %in% names(child_df)
    if (cs$type == "numeric") {
      vn <- if (has_col) .rel_to_num(child_df[[cn]]) else rep(NA_real_, nrow(child_df))
      for (st in cs$stats) {
        vec <- rep(if (st %in% c("sd", "sum")) 0.0 else cs$fill, n_p)
        for (k in seq_along(active_p)) {
          pi <- active_p[[k]]
          vals <- vn[by_parent[[k]]]
          vals <- vals[is.finite(vals)]
          if (length(vals) > 0L) {
            vec[[pi]] <- switch(
              st,
              mean = mean(vals),
              max  = max(vals),
              min  = min(vals),
              sd   = if (length(vals) > 1L) stats::sd(vals) else 0.0,
              sum  = sum(vals)
            )
          }
        }
        out[[paste0(pref, cn, "__", st)]] <- vec
      }
    } else {
      vc <- if (has_col) as.character(child_df[[cn]]) else rep(NA_character_, nrow(child_df))
      if (isTRUE(cs$mode)) {
        m_vec <- rep("__NONE__", n_p)
        for (k in seq_along(active_p)) {
          pi <- active_p[[k]]
          vals <- vc[by_parent[[k]]]
          vals <- vals[!is.na(vals)]
          if (length(vals) > 0L) {
            tb <- table(vals)
            top_v <- names(tb)[[which.max(tb)]]
            m_vec[[pi]] <- if (top_v %in% cs$levels) top_v else "__OTHER__"
          }
        }
        out[[paste0(pref, cn, "__mode")]] <- factor(m_vec, levels = cs$levels)
      }
      if (isTRUE(cs$entropy)) {
        e_vec <- rep(0.0, n_p)
        for (k in seq_along(active_p)) {
          pi <- active_p[[k]]
          vals <- vc[by_parent[[k]]]
          vals <- vals[!is.na(vals)]
          if (length(vals) > 1L) {
            tb <- table(vals)
            pr <- as.numeric(tb) / sum(tb)
            e_vec[[pi]] <- -sum(pr * log(pr + 1e-12))
          }
        }
        out[[paste0(pref, cn, "__ent")]] <- e_vec
      }
    }
  }

  list(summary_df = as.data.frame(out, stringsAsFactors = FALSE), spec = spec)
}

#' Order Sibling Spokes Under Shared Fan Hubs via Greedy CMI
#'
#' @param tables Named list of real \code{data.frame} tables.
#' @param fks List of normalized \code{\link{rel_fk}} specs with \code{driver}
#'   resolved.
#' @param pk Named list of primary keys.
#' @param control A \code{\link{sibling_control}} object.
#'
#' @return A named list keyed by hub table name containing \code{sibling_order}
#'   and \code{cmi_trace}.
#' @export
order_siblings_cmi <- function(tables, fks, pk, control = sibling_control()) {
  if (length(fks) < 2L) return(list())

  drv_fks <- Filter(function(fk) isTRUE(fk$driver), fks)
  hubs <- unique(vapply(drv_fks, `[[`, character(1L), "parent"))
  plans <- list()

  for (hub in hubs) {
    hub_fks <- Filter(function(fk) identical(fk$parent, hub), drv_fks)
    spokes <- unique(vapply(hub_fks, `[[`, character(1L), "child"))
    if (length(spokes) < 2L) next

    precedes <- stats::setNames(vector("list", length(spokes)), spokes)
    for (fk in fks) {
      if (fk$parent %in% spokes && fk$child %in% spokes && !identical(fk$parent, fk$child)) {
        precedes[[fk$child]] <- unique(c(precedes[[fk$child]], fk$parent))
      }
    }

    hub_df <- tables[[hub]]
    n_h <- nrow(hub_df)
    h_idx <- if (n_h > control$max_rows) {
      unique(as.integer(round(seq(1, n_h, length.out = control$max_rows))))
    } else {
      seq_len(n_h)
    }
    hub_sub <- hub_df[h_idx, , drop = FALSE]

    ctx_z <- .table_discrete_signature(
      hub_sub, drop_cols = as.character(pk[[hub]]),
      n_bins = control$n_bins, max_levels = control$max_levels, max_cols = 3L
    )

    spoke_sigs <- stats::setNames(vector("list", length(spokes)), spokes)
    for (sp in spokes) {
      fk_sp <- Filter(function(x) identical(x$child, sp), hub_fks)[[1L]]
      all_fk_cols <- unique(vapply(Filter(function(x) identical(x$child, sp), fks), `[[`, character(1L), "fk"))
      summ <- .extract_sibling_summaries(
        parent_df = hub_sub, child_df = tables[[sp]], fk = fk_sp,
        child_pk = pk[[sp]], all_child_fks = all_fk_cols, control = control
      )$summary_df
      spoke_sigs[[sp]] <- .table_discrete_signature(
        summ, drop_cols = character(0L),
        n_bins = control$n_bins, max_levels = control$max_levels, max_cols = 3L
      )
    }

    selected <- character(0L)
    remaining <- spokes
    trace <- list()
    step_i <- 0L

    while (length(remaining) > 0L) {
      step_i <- step_i + 1L
      admissible <- remaining[vapply(remaining, function(sp) all(precedes[[sp]] %in% selected), logical(1L))]
      if (length(admissible) == 0L) admissible <- remaining

      scores <- vapply(admissible, function(sp) {
        others <- setdiff(remaining, sp)
        if (length(others) == 0L) return(0.0)
        mean(vapply(others, function(ot) {
          .cmi_mm(spoke_sigs[[sp]], spoke_sigs[[ot]], ctx_z, normalize = TRUE)
        }, numeric(1L)), na.rm = TRUE)
      }, numeric(1L))

      ord <- order(-scores, admissible)
      pick <- admissible[[ord[[1L]]]]
      best_sc <- scores[[ord[[1L]]]]

      selected <- c(selected, pick)
      remaining <- setdiff(remaining, pick)
      ctx_z <- .discretize_vector(
        .encode_joint_keys(list(ctx_z, spoke_sigs[[pick]])),
        n_bins = control$n_bins,
        max_levels = control$max_levels
      )
      trace[[step_i]] <- data.frame(
        hub = hub,
        step = step_i,
        spoke = pick,
        mean_ncmi_remaining_spokes = best_sc,
        stringsAsFactors = FALSE
      )
    }

    plans[[hub]] <- list(
      hub = hub,
      sibling_order = selected,
      cmi_trace = do.call(rbind, trace)
    )
  }
  plans
}

.topo_sort_with_sibling_order <- function(table_names, fks, sibling_plans = list()) {
  edges <- lapply(fks, function(fk) c(parent = fk$parent, child = fk$child))
  for (hub in names(sibling_plans)) {
    ord_sp <- sibling_plans[[hub]]$sibling_order
    if (length(ord_sp) >= 2L) {
      for (i in seq_len(length(ord_sp) - 1L)) {
        edges[[length(edges) + 1L]] <- c(parent = ord_sp[[i]], child = ord_sp[[i + 1L]])
      }
    }
  }

  .kahn <- function(edge_list) {
    in_deg <- stats::setNames(integer(length(table_names)), table_names)
    adj <- stats::setNames(vector("list", length(table_names)), table_names)
    for (e in edge_list) {
      p <- e[["parent"]]; c_nm <- e[["child"]]
      if (!identical(p, c_nm) && !(c_nm %in% adj[[p]])) {
        adj[[p]] <- c(adj[[p]], c_nm)
        in_deg[[c_nm]] <- in_deg[[c_nm]] + 1L
      }
    }
    q <- sort(names(in_deg)[in_deg == 0L])
    res <- character(0L)
    while (length(q) > 0L) {
      u <- q[[1L]]
      q <- q[-1L]
      res <- c(res, u)
      for (v in adj[[u]]) {
        in_deg[[v]] <- in_deg[[v]] - 1L
        if (in_deg[[v]] == 0L) q <- sort(c(q, v))
      }
    }
    if (length(res) != length(table_names)) return(NULL)
    res
  }

  ord <- .kahn(edges)
  if (!is.null(ord)) return(ord)

  dag_only <- lapply(fks, function(fk) c(parent = fk$parent, child = fk$child))
  ord_dag <- .kahn(dag_only)
  if (is.null(ord_dag)) {
    stop("Schema foreign-key graph contains a cycle; acyclic DAG required.", call. = FALSE)
  }
  ord_dag
}
