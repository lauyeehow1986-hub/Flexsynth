# ==============================================================================
# R/rel_wrappers.R
# High-level relational workflow wrappers for flexsynth (>= 0.4.0):
#   - rel_optimize_schema()
#   - synth_linked_auto()
#   - diagnose_stepwise() + print / plot S3 methods
#   - compare_orders()    + print / plot S3 methods
# Base-R Imports only (graphics, grDevices, stats, utils).
# ==============================================================================

#' Optimize an Existing `rel_schema` Object in One Pass
#'
#' Rebuilds a \code{\link{rel_schema}} with automatic 5-criterion cardinality
#' driver scoring (\code{auto_driver = TRUE}), greedy Miller-Madow conditional
#' mutual-information foreign-key ordering (\code{fk_order = "cmi"}), and
#' CMI-ordered sequential sibling-summary conditioning
#' (\code{sibling_bridge = "sequential"}). Any explicit user-declared
#' \code{driver = TRUE} edges are preserved unless \code{reset_drivers = TRUE}.
#'
#' @param schema A \code{\link{rel_schema}} object.
#' @param auto_driver Logical; enable automatic \code{driver = TRUE} scoring
#'   (default \code{TRUE}).
#' @param reset_drivers Logical; if \code{TRUE}, clears any pre-existing
#'   \code{driver = TRUE} flags before re-scoring (default \code{FALSE}).
#' @param fk_order Character (\code{"cmi"}, \code{"schema"}) or named list of
#'   explicit FK column orders per multi-parent table (default \code{"cmi"}).
#' @param sibling_bridge Character; one of \code{"sequential"}, \code{"cluster"},
#'   or \code{"none"} (default \code{"sequential"}).
#' @param sibling_order Character (\code{"auto_cmi"}, \code{"schema"}) or named
#'   list mapping Fan hub table names to explicit spoke vectors.
#' @param sibling_ctrl A \code{\link{sibling_control}} object.
#' @param cmi_alpha Numeric in \eqn{[0, 1]}; attribute vs. cross-FK CMI weight
#'   passed to \code{\link{order_fks_cmi}} (default \code{0.6}).
#'
#' @return An optimized \code{\link{rel_schema}} object with populated
#'   \code{driver_scores}, \code{fk_order}, \code{cmi_traces},
#'   \code{sibling_plans}, and \code{topo_order}.
#' @export
rel_optimize_schema <- function(
    schema,
    auto_driver = TRUE,
    reset_drivers = FALSE,
    fk_order = "cmi",
    sibling_bridge = c("sequential", "cluster", "none"),
    sibling_order = "auto_cmi",
    sibling_ctrl = sibling_control(),
    cmi_alpha = 0.6
) {
  if (!inherits(schema, "rel_schema")) {
    stop("'schema' must be a rel_schema object created by rel_schema().", call. = FALSE)
  }
  sibling_bridge <- match.arg(sibling_bridge)

  fks_in <- schema$fks
  if (isTRUE(reset_drivers) && length(fks_in) > 0L) {
    fks_in <- lapply(fks_in, function(fk) {
      fk$driver <- FALSE
      fk$explicit_driver <- FALSE
      fk
    })
  }

  opt <- rel_schema(
    tables = schema$tables,
    fks = fks_in,
    roles = schema$roles,
    pk = if (!is.null(schema$pk)) schema$pk else schema$keys,
    structures = schema$structures,
    privacy_root = schema$privacy_root,
    sibling_bridge = sibling_bridge,
    auto_driver = auto_driver,
    fk_order = fk_order,
    sibling_order = sibling_order,
    sibling_ctrl = sibling_ctrl,
    cmi_alpha = cmi_alpha,
    sum_rules = if (!is.null(schema$sum_rules)) schema$sum_rules else schema$rules
  )
  opt$optimized <- TRUE
  opt
}

#' One-Call Optimized Multi-Table Relational Synthesis
#'
#' Automatically optimizes a \code{\link{rel_schema}} via
#' \code{\link{rel_optimize_schema}}, generates \code{m} synthetic relational
#' replicates via \code{\link{synth_linked}}, and optionally verifies zero
#' orphan foreign keys and primary-key uniqueness via \code{check_linkage()}.
#' Enforces fail-closed Track B differential privacy semantics when
#' \code{privacy} is supplied.
#'
#' @param schema A \code{\link{rel_schema}} object.
#' @param m Positive integer; number of synthetic replicates (default \code{1L}).
#' @param method Character; conditional synthesis learner (\code{"cart"} or
#'   \code{"sample"}).
#' @param auto_driver Logical; enable automatic \code{driver = TRUE} scoring
#'   (default \code{TRUE}).
#' @param fk_order Character (\code{"cmi"}, \code{"schema"}) or named list.
#' @param sibling_bridge Character; one of \code{"sequential"}, \code{"cluster"},
#'   or \code{"none"}. Defaults to \code{"sequential"} when \code{privacy} is
#'   \code{NULL}, or \code{"none"} if \code{privacy} is non-\code{NULL} and
#'   \code{sibling_bridge} was not explicitly forced.
#' @param sibling_order Character (\code{"auto_cmi"}, \code{"schema"}) or named
#'   list of explicit sibling chains per Fan hub.
#' @param sibling_ctrl A \code{\link{sibling_control}} object.
#' @param cmi_alpha Numeric in \eqn{[0, 1]}; CMI trade-off weight (default \code{0.6}).
#' @param privacy Optional Track B \code{dp_control} object.
#' @param verify_linkage Logical; if \code{TRUE} (default), checks primary-key
#'   uniqueness and zero orphan FKs on the synthesized output and stops if a
#'   linkage violation is detected.
#' @param seed Optional integer RNG seed (restores \code{.Random.seed} on exit).
#'
#' @return A \code{"synth_linked_result"} object with attached
#'   \code{optimized_schema} and \code{linkage_ok} metadata.
#' @export
synth_linked_auto <- function(
    schema,
    m = 1L,
    method = c("cart", "sample", "forest", "ctree", "norm", "normrank", "pmm", "logreg", "polyreg", "poisson"),
    auto_driver = TRUE,
    fk_order = "cmi",
    sibling_bridge = c("sequential", "cluster", "none"),
    sibling_order = "auto_cmi",
    sibling_ctrl = sibling_control(),
    cmi_alpha = 0.6,
    privacy = NULL,
    verify_linkage = TRUE,
    seed = NULL
) {
  if (!is.null(seed)) {
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (has_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit({
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
  }
  method <- match.arg(method)
  if (missing(sibling_bridge)) {
    sibling_bridge <- if (is.null(privacy)) "sequential" else "none"
  } else {
    sibling_bridge <- match.arg(sibling_bridge)
  }

  if (!is.null(privacy) && identical(sibling_bridge, "sequential")) {
    stop(
      "Track B differential privacy cannot be combined with sibling_bridge = 'sequential'. ",
      "Pass sibling_bridge = 'none' when 'privacy' is supplied.",
      call. = FALSE
    )
  }

  opt_schema <- rel_optimize_schema(
    schema = schema,
    auto_driver = auto_driver,
    fk_order = fk_order,
    sibling_bridge = sibling_bridge,
    sibling_order = sibling_order,
    sibling_ctrl = sibling_ctrl,
    cmi_alpha = cmi_alpha
  )

  res <- synth_linked(
    schema = opt_schema,
    m = m,
    method = method,
    privacy = privacy,
    seed = seed
  )

  lnk_ok <- TRUE
  if (isTRUE(verify_linkage)) {
    lnk <- .verify_linked_integrity(res, opt_schema)
    lnk_ok <- isTRUE(attr(lnk, "ok"))
    if (!lnk_ok) {
      stop("synth_linked_auto() detected a referential integrity violation.", call. = FALSE)
    }
  }

  res$optimized_schema <- opt_schema
  res$linkage_ok <- lnk_ok
  res
}

# Internal linkage verifier: delegates to flexsynth::check_linkage() when available,
# with a standalone base-R fallback so drop-in files work without package reload.
.verify_linked_integrity <- function(res, schema) {
  chk <- tryCatch(
    check_linkage(res, verbose = FALSE),
    error = function(e) NULL
  )
  if (!is.null(chk) && !is.null(attr(chk, "ok"))) {
    return(chk)
  }

  reps <- if (inherits(res, "synth_linked_result")) res$replicates else list(as.list(res))
  all_ok <- TRUE
  for (rep_tabs in reps) {
    for (nm in names(schema$pk)) {
      pk_cols <- as.character(schema$pk[[nm]])
      if (length(pk_cols) == 1L && pk_cols %in% names(rep_tabs[[nm]])) {
        if (anyDuplicated(rep_tabs[[nm]][[pk_cols]]) > 0L) all_ok <- FALSE
      }
    }
    for (fk in schema$fks) {
      c_vals <- rep_tabs[[fk$child]][[fk$fk]]
      p_vals <- rep_tabs[[fk$parent]][[fk$pk]]
      c_non_na <- c_vals[!is.na(c_vals)]
      if (length(c_non_na) > 0L && any(!(c_non_na %in% p_vals))) {
        all_ok <- FALSE
      }
    }
  }
  out <- list(ok = all_ok)
  attr(out, "ok") <- all_ok
  out
}

# ==============================================================================
# Stepwise Prefix Utility & Topological Linear Extension Helpers
# ==============================================================================

.enumerate_dag_linear_extensions <- function(table_names, fks, max_orders = 24L) {
  in_deg <- stats::setNames(integer(length(table_names)), table_names)
  adj <- stats::setNames(vector("list", length(table_names)), table_names)
  for (fk in fks) {
    p <- fk$parent
    c_nm <- fk$child
    if (!identical(p, c_nm) && !(c_nm %in% adj[[p]])) {
      adj[[p]] <- c(adj[[p]], c_nm)
      in_deg[[c_nm]] <- in_deg[[c_nm]] + 1L
    }
  }

  results <- list()
  backtrack <- function(path, deg) {
    if (length(results) >= max_orders) return(invisible(NULL))
    if (length(path) == length(table_names)) {
      results[[length(results) + 1L]] <<- path
      return(invisible(NULL))
    }
    avail <- sort(names(deg)[deg == 0L & !(names(deg) %in% path)])
    for (u in avail) {
      deg2 <- deg
      for (v in adj[[u]]) deg2[[v]] <- deg2[[v]] - 1L
      backtrack(c(path, u), deg2)
    }
  }
  backtrack(character(0L), in_deg)
  results
}

.sample_random_topo_order <- function(table_names, fks) {
  in_deg <- stats::setNames(integer(length(table_names)), table_names)
  adj <- stats::setNames(vector("list", length(table_names)), table_names)
  for (fk in fks) {
    p <- fk$parent
    c_nm <- fk$child
    if (!identical(p, c_nm) && !(c_nm %in% adj[[p]])) {
      adj[[p]] <- c(adj[[p]], c_nm)
      in_deg[[c_nm]] <- in_deg[[c_nm]] + 1L
    }
  }
  path <- character(0L)
  while (length(path) < length(table_names)) {
    avail <- names(in_deg)[in_deg == 0L & !(names(in_deg) %in% path)]
    if (length(avail) == 0L) stop("Schema contains a cycle; DAG required.", call. = FALSE)
    u <- if (length(avail) == 1L) avail else sample(avail, 1L)
    path <- c(path, u)
    for (v in adj[[u]]) in_deg[[v]] <- in_deg[[v]] - 1L
  }
  path
}

.collect_topo_orders <- function(schema, max_orders = 12L) {
  t_names <- names(schema$tables)
  enum_ords <- .enumerate_dag_linear_extensions(t_names, schema$fks, max_orders = max_orders)
  # Ensure schema$topo_order is always included first
  seen <- vapply(enum_ords, paste, character(1L), collapse = "\r")
  cur_key <- paste(schema$topo_order, collapse = "\r")
  if (!(cur_key %in% seen)) {
    enum_ords <- c(list(schema$topo_order), enum_ords)
    if (length(enum_ords) > max_orders) enum_ords <- enum_ords[seq_len(max_orders)]
  } else {
    pos <- match(cur_key, seen)
    if (pos > 1L) enum_ords <- c(enum_ords[pos], enum_ords[-pos])
  }

  # If lexicographic backtracking was truncated on a wide DAG, diversify via random linear extensions
  if (length(enum_ords) >= max_orders && length(t_names) >= 5L) {
    keep_n <- max(2L, floor(max_orders / 2L))
    base_ords <- enum_ords[seq_len(keep_n)]
    seen_keys <- vapply(base_ords, paste, character(1L), collapse = "\r")
    attempts <- 0L
    while (length(base_ords) < max_orders && attempts < max_orders * 8L) {
      attempts <- attempts + 1L
      cand <- .sample_random_topo_order(t_names, schema$fks)
      ck <- paste(cand, collapse = "\r")
      if (!(ck %in% seen_keys)) {
        base_ords[[length(base_ords) + 1L]] <- cand
        seen_keys <- c(seen_keys, ck)
      }
    }
    return(base_ords)
  }
  enum_ords
}

.quick_prefix_utility <- function(real_tabs, syn_tabs, sub_schema) {
  t_names <- names(real_tabs)
  fks <- sub_schema$fks
  pk <- sub_schema$pk

  tbl_scores <- stats::setNames(numeric(length(t_names)), t_names)
  for (nm in t_names) {
    c_fks <- Filter(function(fk) identical(fk$child, nm), fks)
    p_fks <- Filter(function(fk) identical(fk$parent, nm), fks)
    key_cols <- unique(c(
      as.character(pk[[nm]]),
      vapply(c_fks, `[[`, character(1L), "fk"),
      vapply(p_fks, `[[`, character(1L), "pk")
    ))
    eval_cols <- setdiff(intersect(names(real_tabs[[nm]]), names(syn_tabs[[nm]])), key_cols)
    if (length(eval_cols) == 0L || nrow(real_tabs[[nm]]) == 0L || nrow(syn_tabs[[nm]]) == 0L) {
      tbl_scores[[nm]] <- 1.0
      next
    }

    col_sims <- vapply(eval_cols, function(col) {
      r <- real_tabs[[nm]][[col]]
      s <- syn_tabs[[nm]][[col]]
      na_sim <- 1.0 - abs(mean(is.na(r)) - mean(is.na(s)))
      r_ok <- r[!is.na(r)]
      s_ok <- s[!is.na(s)]
      if (length(r_ok) == 0L || length(s_ok) == 0L) return(na_sim)
      if (is.numeric(r_ok) || .rel_is_temporal(r_ok)) {
        ks <- suppressWarnings(stats::ks.test(.rel_to_num(r_ok), .rel_to_num(s_ok))$statistic)
        sim <- max(0.0, min(1.0, 1.0 - as.numeric(ks)))
      } else {
        rc <- as.character(r_ok); sc <- as.character(s_ok)
        lvls <- union(rc, sc)
        pr <- tabulate(match(rc, lvls), nbins = length(lvls)) / length(rc)
        ps <- tabulate(match(sc, lvls), nbins = length(lvls)) / length(sc)
        sim <- max(0.0, min(1.0, 1.0 - 0.5 * sum(abs(pr - ps))))
      }
      0.85 * sim + 0.15 * na_sim
    }, numeric(1L))
    tbl_scores[[nm]] <- mean(col_sims, na.rm = TRUE)
  }

  # Edge CardinalityShapeSimilarity
  card_sim <- if (length(fks) > 0L) {
    mean(vapply(fks, function(fk) {
      rp <- as.character(real_tabs[[fk$parent]][[fk$pk]])
      rc <- as.character(real_tabs[[fk$child]][[fk$fk]])
      sp <- as.character(syn_tabs[[fk$parent]][[fk$pk]])
      sc <- as.character(syn_tabs[[fk$child]][[fk$fk]])
      dr <- as.numeric(tabulate(match(rc[!is.na(rc)], rp), nbins = length(rp)))
      ds <- as.numeric(tabulate(match(sc[!is.na(sc)], sp), nbins = length(sp)))
      ks <- suppressWarnings(stats::ks.test(dr, ds)$statistic)
      max(0.0, min(1.0, 1.0 - as.numeric(ks)))
    }, numeric(1L)), na.rm = TRUE)
  } else {
    1.0
  }

  # Cross-spoke Fan degree correlation preservation (captures sibling-bridge gains)
  cross_spoke_sim <- 1.0
  drv_fks <- Filter(function(fk) isTRUE(fk$driver), fks)
  hubs <- unique(vapply(drv_fks, `[[`, character(1L), "parent"))
  spoke_diffs <- numeric(0L)
  for (hub in hubs) {
    h_fks <- Filter(function(fk) identical(fk$parent, hub), drv_fks)
    if (length(h_fks) < 2L) next
    rp_k <- as.character(real_tabs[[hub]][[h_fks[[1L]]$pk]])
    sp_k <- as.character(syn_tabs[[hub]][[h_fks[[1L]]$pk]])
    r_degs <- lapply(h_fks, function(fk) {
      as.numeric(tabulate(match(as.character(real_tabs[[fk$child]][[fk$fk]]), rp_k), nbins = length(rp_k)))
    })
    s_degs <- lapply(h_fks, function(fk) {
      as.numeric(tabulate(match(as.character(syn_tabs[[fk$child]][[fk$fk]]), sp_k), nbins = length(sp_k)))
    })
    for (i in seq_len(length(h_fks) - 1L)) {
      for (j in (i + 1L):length(h_fks)) {
        cr <- suppressWarnings(stats::cor(r_degs[[i]], r_degs[[j]]))
        cs <- suppressWarnings(stats::cor(s_degs[[i]], s_degs[[j]]))
        if (is.finite(cr) && is.finite(cs)) {
          spoke_diffs <- c(spoke_diffs, abs(cr - cs) / 2.0)
        }
      }
    }
  }
  if (length(spoke_diffs) > 0L) {
    cross_spoke_sim <- max(0.0, min(1.0, 1.0 - mean(spoke_diffs)))
  }

  u_join <- 0.50 * mean(tbl_scores, na.rm = TRUE) + 0.30 * card_sim + 0.20 * cross_spoke_sim
  list(
    table_scores = tbl_scores,
    mean_table_utility = mean(tbl_scores, na.rm = TRUE),
    mean_cardinality_sim = card_sim,
    cross_spoke_sim = cross_spoke_sim,
    u_join = u_join
  )
}

.eval_subschema_order <- function(schema, sub_order, m = 1L, method = "cart", seed = 42L) {
  sub_fks <- Filter(function(fk) fk$child %in% sub_order && fk$parent %in% sub_order, schema$fks)

  # Build sibling_order list consistent with sub_order when sibling_bridge == "sequential"
  sib_ord_arg <- "schema"
  if (identical(schema$sibling_bridge, "sequential") && length(sub_fks) >= 2L) {
    drv_sub <- Filter(function(fk) isTRUE(fk$driver), sub_fks)
    hubs <- unique(vapply(drv_sub, `[[`, character(1L), "parent"))
    sib_list <- list()
    for (hub in hubs) {
      sps <- sub_order[sub_order %in% vapply(Filter(function(x) identical(x$parent, hub), drv_sub), `[[`, character(1L), "child")]
      if (length(sps) >= 2L) sib_list[[hub]] <- sps
    }
    if (length(sib_list) > 0L) sib_ord_arg <- sib_list
  }

  sub_sch <- rel_schema(
    tables = schema$tables[sub_order],
    fks = sub_fks,
    roles = schema$roles[sub_order],
    pk = schema$pk[sub_order],
    sibling_bridge = schema$sibling_bridge,
    auto_driver = TRUE,
    fk_order = if (length(schema$cmi_traces) > 0L) "cmi" else "schema",
    sibling_order = sib_ord_arg,
    sibling_ctrl = schema$sibling_ctrl
  )
  # Enforce the requested exact topological prefix order
  sub_sch$topo_order <- sub_order
  sub_sch$order <- sub_order

  res <- synth_linked(sub_sch, m = m, method = method, seed = seed)
  lnk <- .verify_linked_integrity(res, sub_sch)
  reps <- res$replicates

  rep_evals <- lapply(reps, function(syn_tabs) {
    .quick_prefix_utility(schema$tables[sub_order], syn_tabs[sub_order], sub_sch)
  })

  added_nm <- sub_order[[length(sub_order)]]
  list(
    linkage_ok = isTRUE(attr(lnk, "ok")),
    u_local_added = mean(vapply(rep_evals, function(x) x$table_scores[[added_nm]], numeric(1L))),
    mean_table_utility = mean(vapply(rep_evals, `[[`, numeric(1L), "mean_table_utility")),
    mean_cardinality_sim = mean(vapply(rep_evals, `[[`, numeric(1L), "mean_cardinality_sim")),
    cross_spoke_sim = mean(vapply(rep_evals, `[[`, numeric(1L), "cross_spoke_sim")),
    u_join = mean(vapply(rep_evals, `[[`, numeric(1L), "u_join")),
    weakest_table = names(which.min(rep_evals[[1L]]$table_scores))
  )
}

# ==============================================================================
# Stepwise Table-Addition Trajectory & DAG-Admissible PASV Attribution
# ==============================================================================

#' Measure Stepwise Multi-Table Addition Degradation and PASV Table Drag
#'
#' Synthesizes prefix sub-schemas \eqn{S_1(\pi) \subset \dots \subset S_K(\pi)}
#' along a valid topological order \eqn{\pi} to measure marginal stepwise
#' utility change \eqn{\Delta U_t(\pi) = U_{\mathrm{join}}(S_t(\pi)) -
#' U_{\mathrm{join}}(S_{t-1}(\pi))}. When \code{compute_pasv = TRUE}, averages
#' each table's marginal contribution across valid DAG topological linear
#' extensions \eqn{\Pi_{\preceq}} to compute the precedence-constrained
#' Priority-Aware Shapley Value (\eqn{\phi_i}) and its order variability
#' (\code{sd_across_orders}), cleanly separating intrinsic table hardness from
#' synthesis-order sensitivity.
#'
#' @param schema A \code{\link{rel_schema}} object.
#' @param order Optional valid topological character vector of table names;
#'   defaults to \code{schema$topo_order}.
#' @param m Positive integer; synthetic replicates per prefix evaluation
#'   (default \code{1L}; use \code{m >= 3L} for final audits).
#' @param method Character; conditional learner (\code{"cart"} or \code{"sample"}).
#' @param compute_pasv Logical; whether to compute DAG-admissible PASV table
#'   drag across \code{n_perm} valid linear extensions (default \code{TRUE}).
#' @param n_perm Positive integer; number of valid topological linear extensions
#'   for PASV estimation (default \code{8L}).
#' @param seed Optional integer RNG seed (restores \code{.Random.seed} on exit).
#'
#' @return An S3 object of class \code{"flexsynth_stepwise_diagnosis"} with
#'   elements \code{trajectory}, \code{pasv}, \code{order}, and \code{meta}.
#' @export
diagnose_stepwise <- function(
    schema,
    order = NULL,
    m = 1L,
    method = c("cart", "sample"),
    compute_pasv = TRUE,
    n_perm = 8L,
    seed = NULL
) {
  if (!inherits(schema, "rel_schema")) {
    stop("'schema' must be a rel_schema object.", call. = FALSE)
  }
  method <- match.arg(method)
  m <- as.integer(m)
  n_perm <- as.integer(n_perm)
  if (is.na(m) || m < 1L) stop("'m' must be >= 1.", call. = FALSE)
  if (is.na(n_perm) || n_perm < 1L) stop("'n_perm' must be >= 1.", call. = FALSE)

  if (!is.null(seed)) {
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (has_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit({
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }

  t_names <- names(schema$tables)
  ord <- if (is.null(order)) schema$topo_order else as.character(order)
  if (!setequal(ord, t_names)) {
    stop("'order' must contain each schema table exactly once.", call. = FALSE)
  }
  # Validate topological precedence
  for (fk in schema$fks) {
    if (match(fk$parent, ord) > match(fk$child, ord)) {
      stop(sprintf("Invalid topological order: child '%s' precedes parent '%s'.", fk$child, fk$parent), call. = FALSE)
    }
  }

  base_seed <- if (is.null(seed)) 2026L else as.integer(seed)

  # Memoize prefix evaluations keyed by exact ordered prefix to speed up PASV substantially
  cache <- new.env(parent = emptyenv())
  eval_prefix_cached <- function(sub_ord, seed_off) {
    key <- paste(sub_ord, collapse = "\r")
    if (exists(key, envir = cache, inherits = FALSE)) {
      return(get(key, envir = cache, inherits = FALSE))
    }
    val <- .eval_subschema_order(schema, sub_ord, m = m, method = method, seed = base_seed + seed_off)
    assign(key, val, envir = cache)
    val
  }

  # 1. Active order stepwise trajectory
  traj_rows <- vector("list", length(ord))
  prev_u <- NA_real_
  for (k in seq_along(ord)) {
    ev <- eval_prefix_cached(ord[seq_len(k)], seed_off = k)
    du <- if (is.na(prev_u)) 0.0 else (ev$u_join - prev_u)
    prev_u <- ev$u_join
    traj_rows[[k]] <- data.frame(
      step = k,
      added_table = ord[[k]],
      role = schema$roles[[ord[[k]]]],
      linkage_ok = ev$linkage_ok,
      u_local_added = ev$u_local_added,
      mean_cardinality_sim = ev$mean_cardinality_sim,
      cross_spoke_sim = ev$cross_spoke_sim,
      u_join = ev$u_join,
      delta_u = du,
      stringsAsFactors = FALSE
    )
  }
  trajectory <- do.call(rbind, traj_rows)

  # 2. Precedence-constrained PASV attribution across valid linear extensions
  pasv_df <- NULL
  n_orders_used <- 1L
  if (isTRUE(compute_pasv)) {
    all_ords <- .collect_topo_orders(schema, max_orders = n_perm)
    n_orders_used <- length(all_ords)
    contrib <- stats::setNames(vector("list", length(t_names)), t_names)
    pos_rec <- stats::setNames(vector("list", length(t_names)), t_names)

    for (pi_i in seq_along(all_ords)) {
      pi_ord <- all_ords[[pi_i]]
      prev_v <- NA_real_
      for (k in seq_along(pi_ord)) {
        ev <- eval_prefix_cached(pi_ord[seq_len(k)], seed_off = pi_i * 100L + k)
        du <- if (is.na(prev_v)) 0.0 else (ev$u_join - prev_v)
        prev_v <- ev$u_join
        tbl <- pi_ord[[k]]
        contrib[[tbl]] <- c(contrib[[tbl]], du)
        pos_rec[[tbl]] <- c(pos_rec[[tbl]], k)
      }
    }

    pasv_rows <- lapply(t_names, function(nm) {
      vals <- contrib[[nm]]
      phi <- mean(vals, na.rm = TRUE)
      sdv <- if (length(vals) > 1L) stats::sd(vals, na.rm = TRUE) else 0.0
      quad <- if (phi < -0.02 && sdv <= 0.025) {
        "INTRINSICALLY_HARD"
      } else if (phi < -0.02 && sdv > 0.025) {
        "ORDER_SENSITIVE_DRAG"
      } else if (sdv > 0.025) {
        "CONTEXT_MEDIATOR"
      } else {
        "STABLE_ANCHOR"
      }
      data.frame(
        table = nm,
        role = schema$roles[[nm]],
        mean_position = mean(pos_rec[[nm]]),
        phi_pasv = phi,
        sd_across_orders = sdv,
        min_delta_u = min(vals),
        max_delta_u = max(vals),
        quadrant = quad,
        stringsAsFactors = FALSE
      )
    })
    pasv_df <- do.call(rbind, pasv_rows)
    pasv_df <- pasv_df[order(pasv_df$phi_pasv, -pasv_df$sd_across_orders), , drop = FALSE]
    rownames(pasv_df) <- NULL
  }

  structure(
    list(
      trajectory = trajectory,
      pasv = pasv_df,
      order = ord,
      meta = list(
        m = m,
        method = method,
        compute_pasv = isTRUE(compute_pasv),
        n_orders_evaluated = n_orders_used,
        sibling_bridge = schema$sibling_bridge
      )
    ),
    class = "flexsynth_stepwise_diagnosis"
  )
}

#' @export
print.flexsynth_stepwise_diagnosis <- function(x, digits = 3L, ...) {
  cat(sprintf(
    "flexsynth Stepwise Diagnosis (m=%d, method=%s, sibling_bridge=%s, orders=%d)\n",
    x$meta$m, x$meta$method, x$meta$sibling_bridge, x$meta$n_orders_evaluated
  ))
  cat("\nStepwise Prefix Trajectory:\n")
  print(.wrap_round_df(x$trajectory, digits = digits), row.names = FALSE)
  if (!is.null(x$pasv)) {
    cat("\nDAG-Admissible Priority-Aware Shapley (PASV) Table Drag:\n")
    print(.wrap_round_df(x$pasv, digits = digits), row.names = FALSE)
  }
  invisible(x)
}

#' @export
plot.flexsynth_stepwise_diagnosis <- function(x, main = NULL, ...) {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)

  has_pasv <- is.data.frame(x$pasv) && nrow(x$pasv) > 0L
  graphics::par(mfrow = c(1L, if (has_pasv) 2L else 1L), mar = c(6.5, 4.5, 3.2, 1.5))

  tr <- x$trajectory
  graphics::plot(
    tr$step, tr$u_join, type = "b", pch = 19, col = "#1D4ED8", lwd = 2,
    ylim = c(max(0, min(tr$u_join, na.rm = TRUE) - 0.1), 1.02),
    xaxt = "n", xlab = "", ylab = "Cumulative Joined Utility (U_join)",
    main = if (!is.null(main)) main else "Stepwise Table Addition Trajectory"
  )
  graphics::axis(1L, at = tr$step, labels = tr$added_table, las = 2, cex.axis = 0.78)
  graphics::abline(h = 0.85, lty = 3, col = "#0F766E")

  if (has_pasv) {
    pv <- x$pasv[rev(seq_len(nrow(x$pasv))), , drop = FALSE]
    cols <- ifelse(pv$phi_pasv < -0.02, "#B91C1C", ifelse(pv$phi_pasv < 0, "#D97706", "#0F766E"))
    graphics::par(mar = c(4.5, 8.5, 3.2, 1.5))
    graphics::barplot(
      pv$phi_pasv, names.arg = pv$table, horiz = TRUE, las = 1,
      col = cols, border = NA, xlab = "PASV Marginal Drag (phi_i)",
      cex.names = 0.78, main = "PASV Per-Table Attribution"
    )
    graphics::abline(v = 0, col = "#374151", lty = 2)
  }
  invisible(x)
}

# ==============================================================================
# Topological Synthesis-Order Sensitivity Auditor: compare_orders()
# ==============================================================================

#' Audit Topological Synthesis-Order Sensitivity (`compare_orders`)
#'
#' Evaluates multiple valid topological linear extensions of a
#' \code{\link{rel_schema}} DAG (or user-supplied candidate orderings),
#' computing per-order referential integrity, joined utility, cardinality shape
#' similarity, cross-spoke preservation, the Order-Sensitivity Variance Index
#' (\eqn{\mathrm{OSVI} = \mathrm{SD}(U) / \mathrm{Mean}(U)}),
#' \eqn{\mathrm{Order\text{-}Gain} = \max U - \min U}, and the empirically
#' optimal ordering \eqn{\pi^*}.
#'
#' @param schema A \code{\link{rel_schema}} object.
#' @param orders Optional explicit list of valid topological character vectors
#'   to compare. If \code{NULL}, up to \code{max_orders} valid linear extensions
#'   of \code{schema} are automatically enumerated/sampled (always including
#'   \code{schema$topo_order}).
#' @param max_orders Positive integer; maximum candidate orderings evaluated
#'   when \code{orders} is \code{NULL} (default \code{6L}).
#' @param m Positive integer; synthetic replicates per candidate order
#'   (default \code{1L}; use \code{m >= 3L} for publication audits).
#' @param method Character; conditional learner (\code{"cart"} or \code{"sample"}).
#' @param seed Optional integer RNG seed (restores \code{.Random.seed} on exit).
#'
#' @return An S3 object of class \code{"flexsynth_order_comparison"} with
#'   elements \code{summary}, \code{order_table}, \code{recommended_order},
#'   \code{osvi}, and \code{order_gain}.
#' @export
compare_orders <- function(
    schema,
    orders = NULL,
    max_orders = 6L,
    m = 1L,
    method = c("cart", "sample"),
    seed = NULL
) {
  if (!inherits(schema, "rel_schema")) {
    stop("'schema' must be a rel_schema object.", call. = FALSE)
  }
  method <- match.arg(method)
  max_orders <- as.integer(max_orders)
  m <- as.integer(m)
  if (is.na(max_orders) || max_orders < 1L) stop("'max_orders' must be >= 1.", call. = FALSE)
  if (is.na(m) || m < 1L) stop("'m' must be >= 1.", call. = FALSE)

  if (!is.null(seed)) {
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (has_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit({
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }

  t_names <- names(schema$tables)
  cand_orders <- if (!is.null(orders)) {
    lapply(orders, function(ord) {
      ord <- as.character(ord)
      if (!setequal(ord, t_names)) stop("Each order must contain all schema tables.", call. = FALSE)
      for (fk in schema$fks) {
        if (match(fk$parent, ord) > match(fk$child, ord)) {
          stop(sprintf("Invalid order: '%s' precedes parent '%s'.", fk$child, fk$parent), call. = FALSE)
        }
      }
      ord
    })
  } else {
    .collect_topo_orders(schema, max_orders = max_orders)
  }

  base_seed <- if (is.null(seed)) 2026L else as.integer(seed)

  rows <- lapply(seq_along(cand_orders), function(idx) {
    ord <- cand_orders[[idx]]
    ev <- .eval_subschema_order(schema, ord, m = m, method = method, seed = base_seed + idx * 17L)
    data.frame(
      order_id = idx,
      is_schema_default = identical(ord, schema$topo_order),
      order_label = paste(ord, collapse = " -> "),
      linkage_ok = ev$linkage_ok,
      mean_table_utility = ev$mean_table_utility,
      mean_cardinality_sim = ev$mean_cardinality_sim,
      cross_spoke_sim = ev$cross_spoke_sim,
      u_join = ev$u_join,
      weakest_table = ev$weakest_table,
      stringsAsFactors = FALSE
    )
  })
  order_df <- do.call(rbind, rows)
  ord_rank <- order(-order_df$u_join)
  order_df <- order_df[ord_rank, , drop = FALSE]
  rownames(order_df) <- NULL

  u_vals <- order_df$u_join
  u_mean <- mean(u_vals, na.rm = TRUE)
  u_sd   <- if (length(u_vals) > 1L) stats::sd(u_vals, na.rm = TRUE) else 0.0
  osvi   <- if (is.finite(u_mean) && u_mean > 1e-8) u_sd / u_mean else 0.0
  o_gain <- max(u_vals, na.rm = TRUE) - min(u_vals, na.rm = TRUE)

  best_id <- order_df$order_id[[1L]]
  rec_order <- cand_orders[[best_id]]

  stability_class <- if (osvi <= 0.05) {
    "ROBUST"
  } else if (osvi <= 0.10) {
    "MODERATE_SENSITIVITY"
  } else {
    "HIGH_ORDER_SENSITIVITY"
  }

  summary_list <- list(
    n_orders_evaluated = nrow(order_df),
    all_linkage_ok = all(order_df$linkage_ok),
    mean_u_join = u_mean,
    sd_u_join = u_sd,
    osvi = osvi,
    order_gain = o_gain,
    stability = stability_class,
    recommended_order = paste(rec_order, collapse = " -> ")
  )

  structure(
    list(
      summary = summary_list,
      order_table = order_df,
      recommended_order = rec_order,
      osvi = osvi,
      order_gain = o_gain,
      orders = cand_orders,
      meta = list(m = m, method = method, sibling_bridge = schema$sibling_bridge)
    ),
    class = "flexsynth_order_comparison"
  )
}

#' @export
print.flexsynth_order_comparison <- function(x, digits = 4L, ...) {
  s <- x$summary
  cat(sprintf(
    "flexsynth Synthesis-Order Comparison (%d orders, m=%d, sibling_bridge=%s)\n",
    s$n_orders_evaluated, x$meta$m, x$meta$sibling_bridge
  ))
  cat(sprintf(
    "  OSVI = %.4f (%s) | Order-Gain = %.4f | All Linkage OK: %s\n",
    s$osvi, s$stability, s$order_gain, s$all_linkage_ok
  ))
  cat("  Recommended order:", s$recommended_order, "\n\n")
  print(.wrap_round_df(x$order_table, digits = digits), row.names = FALSE)
  invisible(x)
}

#' @export
plot.flexsynth_order_comparison <- function(x, main = NULL, ...) {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)

  df <- x$order_table[rev(seq_len(nrow(x$order_table))), , drop = FALSE]
  lbl <- paste0("Order #", df$order_id, ifelse(df$is_schema_default, " (default)", ""))
  cols <- ifelse(df$order_id == x$order_table$order_id[[1L]], "#0F766E", "#64748B")

  graphics::par(mar = c(4.5, 9.0, 3.2, 1.5))
  graphics::barplot(
    df$u_join, names.arg = lbl, horiz = TRUE, las = 1,
    xlim = c(0, 1.08), col = cols, border = NA,
    xlab = "Joined Relational Utility (U_join)",
    main = if (!is.null(main)) main else sprintf("Order Sensitivity (OSVI = %.3f)", x$osvi)
  )
  graphics::abline(v = x$summary$mean_u_join, lty = 2, col = "#1D4ED8")
  invisible(x)
}

.wrap_round_df <- function(df, digits = 3L) {
  for (cn in names(df)) {
    if (is.numeric(df[[cn]]) && !is.integer(df[[cn]])) {
      df[[cn]] <- round(df[[cn]], digits = digits)
    }
  }
  df
}
