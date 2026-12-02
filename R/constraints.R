# Constraint / temporal-logic system for Track A synthesis.
#
# A constraint is an R expression that must hold in the synthetic data. Rules are
# enforced by rejection sampling at the *unit* grain: a synthetic unit is kept
# only if all of its rows satisfy every rule, and units are regenerated until
# enough valid ones accumulate. Working at the unit grain means row-wise rules
# (e.g. dbp <= sbp) and within-unit temporal rules (e.g. los non-decreasing
# across visits) are both expressible without breaking nested structure.

#' Declare a synthesis constraint
#'
#' Capture a logical rule the synthetic data must satisfy. Rules are enforced by
#' [synth()] via rejection sampling at the unit grain (see *Details*).
#'
#' The expression is written in terms of the data's column names and is **not**
#' evaluated when `rule()` is called -- it is captured and checked later against
#' the synthetic data.
#'
#' @param expr A logical expression over the column names, e.g. `dbp <= sbp`.
#'   With `scope = "row"` it is evaluated across a unit's rows and must be `TRUE`
#'   for every row. With `scope = "unit"` it is evaluated once per unit (the
#'   columns are that unit's rows in positional order) and must return `TRUE` --
#'   use this for temporal logic such as `all(diff(los) >= 0)`. Missing (`NA`)
#'   results are treated as satisfied.
#' @param scope `"row"` (default) or `"unit"`.
#' @param label Optional human-readable label; defaults to the deparsed
#'   expression.
#' @param table Optional table name when supplying constraints to
#'   [synth_linked()]. `NULL` (default) infers the table from the referenced
#'   column names.
#'
#' @return A `flexsynth_rule` object.
#' @export
#' @examples
#' # A row rule and a within-unit temporal rule.
#' rule(dbp <= sbp)
#' rule(all(diff(visit_time) > 0), scope = "unit")
rule <- function(expr, scope = c("row", "unit"), label = NULL, table = NULL) {
  ex <- substitute(expr)
  scope <- match.arg(scope)
  if (is.null(label)) label <- paste(deparse(ex), collapse = " ")
  if (!is.null(table) && (!is.character(table) || length(table) != 1L || !nzchar(table))) {
    stop("`table` must be NULL or a single non-empty table name.", call. = FALSE)
  }
  structure(list(expr = ex, scope = scope, label = label, table = table),
            class = "flexsynth_rule")
}

#' @export
print.flexsynth_rule <- function(x, ...) {
  cat(sprintf("<flexsynth_rule [%s]> %s\n", x$scope, x$label))
  invisible(x)
}

# Coerce the user-supplied `constraints` argument into a validated list of rules
# (or NULL). Accepts a single rule or a list of rules; every variable a rule
# mentions must exist in `data`.
normalise_constraints <- function(constraints, data) {
  if (is.null(constraints)) return(NULL)
  if (inherits(constraints, "flexsynth_rule")) constraints <- list(constraints)
  if (is.list(constraints) && !length(constraints)) return(NULL)  # empty == none
  if (!is.list(constraints) ||
      !all(vapply(constraints, inherits, logical(1), "flexsynth_rule"))) {
    stop("`constraints` must be a rule() or a list of rule() objects.",
         call. = FALSE)
  }
  nm <- names(data)
  for (r in constraints) {
    miss <- setdiff(all.vars(r$expr), nm)
    if (length(miss)) {
      stop(sprintf("constraint [%s] references unknown column(s): %s",
                   r$label, paste(miss, collapse = ", ")), call. = FALSE)
    }
  }
  constraints
}

# Is a single synthetic unit (a block of rows in positional order) valid under
# all rules? Row rules must hold for every row; unit rules must return all-TRUE.
# NA results count as satisfied. A rule that errors marks the unit invalid.
unit_ok <- function(block, rules) {
  for (r in rules) {
    res <- tryCatch(eval(r$expr, envir = block, enclos = baseenv()),
                    error = function(e) FALSE)
    res <- as.logical(res)
    if (r$scope == "row") {
      if (any(!is.na(res) & !res)) return(FALSE)
    } else {
      if (!all(res | is.na(res))) return(FALSE)
    }
  }
  TRUE
}

# Enforce `rules` on a generator `gen_one()` (which returns one full synthetic
# table). Valid units are accumulated across regenerations until as many as the
# first unconstrained draw produced are collected, then relabelled 1..N (the
# unit identifier stays a clean sequence) and rebound into one table.
apply_constraints <- function(gen_one, id_col, rules, control) {
  first  <- gen_one()
  target <- length(unique(first[[id_col]]))
  valid  <- Filter(function(b) unit_ok(b, rules),
                   split(first, first[[id_col]], drop = TRUE))

  max_tries <- control$constraint_max_tries %||% 50L
  tries <- 1L
  while (length(valid) < target && tries < max_tries) {
    nxt <- gen_one()
    ok  <- Filter(function(b) unit_ok(b, rules),
                  split(nxt, nxt[[id_col]], drop = TRUE))
    valid <- c(valid, ok)
    tries <- tries + 1L
  }

  if (length(valid) < target) {
    warning(sprintf(paste0("constraints: kept %d of %d units after %d attempt(s); ",
                           "returning the valid units only. Relax the rules or ",
                           "raise constraint_max_tries."),
                    length(valid), target, tries), call. = FALSE)
    target <- length(valid)
  }
  if (!target) {                                   # nothing satisfied the rules
    out <- first[0, , drop = FALSE]
    rownames(out) <- NULL
    return(out)
  }

  valid <- valid[seq_len(target)]
  for (i in seq_along(valid)) valid[[i]][[id_col]] <- i
  out <- rbind_rows(valid)
  rownames(out) <- NULL
  out
}

# Normalise constraints for multi-table linked synthesis. Each rule resolves to
# a target table via `r$table` or unique column matching.
normalise_linked_constraints <- function(constraints, tables) {
  if (is.null(constraints)) return(NULL)
  if (inherits(constraints, "flexsynth_rule")) constraints <- list(constraints)
  if (is.list(constraints) && !length(constraints)) return(NULL)
  if (!is.list(constraints) ||
      !all(vapply(constraints, inherits, logical(1), "flexsynth_rule"))) {
    stop("`constraints` must be a rule() or a list of rule() objects.",
         call. = FALSE)
  }
  tn <- names(tables)
  lapply(constraints, function(r) {
    vars <- all.vars(r$expr)
    tgt <- r$table
    if (!is.null(tgt)) {
      if (!(tgt %in% tn)) {
        stop(sprintf("constraint [%s] references unknown table '%s'.",
                     r$label, tgt), call. = FALSE)
      }
      miss <- setdiff(vars, names(tables[[tgt]]))
      if (length(miss)) {
        stop(sprintf("constraint [%s] references unknown column(s) in '%s': %s",
                     r$label, tgt, paste(miss, collapse = ", ")), call. = FALSE)
      }
    } else {
      matches <- tn[vapply(tn, function(t) all(vars %in% names(tables[[t]])), logical(1))]
      if (length(matches) != 1L) {
        stop(sprintf("constraint [%s]: specify `table = \"...\"` explicitly.",
                     r$label), call. = FALSE)
      }
      tgt <- matches[1L]
    }
    r$table <- tgt
    r
  })
}

# Enforce table-scoped rules on a linked collection generator `gen_one()` by
# root-entity rejection sampling while maintaining 100% referential integrity.
apply_linked_constraints <- function(gen_one, tables, hierarchy, rules, control) {
  roles <- hierarchy$roles %||% stats::setNames(
    ifelse(is.na(hierarchy$parent), "entity", "fact"), hierarchy$names
  )
  roots <- hierarchy$order[vapply(hierarchy$order, function(t) {
    is.na(hierarchy$parent[[t]]) && !identical(roles[[t]], "lookup")
  }, logical(1))]
  if (!length(roots)) return(gen_one())
  root_t <- roots[1L]
  root_pk <- hierarchy$keys[[root_t]]

  # Map each table's rows to root_t PK keys by walking driver parents
  map_to_root <- function(col_tabs, t) {
    cur_t <- t
    cur_idx <- seq_len(nrow(col_tabs[[t]]))
    if (!length(cur_idx)) return(character(0))
    cur_df <- col_tabs[[t]]
    while (!identical(cur_t, root_t)) {
      p <- hierarchy$parent[[cur_t]]
      if (is.na(p)) return(rep(NA_character_, nrow(col_tabs[[t]])))
      fk <- hierarchy$fk[[cur_t]]
      ppk <- if (!is.null(hierarchy$parent_pk)) hierarchy$parent_pk[[cur_t]] else fk
      mi <- match(key_string(cur_df, fk), key_string(col_tabs[[p]], ppk))
      cur_df <- col_tabs[[p]][mi, , drop = FALSE]
      cur_t <- p
    }
    key_string(cur_df, root_pk)
  }

  valid_entity_keys <- function(col_tabs) {
    rkeys <- key_string(col_tabs[[root_t]], root_pk)
    bad <- character(0)
    for (r in rules) {
      t <- r$table
      df <- col_tabs[[t]]
      if (!nrow(df)) next
      t_rkeys <- map_to_root(col_tabs, t)
      if (r$scope == "row") {
        res <- tryCatch(eval(r$expr, envir = df, enclos = baseenv()),
                        error = function(e) rep(FALSE, nrow(df)))
        res <- as.logical(res)
        fail <- !is.na(res) & !res
        if (any(fail)) bad <- union(bad, t_rkeys[fail])
      } else {
        for (rk in unique(t_rkeys[!is.na(t_rkeys)])) {
          blk <- df[t_rkeys == rk, , drop = FALSE]
          if (!unit_ok(blk, list(r))) bad <- union(bad, rk)
        }
      }
    }
    setdiff(rkeys, bad)
  }

  extract_valid_slices <- function(col_tabs, keep_rkeys) {
    if (!length(keep_rkeys)) return(list())
    # Split per-root-key across every modelled table
    slices <- vector("list", length(keep_rkeys))
    tab_rkeys <- stats::setNames(
      lapply(hierarchy$names, function(t) {
        if (identical(roles[[t]], "lookup")) NULL else map_to_root(col_tabs, t)
      }),
      hierarchy$names
    )
    for (i in seq_along(keep_rkeys)) {
      rk <- keep_rkeys[i]
      sl <- list()
      for (t in hierarchy$names) {
        if (identical(roles[[t]], "lookup")) next
        tr <- tab_rkeys[[t]]
        sl[[t]] <- col_tabs[[t]][!is.na(tr) & tr == rk, , drop = FALSE]
      }
      slices[[i]] <- sl
    }
    slices
  }

  first <- gen_one()
  target <- nrow(first[[root_t]])
  keep_rk <- valid_entity_keys(first)
  collected <- extract_valid_slices(first, keep_rk)

  max_tries <- control$constraint_max_tries %||% 50L
  tries <- 1L
  while (length(collected) < target && tries < max_tries) {
    nxt <- gen_one()
    krk <- valid_entity_keys(nxt)
    collected <- c(collected, extract_valid_slices(nxt, krk))
    tries <- tries + 1L
  }

  if (length(collected) < target) {
    warning(sprintf(paste0("constraints: kept %d of %d entities after %d attempt(s); ",
                           "returning valid entities only."),
                    length(collected), target, tries), call. = FALSE)
    target <- length(collected)
  }
  if (!target) {
    out <- lapply(names(first), function(t) first[[t]][0, , drop = FALSE])
    names(out) <- names(first)
    return(out)
  }

  collected <- collected[seq_len(target)]
  # Re-label root PKs uniquely across collected slices to avoid collisions across attempts
  if (length(root_pk) == 1L) {
    for (i in seq_len(target)) {
      old_rk <- collected[[i]][[root_t]][[root_pk]]
      for (t in hierarchy$names) {
        if (identical(roles[[t]], "lookup")) next
        if (root_pk %in% names(collected[[i]][[t]])) {
          collected[[i]][[t]][[root_pk]] <- rep(i, nrow(collected[[i]][[t]]))
        }
      }
    }
  }
  out <- stats::setNames(vector("list", length(hierarchy$names)), hierarchy$names)
  pk_style <- hierarchy$pk_style %||% stats::setNames(
    ifelse(is.na(hierarchy$parent), "root", "prefix"), hierarchy$names
  )
  for (t in hierarchy$names) {
    if (identical(roles[[t]], "lookup")) {
      out[[t]] <- first[[t]]
    } else {
      parts <- lapply(collected, `[[`, t)
      df_t <- rbind_rows(parts)
      if (is.null(df_t)) df_t <- first[[t]][0, , drop = FALSE]
      if (nrow(df_t) && identical(pk_style[[t]], "surrogate") && !is.na(hierarchy$own[[t]])) {
        df_t[[hierarchy$own[[t]]]] <- seq_len(nrow(df_t))
      }
      rownames(df_t) <- NULL
      out[[t]] <- df_t
    }
  }
  out
}
