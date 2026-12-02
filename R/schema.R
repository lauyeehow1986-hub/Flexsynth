#' Declare a foreign-key relationship between two tables
#'
#' Defines a directed edge `child(fk) -> parent(pk)` for [rel_schema()].
#'
#' @param child Name of the child (referencing) table.
#' @param fk Character vector of foreign-key column(s) in `child`.
#' @param parent Name of the parent (referenced) table.
#' @param pk Character vector of primary-key column(s) in `parent` (defaults to
#'   `fk`).
#' @param driver Logical; if `TRUE`, designates `parent` as the primary driver
#'   table controlling row counts and unit grouping for `child` when `child`
#'   has multiple parents (Star / Fan schemas).
#' @param coherent_via Optional intermediate table name when this edge forms a
#'   redundant shortcut in a Diamond FK DAG (`child -> via -> parent`).
#'
#' @return A `flexsynth_fk` object.
#' @export
#' @examples
#' rel_fk("admissions", "patient_id", "patients", "patient_id", driver = TRUE)
rel_fk <- function(child, fk, parent, pk = fk, driver = FALSE,
                   coherent_via = NULL) {
  if (!is.character(child) || length(child) != 1L || !nzchar(child)) {
    stop("`child` must be a single non-empty table name.", call. = FALSE)
  }
  if (!is.character(parent) || length(parent) != 1L || !nzchar(parent)) {
    stop("`parent` must be a single non-empty table name.", call. = FALSE)
  }
  if (identical(child, parent)) {
    stop("self-referential foreign keys are not supported.", call. = FALSE)
  }
  if (!is.character(fk) || !length(fk) || any(!nzchar(fk))) {
    stop("`fk` must be a non-empty character vector.", call. = FALSE)
  }
  if (!is.character(pk) || length(pk) != length(fk) || any(!nzchar(pk))) {
    stop("`pk` must be a character vector of the same length as `fk`.", call. = FALSE)
  }
  if (!is.logical(driver) || length(driver) != 1L || is.na(driver)) {
    stop("`driver` must be a single TRUE/FALSE.", call. = FALSE)
  }
  if (!is.null(coherent_via) && (!is.character(coherent_via) || length(coherent_via) != 1L)) {
    stop("`coherent_via` must be NULL or a single table name.", call. = FALSE)
  }
  structure(
    list(child = child, fk = fk, parent = parent, pk = pk,
         driver = isTRUE(driver), coherent_via = coherent_via),
    class = "flexsynth_fk"
  )
}

#' Declare a compositional sum-conservation rule across parent and child tables
#'
#' Ensures that for every parent record with at least one child record, the
#' child column's values sum to the parent column's value (`total == sum(lines)`).
#'
#' @param parent_table Name of the parent table.
#' @param parent_col Name of the parent total column.
#' @param child_table Name of the child table.
#' @param child_col Name of the child component column.
#' @param tol Numeric tolerance used when verifying conservation.
#'
#' @return A `flexsynth_sum_rule` object.
#' @export
#' @examples
#' rule_sum("claims", "total_cost", "claim_lines", "line_cost")
rule_sum <- function(parent_table, parent_col, child_table, child_col,
                     tol = 1e-6) {
  for (nm in c("parent_table", "parent_col", "child_table", "child_col")) {
    val <- get(nm)
    if (!is.character(val) || length(val) != 1L || !nzchar(val)) {
      stop(sprintf("`%s` must be a single non-empty string.", nm), call. = FALSE)
    }
  }
  structure(
    list(parent_table = parent_table, parent_col = parent_col,
         child_table = child_table, child_col = child_col, tol = tol),
    class = "flexsynth_sum_rule"
  )
}

# Topological sort of directed DAG (parents -> children).
topo_order_dag <- function(tn, parents_of) {
  done <- character(0)
  remaining <- tn
  while (length(remaining)) {
    ready <- remaining[vapply(remaining, function(t) {
      ps <- parents_of[[t]]
      !length(ps) || all(ps %in% done)
    }, logical(1))]
    if (!length(ready)) {
      stop("table hierarchy is cyclic or references a missing parent.",
           call. = FALSE)
    }
    done <- c(done, ready)
    remaining <- setdiff(remaining, ready)
  }
  done
}

#' Build a multi-table relational schema for Star, Fan, Snowflake, and DAG synthesis
#'
#' Declares primary keys, foreign-key edges ([rel_fk()]), table roles
#' (`"entity"`, `"fact"`, `"lookup"`, `"bridge"`), sibling latent bridging for
#' Fan schemas (`sibling_bridge`), and sum-conservation rules ([rule_sum()]) for
#' [synth_linked()].
#'
#' @param tables Named list of input `data.frame`s.
#' @param fks List of [rel_fk()] edge objects.
#' @param roles Optional named list or character vector of table roles in
#'   `c("entity", "fact", "lookup", "bridge")`. Unspecified tables default to
#'   `"fact"` if they reference parents, else `"entity"`. `"lookup"` tables are
#'   kept immutable (copied verbatim) and carry sensitivity 0 under Track B DP.
#' @param pk Named list of primary-key column vectors per table.
#' @param structures Optional named list of per-table `structure` formulas.
#' @param privacy_root Optional name of the root entity table used as the
#'   privacy unit in Track B DP releases.
#' @param sibling_bridge Strategy for preserving cross-sibling correlation in
#'   `1:N` + `1:M` Fan schemas (`"none"`, `"cluster"`, or `"summary"`).
#' @param sum_rules Optional list of [rule_sum()] objects.
#'
#' @return A `rel_schema` object.
#' @export
#' @examples
#' patients <- data.frame(patient_id = 1:10, age = 50:59)
#' adm <- data.frame(admission_id = 1:10, patient_id = 1:10, los = 2:11)
#' rel_schema(
#'   list(patients = patients, admissions = adm),
#'   pk = list(patients = "patient_id", admissions = "admission_id"),
#'   fks = list(rel_fk("admissions", "patient_id", "patients", "patient_id"))
#' )
rel_schema <- function(tables,
                       fks = list(),
                       roles = NULL,
                       pk = NULL,
                       structures = NULL,
                       privacy_root = NULL,
                       sibling_bridge = c("none", "cluster", "summary"),
                       sum_rules = NULL) {
  sibling_bridge <- match.arg(sibling_bridge)
  if (!is.list(tables) || is.null(names(tables)) || any(!nzchar(names(tables)))) {
    stop("`tables` must be a named list of data.frames.", call. = FALSE)
  }
  tn <- names(tables)
  if (!all(vapply(tables, is.data.frame, logical(1)))) {
    stop("every element of `tables` must be a data.frame.", call. = FALSE)
  }
  if (!is.list(fks) || (length(fks) && !all(vapply(fks, inherits, logical(1), "flexsynth_fk")))) {
    stop("`fks` must be a list of rel_fk() objects.", call. = FALSE)
  }

  # Validate FKs reference valid tables and columns
  for (e in fks) {
    if (!(e$child %in% tn)) {
      stop(sprintf("FK references unknown child table '%s'.", e$child), call. = FALSE)
    }
    if (!(e$parent %in% tn)) {
      stop(sprintf("FK references unknown parent table '%s'.", e$parent), call. = FALSE)
    }
    miss_c <- setdiff(e$fk, names(tables[[e$child]]))
    if (length(miss_c)) {
      stop(sprintf("FK column(s) %s not found in child table '%s'.",
                   paste(miss_c, collapse = ", "), e$child), call. = FALSE)
    }
    miss_p <- setdiff(e$pk, names(tables[[e$parent]]))
    if (length(miss_p)) {
      stop(sprintf("PK column(s) %s not found in parent table '%s'.",
                   paste(miss_p, collapse = ", "), e$parent), call. = FALSE)
    }
  }

  # Resolve PKs
  if (is.null(pk)) pk <- list()
  pk_map <- stats::setNames(vector("list", length(tn)), tn)
  for (t in tn) {
    kt <- pk[[t]]
    if (is.null(kt)) {
      # Fall back to first column if structures supplied, else first col
      if (!is.null(structures[[t]])) {
        kt <- all.vars(structures[[t]])
      } else {
        kt <- names(tables[[t]])[1L]
      }
    }
    if (!is.character(kt) || !length(kt)) {
      stop(sprintf("pk[['%s']] must be a non-empty character vector.", t), call. = FALSE)
    }
    miss <- setdiff(kt, names(tables[[t]]))
    if (length(miss)) {
      stop(sprintf("pk[['%s']] names column(s) not in '%s': %s",
                   t, t, paste(miss, collapse = ", ")), call. = FALSE)
    }
    if (anyDuplicated(key_string(tables[[t]], kt))) {
      stop(sprintf("table '%s' has duplicate rows for its key (%s); keys must identify rows uniquely.",
                   t, paste(kt, collapse = ", ")), call. = FALSE)
    }
    pk_map[[t]] <- kt
  }

  # Resolve roles
  valid_roles <- c("entity", "fact", "lookup", "bridge")
  role_map <- stats::setNames(rep("entity", length(tn)), tn)
  out_fks <- stats::setNames(vector("list", length(tn)), tn)
  for (t in tn) out_fks[[t]] <- Filter(function(e) e$child == t, fks)

  for (t in tn) {
    if (!is.null(roles) && !is.null(roles[[t]])) {
      r <- as.character(roles[[t]])
      if (!(r %in% valid_roles)) {
        stop(sprintf("invalid role '%s' for table '%s'; expected entity/fact/lookup/bridge.",
                     r, t), call. = FALSE)
      }
      role_map[[t]] <- r
    } else if (length(out_fks[[t]]) > 0L) {
      role_map[[t]] <- "fact"
    } else {
      role_map[[t]] <- "entity"
    }
  }

  # Topological sort over all edges (parent -> child)
  parents_of <- stats::setNames(
    lapply(tn, function(t) unique(vapply(out_fks[[t]], `[[`, character(1), "parent"))),
    tn
  )
  ord <- topo_order_dag(tn, parents_of)

  # Detect Diamond / Transitive FKs: edge (C -> A) is coherent via (C -> B -> A)
  # when all real rows agree with B[C.fk_B].fk_BA (or explicitly declared).
  all_fks <- vector("list", length(fks))
  for (idx in seq_along(fks)) {
    e <- fks[[idx]]
    e$diamond <- FALSE
    e$via_parent <- NULL
    e$via_fk <- NULL
    e$via_parent_pk <- NULL
    e$via_target_fk <- NULL

    c_edges <- out_fks[[e$child]]
    candidates <- if (!is.null(e$coherent_via)) {
      Filter(function(x) identical(x$parent, e$coherent_via) ||
               identical(x$fk, e$coherent_via), c_edges)
    } else {
      Filter(function(x) x$parent != e$parent, c_edges)
    }
    for (ce in candidates) {
      b <- ce$parent
      b_to_a <- Filter(function(x) x$parent == e$parent && identical(x$pk, e$pk),
                       out_fks[[b]])
      if (!length(b_to_a)) next
      ba <- b_to_a[[1L]]
      # Check empirical consistency on real rows
      c_key_b <- key_string(tables[[e$child]], ce$fk)
      b_pk    <- key_string(tables[[b]], ce$pk)
      m_idx   <- match(c_key_b, b_pk)
      if (anyNA(m_idx)) next
      lhs <- key_string(tables[[e$child]], e$fk)
      rhs <- key_string(tables[[b]][m_idx, , drop = FALSE], ba$fk)
      if (identical(lhs, rhs)) {
        e$diamond <- TRUE
        e$via_parent <- b
        e$via_fk <- ce$fk
        e$via_parent_pk <- ce$pk
        e$via_target_fk <- ba$fk
        break
      }
    }
    if (!is.null(e$coherent_via) && !isTRUE(e$diamond)) {
      stop(sprintf(paste0(
        "rel_fk(): coherent_via = '%s' for %s(%s) -> %s(%s) did not match ",
        "an empirically consistent transitive path."),
        e$coherent_via, e$child, paste(e$fk, collapse = ","),
        e$parent, paste(e$pk, collapse = ",")), call. = FALSE)
    }
    all_fks[[idx]] <- e
  }

  # Rebuild per-table edges + choose driver parent + classify PK style
  parent_drv <- stats::setNames(rep(NA_character_, length(tn)), tn)
  fk_drv     <- stats::setNames(vector("list", length(tn)), tn)
  ppk_drv    <- stats::setNames(vector("list", length(tn)), tn)
  own_col    <- stats::setNames(rep(NA_character_, length(tn)), tn)
  pk_style   <- stats::setNames(rep("root", length(tn)), tn)
  sec_fks    <- stats::setNames(vector("list", length(tn)), tn)
  dia_fks    <- stats::setNames(vector("list", length(tn)), tn)

  for (t in tn) {
    efks <- Filter(function(e) e$child == t, all_fks)
    dia  <- Filter(function(e) isTRUE(e$diamond), efks)
    nond <- Filter(function(e) !isTRUE(e$diamond), efks)
    dia_fks[[t]] <- dia
    if (length(nond)) {
      # Driver priority: explicit driver=TRUE, else first non-lookup parent, else first
      is_drv <- vapply(nond, function(e) isTRUE(e$driver), logical(1))
      if (any(is_drv)) {
        d_idx <- which(is_drv)[1L]
      } else {
        non_lk <- which(vapply(nond, function(e) role_map[[e$parent]] != "lookup", logical(1)))
        d_idx <- if (length(non_lk)) non_lk[1L] else 1L
      }
      drv <- nond[[d_idx]]
      parent_drv[[t]] <- drv$parent
      fk_drv[[t]]     <- drv$fk
      ppk_drv[[t]]    <- drv$pk
      sec_fks[[t]]    <- nond[-d_idx]

      kt <- pk_map[[t]]
      fk_all <- unlist(lapply(efks, `[[`, "fk"))
      if (length(kt) > length(drv$fk) && identical(kt[seq_along(drv$fk)], drv$fk)) {
        pk_style[[t]] <- "prefix"
        own_col[[t]]  <- kt[length(kt)]
      } else if (role_map[[t]] == "bridge" ||
                 (length(kt) >= 2L && all(kt %in% fk_all))) {
        pk_style[[t]] <- "bridge"
      } else if (length(kt) == 1L && !(kt %in% fk_all)) {
        pk_style[[t]] <- "surrogate"
        own_col[[t]]  <- kt
      } else {
        pk_style[[t]] <- "composite"
      }
    } else {
      pk_style[[t]] <- if (role_map[[t]] == "lookup") "lookup" else "root"
    }
  }

  # Build default structures per table
  st_map <- stats::setNames(vector("list", length(tn)), tn)
  for (t in tn) {
    if (!is.null(structures) && !is.null(structures[[t]])) {
      st_map[[t]] <- parse_structure(structures[[t]], tables[[t]])
    } else {
      sv <- if (!is.na(parent_drv[[t]]) && pk_style[[t]] == "prefix") {
        pk_map[[t]]
      } else if (!is.na(parent_drv[[t]]) && pk_style[[t]] == "surrogate") {
        pk_map[[t]]
      } else {
        pk_map[[t]]
      }
      f <- stats::as.formula(paste("~", paste(sv, collapse = " / ")))
      st_map[[t]] <- parse_structure(f, tables[[t]])
    }
  }

  # Validate privacy_root
  if (!is.null(privacy_root)) {
    if (!is.character(privacy_root) || length(privacy_root) != 1L || !(privacy_root %in% tn)) {
      stop("`privacy_root` must name a table in `tables`.", call. = FALSE)
    }
  }

  # Validate sum_rules
  if (is.null(sum_rules)) sum_rules <- list()
  if (inherits(sum_rules, "flexsynth_sum_rule")) sum_rules <- list(sum_rules)
  for (sr in sum_rules) {
    if (!inherits(sr, "flexsynth_sum_rule")) {
      stop("`sum_rules` must be a list of rule_sum() objects.", call. = FALSE)
    }
    if (!(sr$parent_table %in% tn) || !(sr$child_table %in% tn)) {
      stop("rule_sum() names an unknown table.", call. = FALSE)
    }
    if (!(sr$parent_col %in% names(tables[[sr$parent_table]])) ||
        !(sr$child_col %in% names(tables[[sr$child_table]]))) {
      stop("rule_sum() names an unknown column.", call. = FALSE)
    }
  }

  structure(
    list(
      names          = tn,
      structure      = st_map,
      keys           = pk_map,
      roles          = role_map,
      fks            = all_fks,
      parent         = parent_drv,
      fk             = fk_drv,
      parent_pk      = ppk_drv,
      own            = own_col,
      pk_style       = pk_style,
      secondary_fks  = sec_fks,
      diamond_fks    = dia_fks,
      order          = ord,
      privacy_root   = privacy_root,
      sibling_bridge = sibling_bridge,
      sum_rules      = sum_rules
    ),
    class = c("rel_schema", "flexsynth_hierarchy")
  )
}

#' @export
print.rel_schema <- function(x, ...) {
  cat("<rel_schema>", length(x$names), "table(s); sibling_bridge:", x$sibling_bridge, "\n")
  for (t in x$order) {
    p <- x$parent[[t]]
    rel <- if (is.na(p)) paste0("[", x$roles[[t]], "]")
           else paste0("[", x$roles[[t]], "] -> ", p)
    cat(sprintf("  - %-14s pk=(%s)  %s\n",
                t, paste(x$keys[[t]], collapse = ","), rel))
  }
  invisible(x)
}

#' Coerce an external schema object to a `rel_schema`
#'
#' @param x Object to coerce (e.g. a `dm` object when the `dm` package is installed).
#' @param ... Additional arguments passed to [rel_schema()].
#' @return A `rel_schema` object.
#' @export
#' @examples
#' p <- data.frame(patient_id = 1:10, age = 41:50)
#' sch <- rel_schema(list(p = p), pk = list(p = "patient_id"))
#' inherits(as_rel_schema(sch), "rel_schema")
as_rel_schema <- function(x, ...) {
  UseMethod("as_rel_schema")
}

#' @export
as_rel_schema.rel_schema <- function(x, ...) x

#' @export
as_rel_schema.dm <- function(x, ...) {
  if (!requireNamespace("dm", quietly = TRUE)) {
    stop("converting a `dm` object requires the 'dm' package.", call. = FALSE)
  }
  tabs <- dm::dm_get_tables(x)
  tabs <- lapply(tabs, as.data.frame)
  pks_df <- dm::dm_get_all_pks(x)
  pk_list <- stats::setNames(vector("list", length(tabs)), names(tabs))
  for (i in seq_len(nrow(pks_df))) {
    pk_list[[pks_df$table[i]]] <- unlist(pks_df$pk_col[[i]])
  }
  fks_df <- dm::dm_get_all_fks(x)
  fk_list <- lapply(seq_len(nrow(fks_df)), function(i) {
    rel_fk(
      child  = fks_df$child_table[i],
      fk     = unlist(fks_df$child_fk_cols[[i]]),
      parent = fks_df$parent_table[i],
      pk     = unlist(fks_df$parent_key_cols[[i]])
    )
  })
  rel_schema(tabs, fks = fk_list, pk = pk_list, ...)
}

# Compile legacy `keys` + `structures` specification into a `rel_schema`.
keys_to_rel_schema <- function(tables, structures, keys) {
  tn <- names(tables)
  sig <- vapply(tn, function(t) paste(keys[[t]], collapse = "\r"), character(1))
  if (anyDuplicated(sig)) {
    stop("two tables share identical key columns; cannot infer the hierarchy.",
         call. = FALSE)
  }
  pm <- derive_parent_map(keys)
  fks <- list()
  for (t in tn) {
    p <- pm$parent[[t]]
    if (!is.na(p)) {
      fks[[length(fks) + 1L]] <- rel_fk(
        child = t, fk = pm$fk[[t]], parent = p, pk = pm$fk[[t]], driver = TRUE
      )
    }
  }
  roles <- stats::setNames(
    ifelse(is.na(pm$parent), "entity", "fact"), tn
  )
  rel_schema(tables = tables, fks = fks, roles = roles, pk = keys,
             structures = structures)
}
