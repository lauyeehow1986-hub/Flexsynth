#!/usr/bin/env Rscript
# Standalone Stepwise Table-Addition, OSVI, and PASV Weak-Table Benchmarker for flexsynth >= 0.3.6

suppressPackageStartupMessages({
  library(flexsynth)
})

enumerate_topo_orders <- function(nodes, edges, max_orders = 24L) {
  in_deg <- stats::setNames(integer(length(nodes)), nodes)
  adj <- stats::setNames(vector("list", length(nodes)), nodes)
  if (!is.null(edges) && nrow(edges) > 0L) {
    for (i in seq_len(nrow(edges))) {
      p <- as.character(edges$parent[i])
      c <- as.character(edges$child[i])
      adj[[p]] <- unique(c(adj[[p]], c))
      in_deg[[c]] <- in_deg[[c]] + 1L
    }
  }
  results <- list()
  backtrack <- function(path, deg) {
    if (length(results) >= max_orders) return(invisible(NULL))
    if (length(path) == length(nodes)) {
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
  backtrack(character(0), in_deg)
  results
}

cardinality_shape_similarity <- function(real_parent_pk, real_child_fk, syn_parent_pk, syn_child_fk) {
  rc <- as.numeric(tabulate(match(real_child_fk, real_parent_pk), nbins = length(real_parent_pk)))
  sc <- as.numeric(tabulate(match(syn_child_fk, syn_parent_pk), nbins = length(syn_parent_pk)))
  ks <- suppressWarnings(stats::ks.test(rc, sc)$statistic)
  unname(1 - as.numeric(ks))
}

extract_first_replicate <- function(res) {
  obj <- as.list(res)
  if (length(obj) > 0L && !is.data.frame(obj[[1L]]) && is.list(obj[[1L]])) {
    return(obj[[1L]])
  }
  obj
}

marginal_similarity <- function(real_df, syn_df, drop_cols = character(0)) {
  cols <- setdiff(intersect(names(real_df), names(syn_df)), drop_cols)
  if (length(cols) == 0L) return(1.0)
  scores <- vapply(cols, function(col) {
    r <- real_df[[col]]
    s <- syn_df[[col]]
    r_na <- mean(is.na(r))
    s_na <- mean(is.na(s))
    r_ok <- r[!is.na(r)]
    s_ok <- s[!is.na(s)]
    if (length(r_ok) == 0L || length(s_ok) == 0L) return(1 - abs(r_na - s_na))
    if (is.numeric(r_ok) || inherits(r_ok, c("Date", "POSIXt", "difftime"))) {
      ks <- suppressWarnings(stats::ks.test(as.numeric(r_ok), as.numeric(s_ok))$statistic)
      sim <- 1 - as.numeric(ks)
    } else {
      lvls <- union(as.character(r_ok), as.character(s_ok))
      pr <- table(factor(as.character(r_ok), levels = lvls)) / length(r_ok)
      ps <- table(factor(as.character(s_ok), levels = lvls)) / length(s_ok)
      sim <- 1 - 0.5 * sum(abs(pr - ps))
    }
    max(0, min(1, sim * (1 - abs(r_na - s_na))))
  }, numeric(1))
  mean(scores, na.rm = TRUE)
}

run_stepwise_benchmark <- function(tables, roles, pk, fks, order, m = 3L, seed = 42L) {
  rows <- vector("list", length(order))
  prev_u <- NA_real_
  for (k in seq_along(order)) {
    sub_names <- order[seq_len(k)]
    sub_tabs  <- tables[sub_names]
    sub_roles <- roles[sub_names]
    sub_pk    <- pk[sub_names]
    sub_fks   <- Filter(function(fk) fk$child %in% sub_names && fk$parent %in% sub_names, fks)

    sch <- rel_schema(tables = sub_tabs, roles = sub_roles, pk = sub_pk, fks = sub_fks)
    res <- synth_linked(sch, m = m, seed = seed + k)
    lnk <- check_linkage(res, verbose = FALSE)
    syn <- extract_first_replicate(res)

    local_scores <- vapply(sub_names, function(nm) {
      key_cols <- unique(c(sub_pk[[nm]], vapply(Filter(function(x) x$child == nm, sub_fks), `[[`, character(1), "child_col")))
      marginal_similarity(sub_tabs[[nm]], syn[[nm]], drop_cols = key_cols)
    }, numeric(1))

    card_scores <- if (length(sub_fks) > 0L) {
      vapply(sub_fks, function(fk) {
        cardinality_shape_similarity(
          sub_tabs[[fk$parent]][[fk$parent_col]],
          sub_tabs[[fk$child]][[fk$child_col]],
          syn[[fk$parent]][[fk$parent_col]],
          syn[[fk$child]][[fk$child_col]]
        )
      }, numeric(1))
    } else 1.0

    u_join <- 0.6 * mean(local_scores, na.rm = TRUE) + 0.4 * mean(card_scores, na.rm = TRUE)
    delta_u <- if (is.na(prev_u)) 0.0 else (u_join - prev_u)
    prev_u <- u_join

    rows[[k]] <- data.frame(
      step = k,
      added_table = order[k],
      n_tables = k,
      linkage_ok = isTRUE(attr(lnk, "ok")),
      u_local_added = unname(local_scores[[order[k]]]),
      mean_cardinality_sim = mean(card_scores, na.rm = TRUE),
      u_join = u_join,
      delta_u = delta_u,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}
