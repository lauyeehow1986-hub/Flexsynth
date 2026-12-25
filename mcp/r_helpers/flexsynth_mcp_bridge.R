#!/usr/bin/env Rscript
# JSON CLI Bridge (v3) for flexsynth-relational-lab FastMCP Server (8 Tools)

suppressPackageStartupMessages({
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript flexsynth_mcp_bridge.R <request.json> <response.json>")
}
req_path <- args[[1L]]
res_path <- args[[2L]]

write_resp <- function(obj) {
  writeLines(jsonlite::toJSON(obj, auto_unbox = TRUE, pretty = TRUE, na = "null"), res_path)
}

source_dropin_file <- function(dropin_dir, fname) {
  fp <- file.path(dropin_dir, fname)
  if (file.exists(fp)) {
    source(fp, local = FALSE)
    return(TRUE)
  }
  FALSE
}

normalize_spec_fks_for_v04 <- function(fks_raw) {
  lapply(fks_raw, function(fk) {
    list(
      child = as.character(if (!is.null(fk$child)) fk$child else fk$child_table)[[1L]],
      fk = as.character(if (!is.null(fk$fk)) fk$fk else fk$child_col)[[1L]],
      parent = as.character(if (!is.null(fk$parent)) fk$parent else fk$parent_table)[[1L]],
      pk = as.character(if (!is.null(fk$pk)) fk$pk else fk$parent_col)[[1L]],
      driver = isTRUE(fk$driver),
      coherent_via = if (is.null(fk$coherent_via)) NULL else as.character(fk$coherent_via)[[1L]]
    )
  })
}

enumerate_topo_orders <- function(nodes, fks, max_orders = 24L) {
  in_deg <- stats::setNames(integer(length(nodes)), nodes)
  adj <- stats::setNames(vector("list", length(nodes)), nodes)
  for (fk in fks) {
    p <- as.character(fk$parent)
    c <- as.character(fk$child)
    if (!(c %in% adj[[p]])) {
      adj[[p]] <- c(adj[[p]], c)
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

classify_topology <- function(nodes, fks) {
  in_deg <- stats::setNames(integer(length(nodes)), nodes)
  out_deg <- stats::setNames(integer(length(nodes)), nodes)
  for (fk in fks) {
    out_deg[[fk$parent]] <- out_deg[[fk$parent]] + 1L
    in_deg[[fk$child]] <- in_deg[[fk$child]] + 1L
  }
  n_roots <- sum(in_deg == 0L)
  n_sinks <- sum(out_deg == 0L)
  max_in <- max(c(0L, in_deg))
  max_out <- max(c(0L, out_deg))

  if (n_roots > 1L && n_sinks == 1L && max_in > 1L) return("star")
  if (n_roots == 1L && max_out > 1L && max_in == 1L) return("fan")
  if (n_roots == 1L && max_in > 1L && max_out > 1L) return("diamond")
  if (any(in_deg > 0L & out_deg > 0L)) return("snowflake")
  "hybrid"
}

cardinality_shape_similarity <- function(real_parent_pk, real_child_fk, syn_parent_pk, syn_child_fk) {
  rc <- as.numeric(tabulate(match(real_child_fk, real_parent_pk), nbins = length(real_parent_pk)))
  sc <- as.numeric(tabulate(match(syn_child_fk, syn_parent_pk), nbins = length(syn_parent_pk)))
  ks <- suppressWarnings(stats::ks.test(rc, sc)$statistic)
  unname(1 - as.numeric(ks))
}

marginal_similarity <- function(real_df, syn_df, drop_cols = character(0)) {
  cols <- setdiff(intersect(names(real_df), names(syn_df)), drop_cols)
  if (length(cols) == 0L) return(list(mean_sim = 1.0, na_drift = 0.0))
  sims <- numeric(length(cols))
  na_drifts <- numeric(length(cols))
  for (i in seq_along(cols)) {
    col <- cols[[i]]
    r <- real_df[[col]]; s <- syn_df[[col]]
    na_drifts[[i]] <- abs(mean(is.na(r)) - mean(is.na(s)))
    r_ok <- r[!is.na(r)]; s_ok <- s[!is.na(s)]
    if (length(r_ok) == 0L || length(s_ok) == 0L) {
      sims[[i]] <- 1 - na_drifts[[i]]
    } else if (is.numeric(r_ok) || inherits(r_ok, c("Date", "POSIXt", "difftime"))) {
      ks <- suppressWarnings(stats::ks.test(as.numeric(r_ok), as.numeric(s_ok))$statistic)
      sims[[i]] <- max(0, min(1, 1 - as.numeric(ks)))
    } else {
      lvls <- union(as.character(r_ok), as.character(s_ok))
      pr <- table(factor(as.character(r_ok), levels = lvls)) / length(r_ok)
      ps <- table(factor(as.character(s_ok), levels = lvls)) / length(s_ok)
      sims[[i]] <- max(0, min(1, 1 - 0.5 * sum(abs(pr - ps))))
    }
  }
  list(mean_sim = mean(sims, na.rm = TRUE), na_drift = mean(na_drifts, na.rm = TRUE))
}

extract_first_rep <- function(res) {
  obj <- as.list(res)
  if (length(obj) > 0L && !is.data.frame(obj[[1L]]) && is.list(obj[[1L]])) {
    return(obj[[1L]])
  }
  obj
}

build_fk_list <- function(fks_raw) {
  lapply(fks_raw, function(fk) {
    c_col <- if (!is.null(fk$fk)) fk$fk else fk$child_col
    p_col <- if (!is.null(fk$pk)) fk$pk else fk$parent_col
    flexsynth::rel_fk(fk$child, c_col, fk$parent, p_col)
  })
}

score_tables <- function(real_tabs, syn_tabs, schema_spec) {
  nodes <- names(real_tabs)
  fks <- schema_spec$fks
  pk <- schema_spec$pk

  rows <- lapply(nodes, function(nm) {
    child_fks <- Filter(function(fk) fk$child == nm, fks)
    c_cols <- vapply(child_fks, function(x) if (!is.null(x$fk)) x$fk else x$child_col, character(1))
    key_cols <- unique(c(pk[[nm]], c_cols))
    ms <- marginal_similarity(real_tabs[[nm]], syn_tabs[[nm]], drop_cols = key_cols)

    card_sim <- if (length(child_fks) > 0L) {
      mean(vapply(child_fks, function(fk) {
        c_col <- if (!is.null(fk$fk)) fk$fk else fk$child_col
        p_col <- if (!is.null(fk$pk)) fk$pk else fk$parent_col
        cardinality_shape_similarity(
          real_tabs[[fk$parent]][[p_col]],
          real_tabs[[fk$child]][[c_col]],
          syn_tabs[[fk$parent]][[p_col]],
          syn_tabs[[fk$child]][[c_col]]
        )
      }, numeric(1)), na.rm = TRUE)
    } else 1.0

    pmse_val <- tryCatch({
      d <- flexsynth::diagnose(real_tabs[[nm]], syn_tabs[[nm]])
      if (!is.null(d$propensity$pmse)) as.numeric(d$propensity$pmse) else NA_real_
    }, error = function(e) NA_real_)

    tags <- character(0)
    if (ms$mean_sim < 0.80) tags <- c(tags, "MARGINAL_DRIFT")
    if (card_sim < 0.75) tags <- c(tags, "CARDINALITY_DRIFT")
    if (ms$na_drift > 0.02) tags <- c(tags, "MISSINGNESS_CASCADE")
    if (!is.na(pmse_val) && pmse_val > 0.15) tags <- c(tags, "PMSE_SPIKE")
    if (length(tags) == 0L) tags <- "HEALTHY"

    composite <- 0.55 * ms$mean_sim + 0.35 * card_sim + 0.10 * max(0, 1 - ms$na_drift * 5)
    list(
      table = nm,
      composite_score = round(composite, 4),
      marginal_similarity = round(ms$mean_sim, 4),
      cardinality_similarity = round(card_sim, 4),
      na_rate_drift = round(ms$na_drift, 4),
      pmse = if (is.na(pmse_val)) NULL else round(pmse_val, 5),
      bottleneck_tags = tags
    )
  })
  ord <- order(vapply(rows, function(x) x$composite_score, numeric(1)))
  rows[ord]
}

main <- function() {
  req <- jsonlite::fromJSON(req_path, simplifyVector = FALSE)
  action <- req$action
  p <- req$payload
  dropin_dir <- p$`_dropin_r_dir`

  if (action == "inspect_dag") {
    spec <- jsonlite::fromJSON(p$schema_json_path, simplifyVector = FALSE)
    nodes <- names(spec$roles)
    orders <- enumerate_topo_orders(nodes, spec$fks, max_orders = as.integer(p$max_enum))
    topo <- classify_topology(nodes, spec$fks)
    write_resp(list(
      ok = TRUE,
      topology = topo,
      is_acyclic = length(orders) > 0L,
      n_tables = length(nodes),
      n_edges = length(spec$fks),
      enumerated_order_count = length(orders),
      topological_orders = orders
    ))
    return(invisible(NULL))
  }

  if (action %in% c("score_driver_fks", "order_fks_cmi")) {
    if (!source_dropin_file(dropin_dir, "rel_ordering.R")) {
      write_resp(list(ok = FALSE, error = "pkg_dropin/R/rel_ordering.R not found."))
      return(invisible(NULL))
    }
    real_tabs <- readRDS(p$data_rds_path)
    spec <- jsonlite::fromJSON(p$schema_json_path, simplifyVector = FALSE)
    fks_norm <- normalize_spec_fks_for_v04(spec$fks)
    ctrl <- sibling_control(
      n_bins = as.integer(p$n_bins),
      max_levels = as.integer(p$max_levels),
      max_rows = as.integer(p$max_rows)
    )

    child_tables <- unique(vapply(fks_norm, `[[`, character(1L), "child"))
    if (!is.null(p$child_table) && nzchar(p$child_table)) {
      child_tables <- intersect(child_tables, as.character(p$child_table))
    }

    if (action == "score_driver_fks") {
      scores_out <- list()
      selected_map <- list()
      for (c_nm in child_tables) {
        c_fks <- Filter(function(x) identical(x$child, c_nm), fks_norm)
        if (length(c_fks) == 0L) next
        sc_df <- score_driver_fks(
          child_name = c_nm, tables = real_tabs, fks = c_fks,
          roles = spec$roles, pk = spec$pk, control = ctrl
        )
        scores_out[[c_nm]] <- sc_df
        selected_map[[c_nm]] <- sc_df$parent[sc_df$selected_driver][[1L]]
      }
      write_resp(list(
        ok = TRUE,
        selected_drivers = selected_map,
        driver_scores = scores_out
      ))
      return(invisible(NULL))
    }

    if (action == "order_fks_cmi") {
      fk_orders <- list()
      cmi_traces <- list()
      resolved_all <- list()
      for (c_nm in unique(vapply(fks_norm, `[[`, character(1L), "child"))) {
        c_fks <- Filter(function(x) identical(x$child, c_nm), fks_norm)
        if (length(c_fks) == 1L) {
          c_fks[[1L]]$driver <- TRUE
          resolved_all <- c(resolved_all, c_fks)
          if (c_nm %in% child_tables) fk_orders[[c_nm]] <- c_fks[[1L]]$fk
          next
        }
        sc_df <- score_driver_fks(
          child_name = c_nm, tables = real_tabs, fks = c_fks,
          roles = spec$roles, pk = spec$pk, control = ctrl
        )
        win_idx <- sc_df$fk_index[sc_df$selected_driver][[1L]]
        for (j in seq_along(c_fks)) c_fks[[j]]$driver <- (j == win_idx)
        res_cmi <- order_fks_cmi(
          child_name = c_nm, tables = real_tabs, fks = c_fks,
          pk = spec$pk, alpha = as.numeric(p$alpha), control = ctrl
        )
        resolved_all <- c(resolved_all, res_cmi$ordered_fks)
        if (c_nm %in% child_tables) {
          fk_orders[[c_nm]] <- res_cmi$fk_order
          cmi_traces[[c_nm]] <- res_cmi$cmi_trace
        }
      }

      sib_plans <- NULL
      if (isTRUE(p$include_sibling_plans)) {
        sib_plans <- order_siblings_cmi(tables = real_tabs, fks = resolved_all, pk = spec$pk, control = ctrl)
      }
      topo <- .topo_sort_with_sibling_order(
        table_names = names(real_tabs),
        fks = resolved_all,
        sibling_plans = if (is.null(sib_plans)) list() else sib_plans
      )
      write_resp(list(
        ok = TRUE,
        fk_orders = fk_orders,
        cmi_traces = cmi_traces,
        sibling_plans = sib_plans,
        recommended_topo_order = topo
      ))
      return(invisible(NULL))
    }
  }

  if (action == "diagnose_relational") {
    if (!source_dropin_file(dropin_dir, "diagnose_relational.R")) {
      if (requireNamespace("flexsynth", quietly = TRUE) &&
          exists("diagnose_relational", envir = asNamespace("flexsynth"))) {
        suppressPackageStartupMessages(library(flexsynth))
      } else {
        write_resp(list(ok = FALSE, error = "diagnose_relational() not found in pkg_dropin/R or installed flexsynth."))
        return(invisible(NULL))
      }
    }

    real_tabs <- readRDS(p$real_rds_path)
    syn_tabs  <- readRDS(p$syn_rds_path)
    spec      <- jsonlite::fromJSON(p$schema_json_path, simplifyVector = FALSE)
    orc_tabs  <- if (!is.null(p$syn_oracle_rds_path) && nzchar(p$syn_oracle_rds_path)) {
      readRDS(p$syn_oracle_rds_path)
    } else NULL

    d <- diagnose_relational(
      real = real_tabs,
      syn = syn_tabs,
      schema = spec,
      syn_oracle = orc_tabs,
      auto_oracle = isTRUE(p$auto_oracle),
      classifier = p$classifier,
      n_null = as.integer(p$n_null),
      null_mode = p$null_mode,
      k_folds = as.integer(p$k_folds),
      max_hops = as.integer(p$max_hops),
      seed = as.integer(p$seed)
    )

    plot_saved <- NULL
    if (!is.null(p$plot_output_path) && nzchar(p$plot_output_path)) {
      out_p <- p$plot_output_path
      dir.create(dirname(out_p), recursive = TRUE, showWarnings = FALSE)
      if (grepl("\\.pdf$", out_p, ignore.case = TRUE)) {
        grDevices::pdf(out_p, width = 12, height = 9)
      } else {
        grDevices::png(out_p, width = 1400, height = 1000, res = 130)
      }
      plot(d, which = "all")
      grDevices::dev.off()
      plot_saved <- out_p
    }

    write_resp(list(
      ok = TRUE,
      summary = d$summary,
      per_table = d$per_table,
      cardinality = d$cardinality,
      c2st_agg = d$c2st_agg,
      error_propagation = d$error_propagation,
      meta = d$meta,
      plot_saved = plot_saved
    ))
    return(invisible(NULL))
  }

  if (action == "rank_weak_tables") {
    suppressPackageStartupMessages(library(flexsynth))
    real_tabs <- readRDS(p$real_rds_path)
    syn_tabs <- readRDS(p$syn_rds_path)
    spec <- jsonlite::fromJSON(p$schema_json_path, simplifyVector = FALSE)
    board <- score_tables(real_tabs, syn_tabs, spec)
    write_resp(list(ok = TRUE, weakest_table = board[[1L]]$table, leaderboard = board))
    return(invisible(NULL))
  }

  if (action %in% c("audit_orders", "stepwise_addition")) {
    suppressPackageStartupMessages(library(flexsynth))
    real_tabs <- readRDS(p$data_rds_path)
    spec <- jsonlite::fromJSON(p$schema_json_path, simplifyVector = FALSE)
    nodes <- names(spec$roles)
    all_orders <- enumerate_topo_orders(nodes, spec$fks, max_orders = as.integer(if (!is.null(p$max_orders)) p$max_orders else p$n_perm))
    if (length(all_orders) == 0L) {
      write_resp(list(ok = FALSE, error = "Schema graph contains a cycle; no valid topological order exists."))
      return(invisible(NULL))
    }

    if (action == "audit_orders") {
      orders <- if (!is.null(p$orders) && length(p$orders) > 0L) lapply(p$orders, unlist) else all_orders
      results <- lapply(seq_along(orders), function(idx) {
        ord <- orders[[idx]]
        sch <- flexsynth::rel_schema(
          tables = real_tabs[ord],
          roles = spec$roles[ord],
          pk = spec$pk[ord],
          fks = build_fk_list(spec$fks)
        )
        res <- flexsynth::synth_linked(sch, m = as.integer(p$m), seed = as.integer(p$seed) + idx)
        lnk <- flexsynth::check_linkage(res, verbose = FALSE)
        syn <- extract_first_rep(res)
        board <- score_tables(real_tabs[ord], syn[ord], spec)
        u_mean <- mean(vapply(board, function(x) x$composite_score, numeric(1)))
        list(
          order = ord,
          linkage_ok = isTRUE(attr(lnk, "ok")),
          mean_composite_utility = round(u_mean, 4),
          weakest_table = board[[1L]]$table
        )
      })
      scores <- vapply(results, function(x) x$mean_composite_utility, numeric(1))
      osvi <- if (length(scores) > 1L && mean(scores) > 0) stats::sd(scores) / mean(scores) else 0.0
      best_idx <- which.max(scores)
      write_resp(list(
        ok = TRUE,
        n_orders_evaluated = length(results),
        osvi = round(osvi, 4),
        order_gain = round(max(scores) - min(scores), 4),
        recommended_order = results[[best_idx]]$order,
        order_results = results
      ))
      return(invisible(NULL))
    }

    if (action == "stepwise_addition") {
      ord <- if (!is.null(p$order) && length(p$order) > 0L) unlist(p$order) else all_orders[[1L]]
      eval_prefix <- function(sub_names, seed_offset) {
        sub_fks_raw <- Filter(function(fk) fk$child %in% sub_names && fk$parent %in% sub_names, spec$fks)
        sch <- flexsynth::rel_schema(
          tables = real_tabs[sub_names],
          roles = spec$roles[sub_names],
          pk = spec$pk[sub_names],
          fks = build_fk_list(sub_fks_raw)
        )
        res <- flexsynth::synth_linked(sch, m = as.integer(p$m), seed = as.integer(p$seed) + seed_offset)
        lnk <- flexsynth::check_linkage(res, verbose = FALSE)
        syn <- extract_first_rep(res)
        sub_spec <- list(roles = spec$roles[sub_names], pk = spec$pk[sub_names], fks = sub_fks_raw)
        board <- score_tables(real_tabs[sub_names], syn[sub_names], sub_spec)
        list(
          linkage_ok = isTRUE(attr(lnk, "ok")),
          u_join = mean(vapply(board, function(x) x$composite_score, numeric(1))),
          board = board
        )
      }

      trajectory <- list()
      prev_u <- NA_real_
      for (k in seq_along(ord)) {
        ev <- eval_prefix(ord[seq_len(k)], k)
        du <- if (is.na(prev_u)) 0.0 else (ev$u_join - prev_u)
        prev_u <- ev$u_join
        trajectory[[k]] <- list(
          step = k,
          added_table = ord[[k]],
          linkage_ok = ev$linkage_ok,
          u_join = round(ev$u_join, 4),
          delta_u = round(du, 4)
        )
      }

      pasv <- NULL
      if (isTRUE(p$compute_pasv)) {
        contrib <- stats::setNames(vector("list", length(nodes)), nodes)
        for (pi_idx in seq_along(all_orders)) {
          pi_ord <- all_orders[[pi_idx]]
          prev_val <- NA_real_
          for (k in seq_along(pi_ord)) {
            ev <- eval_prefix(pi_ord[seq_len(k)], pi_idx * 100L + k)
            du <- if (is.na(prev_val)) 0.0 else (ev$u_join - prev_val)
            prev_val <- ev$u_join
            tbl <- pi_ord[[k]]
            contrib[[tbl]] <- c(contrib[[tbl]], du)
          }
        }
        pasv <- lapply(nodes, function(nm) {
          vals <- contrib[[nm]]
          list(
            table = nm,
            phi_pasv = round(mean(vals, na.rm = TRUE), 4),
            sd_across_orders = round(if (length(vals) > 1L) stats::sd(vals, na.rm = TRUE) else 0.0, 4)
          )
        })
        pasv <- pasv[order(vapply(pasv, function(x) x$phi_pasv, numeric(1)))]
      }

      write_resp(list(
        ok = TRUE,
        evaluated_order = ord,
        stepwise_trajectory = trajectory,
        pasv_table_drag = pasv
      ))
      return(invisible(NULL))
    }
  }

  if (action == "run_testthat") {
    suppressPackageStartupMessages(library(testthat))
    pkg_path <- p$pkg_path
    t0 <- proc.time()[["elapsed"]]
    res <- tryCatch(
      testthat::test_local(pkg_path, reporter = "summary", stop_on_failure = FALSE),
      error = function(e) e
    )
    elapsed <- round(proc.time()[["elapsed"]] - t0, 2)
    if (inherits(res, "error")) {
      write_resp(list(ok = FALSE, error = conditionMessage(res), elapsed_sec = elapsed))
      return(invisible(NULL))
    }
    df_res <- as.data.frame(res)
    out <- list(
      ok = sum(df_res$failed) == 0L && sum(df_res$error) == 0L,
      passed = sum(df_res$passed),
      failed = sum(df_res$failed),
      skipped = sum(df_res$skipped),
      warnings = sum(df_res$warning),
      elapsed_sec = elapsed
    )
    if (isTRUE(p$run_cran_check)) {
      old_wd <- setwd(tempdir())
      on.exit(setwd(old_wd), add = TRUE)
      build_out <- system2("R", c("CMD", "build", "--no-manual", shQuote(pkg_path)), stdout = TRUE, stderr = TRUE)
      tarballs <- sort(list.files(".", pattern = "^flexsynth_.*\\.tar\\.gz$"), decreasing = TRUE)
      if (length(tarballs) > 0L) {
        chk_out <- system2("R", c("CMD", "check", "--as-cran", "--no-manual", shQuote(tarballs[[1L]])), stdout = TRUE, stderr = TRUE)
        out$cran_check_tail <- utils::tail(chk_out, 30L)
      } else {
        out$cran_check_tail <- utils::tail(build_out, 20L)
      }
    }
    write_resp(out)
    return(invisible(NULL))
  }

  write_resp(list(ok = FALSE, error = paste("Unknown action:", action)))
}

tryCatch(main(), error = function(e) {
  write_resp(list(ok = FALSE, error = conditionMessage(e)))
})
