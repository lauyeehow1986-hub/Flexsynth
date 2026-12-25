# Internal: Phase 3 linked multi-table joint synthesis (Track A). Not exported.
#
# Tables are synthesised parent-first. A root table (one whose key has no parent
# among the supplied tables) is synthesised with the single-table engine. Each
# child table is then generated from its already-synthesised parent so that:
#   * every child foreign key equals a real synthetic parent key (referential
#     integrity is guaranteed by construction);
#   * the number of child rows per parent is drawn from a learned count
#     distribution that includes parents with *no* children (zero-inflation);
#   * the child's own structural index is regenerated 1..count within each unit;
#   * child variables are conditioned on the parent's synthesised attributes
#     (cross-table predictors), the child's own structural index, and earlier
#     child variables (immediate-parent conditioning -- deeper ancestors reach a
#     child only through its parent's synthesised values).

# ---------------------------------------------------------------------------
# Hierarchy
# ---------------------------------------------------------------------------

# Row-wise composite key string for a set of columns.
key_string <- function(df, cols) {
  if (length(cols) == 1L) return(as.character(df[[cols]]))
  do.call(paste, c(lapply(cols, function(cc) df[[cc]]), sep = "\r"))
}

# Derive the parent map from the key lists alone. Table P is the parent of table
# T when P's full key equals T's key with its last (own) column dropped.
derive_parent_map <- function(keys) {
  tn  <- names(keys)
  sig <- vapply(tn, function(t) paste(keys[[t]], collapse = "\r"), character(1))
  by_sig <- stats::setNames(tn, sig)
  parent <- stats::setNames(rep(NA_character_, length(tn)), tn)
  fk  <- stats::setNames(vector("list", length(tn)), tn)
  own <- stats::setNames(rep(NA_character_, length(tn)), tn)
  for (t in tn) {
    k <- keys[[t]]
    if (length(k) >= 2L) {
      psig <- paste(k[-length(k)], collapse = "\r")
      if (psig %in% names(by_sig)) {
        parent[[t]] <- by_sig[[psig]]
        fk[[t]]  <- k[-length(k)]
        own[[t]] <- k[length(k)]
      }
    }
  }
  list(parent = parent, fk = fk, own = own)
}

# Topological order: every parent precedes its children.
topo_order <- function(tn, parent) {
  done <- character(0)
  remaining <- tn
  while (length(remaining)) {
    ready <- remaining[vapply(remaining, function(t) {
      p <- parent[[t]]
      is.na(p) || p %in% done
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

# Parse + validate structures and keys, then compile into a unified rel_schema.
link_hierarchy <- function(tables, structures, keys) {
  tn <- names(tables)
  for (t in tn) {
    parse_structure(structures[[t]], tables[[t]])
    k <- keys[[t]]
    if (!is.character(k) || !length(k)) {
      stop(sprintf("keys[['%s']] must be a non-empty character vector.", t),
           call. = FALSE)
    }
    miss <- setdiff(k, names(tables[[t]]))
    if (length(miss)) {
      stop(sprintf("keys[['%s']] names column(s) not in that table: %s",
                   t, paste(miss, collapse = ", ")), call. = FALSE)
    }
    if (anyDuplicated(key_string(tables[[t]], k))) {
      stop(sprintf(paste0("table '%s' has duplicate rows for its key (%s); ",
                          "keys must identify rows uniquely."),
                   t, paste(k, collapse = ", ")), call. = FALSE)
    }
  }
  keys_to_rel_schema(tables, structures, keys)
}

# ---------------------------------------------------------------------------
# Fan schema: bottom-up sibling latent profiles + counts, and sum conservation
# ---------------------------------------------------------------------------

# Summarise a child table at the grain of its driver parent so sibling branches
# share correlated counts and latent cluster profiles when synthesised on parent.
summarise_child_for_parent <- function(child_df, parent_df, fk_cols, parent_pk,
                                       child_pk, mode = "cluster") {
  pk_str <- key_string(parent_df, parent_pk)
  ck_str <- key_string(child_df, fk_cols)
  cnt    <- as.integer(tabulate(match(ck_str, pk_str), nbins = length(pk_str)))

  val_cols <- setdiff(names(child_df), unique(c(fk_cols, child_pk)))
  n_p <- length(pk_str)
  if (!length(val_cols) || sum(cnt > 0L) < 4L) {
    lat <- factor(ifelse(cnt > 0L, "1", "0"), levels = c("0", "1"))
    return(list(cnt = cnt, lat = lat))
  }

  # Build per-active-parent numeric summary matrix
  active <- which(cnt > 0L)
  pidx   <- match(ck_str, pk_str)
  feats  <- list()
  for (v in val_cols) {
    col <- child_df[[v]]
    if (is_ordered_continuous(col)) {
      nv <- if (is_temporal(col)) temporal_to_numeric(col) else as.numeric(col)
      m_agg <- tapply(nv, factor(pidx, levels = active), mean, na.rm = TRUE)
      m_vec <- as.numeric(m_agg)
      m_vec[!is.finite(m_vec)] <- mean(nv, na.rm = TRUE)
      feats[[length(feats) + 1L]] <- m_vec
    } else {
      cv <- as.character(col)
      ux <- names(sort(table(cv), decreasing = TRUE))
      if (length(ux) > 5L) ux <- ux[seq_len(5L)]
      for (lv in ux) {
        ind <- as.numeric(!is.na(cv) & cv == lv)
        p_agg <- tapply(ind, factor(pidx, levels = active), mean)
        p_vec <- as.numeric(p_agg)
        p_vec[!is.finite(p_vec)] <- 0
        feats[[length(feats) + 1L]] <- p_vec
      }
    }
  }
  if (!length(feats)) {
    lat <- factor(ifelse(cnt > 0L, "1", "0"), levels = c("0", "1"))
    return(list(cnt = cnt, lat = lat))
  }
  X <- do.call(cbind, feats)
  sds <- apply(X, 2L, stats::sd)
  keep_c <- is.finite(sds) & sds > 0
  if (!any(keep_c)) {
    lat <- factor(ifelse(cnt > 0L, "1", "0"), levels = c("0", "1"))
    return(list(cnt = cnt, lat = lat))
  }
  Xs <- scale(X[, keep_c, drop = FALSE])
  n_uniq <- nrow(unique(round(Xs, 6)))
  K <- min(6L, max(2L, floor(sqrt(length(active) / 10))), n_uniq)
  if (K < 2L) {
    lat <- factor(ifelse(cnt > 0L, "1", "0"), levels = c("0", "1"))
    return(list(cnt = cnt, lat = lat))
  }
  km <- suppressWarnings(stats::kmeans(Xs, centers = K, nstart = 5L, iter.max = 30L))
  lab <- rep("0", n_p)
  lab[active] <- as.character(km$cluster)
  lat <- factor(lab, levels = c("0", as.character(seq_len(K))))
  list(cnt = cnt, lat = lat)
}

# Build joint cluster labels across real & synthetic secondary entity tables so
# Star N:1 fact rows match compatible synthetic entity attributes.
cluster_entity_joint <- function(real_df, syn_df, attr_cols) {
  n_r <- nrow(real_df); n_s <- nrow(syn_df)
  if (!length(attr_cols) || n_r < 2L || n_s < 2L) {
    return(list(real_cl = factor(rep("1", n_r)), syn_cl = factor(rep("1", n_s))))
  }
  comb <- rbind(real_df[attr_cols], syn_df[attr_cols])
  feats <- list()
  for (v in attr_cols) {
    col <- comb[[v]]
    if (is_ordered_continuous(col)) {
      nv <- if (is_temporal(col)) temporal_to_numeric(col) else as.numeric(col)
      nv[!is.finite(nv)] <- stats::median(nv, na.rm = TRUE)
      feats[[length(feats) + 1L]] <- nv
    } else {
      cv <- as.character(col)
      ux <- names(sort(table(cv), decreasing = TRUE))
      if (length(ux) > 8L) ux <- ux[seq_len(8L)]
      for (lv in ux) feats[[length(feats) + 1L]] <- as.numeric(!is.na(cv) & cv == lv)
    }
  }
  if (!length(feats)) {
    return(list(real_cl = factor(rep("1", n_r)), syn_cl = factor(rep("1", n_s))))
  }
  X <- do.call(cbind, feats)
  sds <- apply(X, 2L, stats::sd)
  keep_c <- is.finite(sds) & sds > 0
  if (!any(keep_c)) {
    return(list(real_cl = factor(rep("1", n_r)), syn_cl = factor(rep("1", n_s))))
  }
  Xs <- scale(X[, keep_c, drop = FALSE])
  n_uniq <- nrow(unique(round(Xs, 6)))
  K <- min(12L, max(2L, floor(sqrt(min(n_r, n_s)))), n_uniq)
  if (K < 2L) {
    return(list(real_cl = factor(rep("1", n_r)), syn_cl = factor(rep("1", n_s))))
  }
  km <- suppressWarnings(stats::kmeans(Xs, centers = K, nstart = 5L, iter.max = 30L))
  cl_all <- km$cluster
  r_cl <- cl_all[seq_len(n_r)]
  s_cl <- cl_all[(n_r + 1L):(n_r + n_s)]
  # Ensure every real cluster maps to a cluster that exists in syn_df
  avail_s <- sort(unique(s_cl))
  if (!all(r_cl %in% avail_s)) {
    centers <- km$centers
    for (c_miss in setdiff(unique(r_cl), avail_s)) {
      dists <- rowSums((centers[avail_s, , drop = FALSE] -
                          matrix(centers[c_miss, ], nrow = length(avail_s),
                                 ncol = ncol(centers), byrow = TRUE))^2)
      nearest <- avail_s[which.min(dists)]
      r_cl[r_cl == c_miss] <- nearest
    }
  }
  levs <- as.character(avail_s)
  list(
    real_cl = factor(as.character(r_cl), levels = levs),
    syn_cl  = factor(as.character(s_cl), levels = levs)
  )
}

# Coerce predicted key string back to original column type.
coerce_key_type <- function(vals_chr, template) {
  if (is.integer(template)) return(as.integer(vals_chr))
  if (is.numeric(template)) return(as.numeric(vals_chr))
  if (is.factor(template))  return(factor(vals_chr, levels = levels(template)))
  as.character(vals_chr)
}

# Apply compositional sum conservation (rule_sum) across parent -> child tables.
apply_sum_rules <- function(syn, sum_rules, tables_real) {
  if (!length(sum_rules)) return(syn)
  for (sr in sum_rules) {
    p_df <- syn[[sr$parent_table]]
    c_df <- syn[[sr$child_table]]
    if (!nrow(p_df) || !nrow(c_df)) next
    # Find FK linking child -> parent (prefer matching key names)
    p_cols <- intersect(names(p_df), names(c_df))
    if (!length(p_cols)) next
    fk_col <- p_cols[1L]
    is_int <- is.integer(tables_real[[sr$child_table]][[sr$child_col]])
    groups <- split(seq_len(nrow(c_df)), c_df[[fk_col]], drop = TRUE)
    p_idx  <- match(names(groups), as.character(p_df[[fk_col]]))
    vals   <- as.numeric(c_df[[sr$child_col]])
    for (gi in seq_along(groups)) {
      if (is.na(p_idx[gi])) next
      rows   <- groups[[gi]]
      target <- as.numeric(p_df[[sr$parent_col]][p_idx[gi]])
      if (!is.finite(target)) next
      w <- pmax(0, vals[rows])
      w[!is.finite(w)] <- 0
      sw <- sum(w)
      scaled <- if (sw > 0) target * (w / sw) else rep(target / length(rows), length(rows))
      if (is_int) {
        fl <- floor(scaled)
        rem <- as.integer(round(target) - sum(fl))
        if (rem > 0L) {
          ord <- order(scaled - fl, decreasing = TRUE)
          fl[ord[seq_len(rem)]] <- fl[ord[seq_len(rem)]] + 1
        }
        vals[rows] <- fl
      } else {
        vals[rows] <- scaled
      }
    }
    if (is_int) vals <- as.integer(round(vals))
    syn[[sr$child_table]][[sr$child_col]] <- vals
  }
  syn
}

# ---------------------------------------------------------------------------
# Root + child synthesis
# ---------------------------------------------------------------------------

# Synthesise a root table with the single-table engine. `st` is the parsed
# structure for this table.
synth_root_table <- function(data, st, method, control, drop_helpers = TRUE) {
  orig_names <- names(data)
  fixed_cols <- st$nested
  synth_cols <- setdiff(orig_names, st$vars)
  vs <- control$visit_sequence
  if (!is.null(vs)) {
    synth_cols <- c(intersect(vs, synth_cols), setdiff(synth_cols, vs))
  }
  sprep      <- surv_prepare_table(data, synth_cols)
  data       <- sprep$data
  synth_cols <- sprep$synth_cols
  if (isTRUE(control$blank_as_na)) {
    data <- normalise_blank_strings(data, synth_cols)
  }
  tprep      <- temporal_prepare_table(data, synth_cols, control)
  data       <- tprep$data
  synth_cols <- tprep$synth_cols

  prep       <- prepare_missingness(data, synth_cols)
  data       <- prep$data
  synth_cols <- prep$synth_cols
  na_map     <- prep$na_map
  ind_names  <- indicator_cols(na_map)

  methods    <- resolve_methods(method, control$method, synth_cols)
  if (length(na_map)) {
    ind_method <- if (requireNamespace("rpart", quietly = TRUE)) "cart" else "sample"
    for (iv in ind_names) methods[[iv]] <- ind_method
  }
  temp_anchors <- setdiff(tprep$temp_cols,
                          c(names(tprep$chains), names(tprep$intervals)))
  ctrl_loc <- resolve_smoothing(control, data, setdiff(synth_cols, c(ind_names, temp_anchors)))

  subj_cols  <- subject_level_cols(data, st$id, synth_cols)
  time_cols  <- setdiff(synth_cols, subj_cols)
  mono_cols  <- if (isTRUE(tprep$active) && identical(tprep$tc$mode, "auto"))
    detect_monotone_temporal(data, st, intersect(time_cols, tprep$temp_cols),
                             tprep$tc$monotone)
  else character(0)
  syn <- synthesise_once(data, st, subj_cols, time_cols, fixed_cols, methods,
                         ctrl_loc, na_map = na_map, tprep = tprep,
                         mono_cols = mono_cols)
  syn <- impose_missingness(syn, na_map, mode = control$missingness %||% "preserve")
  syn <- temporal_restore_table(syn, tprep)
  syn <- surv_restore_table(syn, sprep)
  if (drop_helpers) syn[orig_names] else syn
}

# Synthesise a child table conditionally on its already-synthesised parent(s).
synth_child_table <- function(tname, child_real, parent_real, parent_syn,
                              fk_cols, parent_pk, own_col, keys_child,
                              pk_style, role, secondary_fks, diamond_fks,
                              tables_real, syn_so_far, hierarchy,
                              method, control) {
  parent_attr <- setdiff(names(parent_syn), c(parent_pk, fk_cols))
  cnt_col <- paste0(".cnt_", tname)
  lat_col <- paste0(".lat_", tname)
  has_bridge_cnt <- cnt_col %in% names(parent_syn)
  # Exclude sibling helper columns belonging to OTHER children of this parent
  other_helpers <- grep("^\\.(cnt|lat)_", parent_attr, value = TRUE)
  keep_helpers  <- intersect(c(cnt_col, lat_col), other_helpers)
  parent_attr   <- c(setdiff(parent_attr, other_helpers), keep_helpers)

  ## Count model: child rows per real parent unit, including zeros.
  pk_real <- key_string(parent_real, parent_pk)        # one per parent row (unique)
  ck_real <- key_string(child_real,  fk_cols)          # one per child row
  ctab <- table(ck_real)
  size_pool <- as.integer(ctab[match(pk_real, names(ctab))])
  size_pool[is.na(size_pool)] <- 0L

  ## Synthetic parent units and their drawn child counts.
  sk <- key_string(parent_syn, parent_pk)
  unit_first <- which(!duplicated(sk))
  n_units <- length(unit_first)
  has_seq_sib <- any(grepl("^\\.\\.sib_", parent_attr))
  draw <- if (has_bridge_cnt) {
    as.integer(pmax(0L, round(parent_syn[[cnt_col]][unit_first])))
  } else if ((identical(control$count_model, "conditional") || has_seq_sib) &&
             length(parent_attr) && requireNamespace("rpart", quietly = TRUE)) {
    p_u_real <- parent_real[match(pk_real, key_string(parent_real, parent_pk)), parent_attr, drop = FALSE]
    p_u_syn  <- parent_syn[unit_first, parent_attr, drop = FALSE]
    for (pa in parent_attr) {
      if (is_temporal(p_u_real[[pa]])) p_u_real[[pa]] <- temporal_to_numeric(p_u_real[[pa]])
      if (is_temporal(p_u_syn[[pa]]))  p_u_syn[[pa]]  <- temporal_to_numeric(p_u_syn[[pa]])
    }
    c_mod <- cart_fit(size_pool, p_u_real, control, bootstrap = FALSE)
    as.integer(pmax(0L, round(cart_apply(c_mod, p_u_syn))))
  } else {
    size_pool[sample.int(length(size_pool), n_units, replace = TRUE)]
  }
  if (identical(role, "bridge") && length(secondary_fks) == 1L) {
    max_sec <- nrow(tables_real[[secondary_fks[[1L]]$parent]])
    draw <- pmin(draw, max_sec)
  }

  keep <- draw > 0L
  if (!any(keep)) {                                    # no child rows at all
    out <- child_real[0, names(child_real), drop = FALSE]
    rownames(out) <- NULL
    return(out)
  }

  ## Child skeleton: copy each driver parent unit's PK -> child FK `count` times,
  ## regenerate PK (prefix index or surrogate PK), and carry parent predictors.
  rep_rows <- rep(unit_first[keep], draw[keep])
  skel <- stats::setNames(
    parent_syn[rep_rows, parent_pk, drop = FALSE],
    fk_cols
  )
  rownames(skel) <- NULL
  if (identical(pk_style, "prefix") && !is.na(own_col)) {
    skel[[own_col]] <- sequence(draw[keep])
  } else if (identical(pk_style, "surrogate") && !is.na(own_col)) {
    skel[[own_col]] <- seq_len(nrow(skel))
  }
  skel[[".unit"]] <- rep(which(keep), draw[keep])
  for (a in setdiff(parent_attr, cnt_col)) {
    pv <- parent_syn[[a]][rep_rows]
    skel[[a]] <- if (is_temporal(pv)) temporal_to_numeric(pv) else pv
  }

  ## Training frame: real child rows with real driver parent attributes joined.
  pidx <- match(ck_real, pk_real)
  dia_fk_cols <- unlist(lapply(diamond_fks, `[[`, "fk"))
  sec_fk_cols <- unlist(lapply(secondary_fks, `[[`, "fk"))
  non_var_keys <- unique(c(keys_child, fk_cols, dia_fk_cols, sec_fk_cols))
  child_vars <- setdiff(names(child_real), non_var_keys)

  orig_child_names <- names(child_real)
  sprep      <- surv_prepare_table(child_real, child_vars)
  child_real <- sprep$data
  child_vars <- sprep$synth_cols
  if (isTRUE(control$blank_as_na)) {
    child_real <- normalise_blank_strings(child_real, child_vars)
  }
  tprep <- temporal_prepare_table(child_real, child_vars, control,
                                  parent_real = parent_real, pidx = pidx)
  train <- tprep$data
  child_vars <- tprep$synth_cols
  carried_preds <- setdiff(parent_attr, cnt_col)
  for (a in carried_preds) {
    pv <- parent_real[[a]][pidx]
    train[[a]] <- if (is_temporal(pv)) temporal_to_numeric(pv) else pv
  }
  train[[".unit"]] <- match(ck_real, unique(ck_real))

  ## Secondary parents (Star N:1 multi-parent FK co-assignment & M:N bridges)
  for (se in secondary_fks) {
    sp_name <- se$parent
    sp_role <- hierarchy$roles[[sp_name]]
    sp_real <- tables_real[[sp_name]]
    sp_syn  <- syn_so_far[[sp_name]]
    sp_attr <- setdiff(names(sp_real), se$pk)
    # Remove sibling helper columns if secondary parent had any
    sp_attr <- setdiff(sp_attr, grep("^\\.(cnt|lat)_", sp_attr, value = TRUE))

    if (length(se$fk) == 1L && identical(sp_role, "lookup")) {
      fk_c <- se$fk
      lv   <- as.character(sp_real[[se$pk]])
      y_fk <- factor(as.character(child_real[[fk_c]]), levels = lv)
      pred_cols <- carried_preds
      mth_fk <- if (length(pred_cols)) method else "sample"
      if (identical(role, "bridge") && length(secondary_fks) == 1L) {
        # Sample without replacement within each driver unit
        mod <- fit_var(y_fk, train[pred_cols], pred_cols, mth_fk, control)
        # Predict per row; repair duplicates within unit from unused lookup keys
        raw_draw <- as.character(apply_var(mod, skel[pred_cols], nrow(skel), control))
        for (u_rows in split(seq_len(nrow(skel)), skel[[".unit"]])) {
          if (length(u_rows) > 1L && anyDuplicated(raw_draw[u_rows])) {
            used <- character(0)
            for (r in u_rows) {
              if (raw_draw[r] %in% used) {
                pool <- setdiff(lv, used)
                if (length(pool)) raw_draw[r] <- pool[sample.int(length(pool), 1L)]
              }
              used <- c(used, raw_draw[r])
            }
          }
        }
        skel[[fk_c]] <- coerce_key_type(raw_draw, child_real[[fk_c]])
      } else {
        mod <- fit_var(y_fk, train[pred_cols], pred_cols, mth_fk, control)
        raw_draw <- as.character(apply_var(mod, skel[pred_cols], nrow(skel), control))
        skel[[fk_c]] <- coerce_key_type(raw_draw, child_real[[fk_c]])
      }
      # Join lookup attributes onto train and skel as predictors
      r_sp_idx <- match(as.character(child_real[[fk_c]]), lv)
      s_sp_idx <- match(as.character(skel[[fk_c]]), as.character(sp_syn[[se$pk]]))
      for (a in sp_attr) {
        aname <- paste0(".fk_", sp_name, "_", a)
        rv <- sp_real[[a]][r_sp_idx]; sv <- sp_syn[[a]][s_sp_idx]
        train[[aname]] <- if (is_temporal(rv)) temporal_to_numeric(rv) else rv
        skel[[aname]]  <- if (is_temporal(sv)) temporal_to_numeric(sv) else sv
        carried_preds <- c(carried_preds, aname)
      }
    } else if (length(se$fk) == 1L) {
      fk_c <- se$fk
      cl <- cluster_entity_joint(sp_real, sp_syn, sp_attr)
      r_sp_idx <- match(as.character(child_real[[fk_c]]), as.character(sp_real[[se$pk]]))
      y_cl <- cl$real_cl[r_sp_idx]
      pred_cols <- carried_preds
      mth_fk <- if (length(pred_cols)) method else "sample"
      mod <- fit_var(y_cl, train[pred_cols], pred_cols, mth_fk, control)
      pred_cl <- as.character(apply_var(mod, skel[pred_cols], nrow(skel), control))

      syn_by_cl <- split(seq_len(nrow(sp_syn)), as.character(cl$syn_cl))
      chosen <- integer(nrow(skel))
      for (cname in names(split(seq_len(nrow(skel)), pred_cl))) {
        rows <- which(pred_cl == cname)
        pool <- syn_by_cl[[cname]]
        if (is.null(pool) || !length(pool)) pool <- seq_len(nrow(sp_syn))
        chosen[rows] <- pool[sample.int(length(pool), length(rows), replace = TRUE)]
      }
      if (identical(role, "bridge") && length(secondary_fks) == 1L) {
        all_rows <- seq_len(nrow(sp_syn))
        for (u_rows in split(seq_len(nrow(skel)), skel[[".unit"]])) {
          if (length(u_rows) > 1L && anyDuplicated(chosen[u_rows])) {
            used <- integer(0)
            for (r in u_rows) {
              if (chosen[r] %in% used) {
                pool <- setdiff(all_rows, used)
                if (length(pool)) chosen[r] <- pool[sample.int(length(pool), 1L)]
              }
              used <- c(used, chosen[r])
            }
          }
        }
      }
      skel[[fk_c]] <- sp_syn[[se$pk]][chosen]
      for (a in sp_attr) {
        aname <- paste0(".fk_", sp_name, "_", a)
        rv <- sp_real[[a]][r_sp_idx]; sv <- sp_syn[[a]][chosen]
        train[[aname]] <- if (is_temporal(rv)) temporal_to_numeric(rv) else rv
        skel[[aname]]  <- if (is_temporal(sv)) temporal_to_numeric(sv) else sv
        carried_preds <- c(carried_preds, aname)
      }
    }
  }

  ## Diamond FKs: deterministic inheritance from already-synthesised intermediate parent
  for (de in diamond_fks) {
    via_p <- syn_so_far[[de$via_parent]]
    m_idx <- match(key_string(skel, de$via_fk), key_string(via_p, de$via_parent_pk))
    for (j in seq_along(de$fk)) {
      skel[[de$fk[j]]] <- via_p[[de$via_target_fk[j]]][m_idx]
    }
  }

  ## Synthesise the child's non-key variables, conditioning on carried parent &
  ## secondary-dimension predictors plus own structural index and lags.
  if (length(child_vars)) {
    own_idx_use <- if (!is.na(own_col) && identical(pk_style, "prefix")) own_col else ".unit"
    st_child <- list(
      id     = ".unit",
      vars   = if (identical(own_idx_use, ".unit")) ".unit" else c(".unit", own_idx_use),
      nested = if (identical(own_idx_use, ".unit")) character(0) else own_idx_use
    )
    prep       <- prepare_missingness(train, child_vars)
    train      <- prep$data
    child_vars <- prep$synth_cols
    na_map     <- prep$na_map
    ind_names  <- indicator_cols(na_map)

    methods    <- resolve_methods(method, control$method, child_vars)
    if (length(na_map)) {
      ind_method <- if (requireNamespace("rpart", quietly = TRUE)) "cart" else "sample"
      for (iv in ind_names) methods[[iv]] <- ind_method
    }
    temp_anchors <- setdiff(tprep$temp_cols,
                            c(names(tprep$chains), names(tprep$intervals)))
    ctrl_loc <- resolve_smoothing(control, train, setdiff(child_vars, c(ind_names, temp_anchors)))

    subj_cols <- subject_level_cols(train, ".unit", child_vars)
    time_cols <- setdiff(child_vars, subj_cols)
    mono_cols <- if (isTRUE(tprep$active) && identical(tprep$tc$mode, "auto"))
      detect_monotone_temporal(train, st_child,
                               intersect(time_cols, tprep$temp_cols),
                               tprep$tc$monotone)
    else character(0)
    time_fx <- if (length(st_child$nested)) c(st_child$nested, carried_preds) else carried_preds
    skel <- fill_columns(train, skel, st_child, subj_cols, time_cols,
                         subj_fixed = carried_preds,
                         time_fixed = time_fx,
                         methods, ctrl_loc, na_map = na_map, tprep = tprep,
                         mono_cols = mono_cols)
    skel <- impose_missingness(skel, na_map, mode = control$missingness %||% "preserve")
    skel <- temporal_restore_table(skel, tprep, parent_syn = parent_syn,
                                   rep_rows = rep_rows)
    skel <- surv_restore_table(skel, sprep)
  }

  out <- skel[orig_child_names]                       # drop helpers, restore order
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------------
# One synthetic collection
# ---------------------------------------------------------------------------

synth_linked_once <- function(tables, hierarchy, method, control) {
  roles <- hierarchy$roles %||% stats::setNames(
    ifelse(is.na(hierarchy$parent), "entity", "fact"), hierarchy$names
  )
  pk_style <- hierarchy$pk_style %||% stats::setNames(
    ifelse(is.na(hierarchy$parent), "root", "prefix"), hierarchy$names
  )
  parent_pk_map <- hierarchy$parent_pk %||% hierarchy$fk
  sec_fks_map   <- hierarchy$secondary_fks %||% stats::setNames(vector("list", length(hierarchy$names)), hierarchy$names)
  dia_fks_map   <- hierarchy$diamond_fks %||% stats::setNames(vector("list", length(hierarchy$names)), hierarchy$names)

  # Fan schema sibling latent bridge: augment parent tables with .cnt_<child>
  # and .lat_<child> prior to generation, then strip helper columns afterwards.
  tables_work <- tables
  bridge_mode <- hierarchy$sibling_bridge %||% "none"
  helper_cols <- stats::setNames(vector("list", length(hierarchy$names)), hierarchy$names)
  if (!identical(bridge_mode, "none") && !identical(bridge_mode, "sequential")) {
    for (p in hierarchy$order) {
      if (identical(roles[[p]], "lookup")) next
      children <- hierarchy$names[!is.na(hierarchy$parent) & hierarchy$parent == p]
      if (length(children) >= 2L) {
        for (ch in children) {
          sm <- summarise_child_for_parent(
            tables[[ch]], tables[[p]],
            hierarchy$fk[[ch]], parent_pk_map[[ch]], hierarchy$keys[[ch]],
            mode = bridge_mode
          )
          cnm <- paste0(".cnt_", ch)
          lnm <- paste0(".lat_", ch)
          tables_work[[p]][[cnm]] <- sm$cnt
          tables_work[[p]][[lnm]] <- sm$lat
          helper_cols[[p]] <- c(helper_cols[[p]], cnm, lnm)
        }
      }
    }
  }

  # Sequential sibling-summary conditioning (bridge_mode == "sequential"):
  # after each spoke in a hub's sibling_order (except the last), extract
  # compact parent-level ..sib_* summaries and append them to both real &
  # synthetic parent conditioning frames. All ..sib_* columns are stripped
  # before returning.
  use_seq_sib <- identical(bridge_mode, "sequential") &&
    !is.null(hierarchy$sibling_plans) && length(hierarchy$sibling_plans) > 0L
  hub_of_spoke <- list()
  if (use_seq_sib) {
    for (hub_nm in names(hierarchy$sibling_plans)) {
      for (sp_nm in hierarchy$sibling_plans[[hub_nm]]$sibling_order) {
        hub_of_spoke[[sp_nm]] <- hub_nm
      }
    }
  }

  syn <- stats::setNames(vector("list", length(hierarchy$names)), hierarchy$names)
  for (t in hierarchy$order) {
    if (identical(roles[[t]], "lookup")) {
      syn[[t]] <- tables[[t]]
      next
    }
    p <- hierarchy$parent[[t]]
    if (is.na(p)) {
      syn[[t]] <- synth_root_table(tables_work[[t]], hierarchy$structure[[t]],
                                   method, control, drop_helpers = FALSE)
    } else {
      # Enrich parent with secondary/ancestor lookup attributes transiently for Snowflake
      p_real <- tables_work[[p]]
      p_syn  <- syn[[p]]
      anc_added <- character(0)
      for (pe in c(sec_fks_map[[p]], list())) {
        gp <- pe$parent
        gp_real <- tables[[gp]]
        gp_syn  <- syn[[gp]]
        gp_attr <- setdiff(names(gp_real), pe$pk)
        if (length(pe$fk) == 1L && length(gp_attr)) {
          r_idx <- match(as.character(p_real[[pe$fk]]), as.character(gp_real[[pe$pk]]))
          s_idx <- match(as.character(p_syn[[pe$fk]]),  as.character(gp_syn[[pe$pk]]))
          for (a in gp_attr) {
            aname <- paste0(".anc_", gp, "_", a)
            if (!(aname %in% names(p_real))) {
              rv <- gp_real[[a]][r_idx]; sv <- gp_syn[[a]][s_idx]
              p_real[[aname]] <- if (is_temporal(rv)) temporal_to_numeric(rv) else rv
              p_syn[[aname]]  <- if (is_temporal(sv)) temporal_to_numeric(sv) else sv
              anc_added <- c(anc_added, aname)
            }
          }
        }
      }

      syn[[t]] <- synth_child_table(
        tname         = t,
        child_real    = tables_work[[t]],
        parent_real   = p_real,
        parent_syn    = p_syn,
        fk_cols       = hierarchy$fk[[t]],
        parent_pk     = parent_pk_map[[t]],
        own_col       = hierarchy$own[[t]],
        keys_child    = hierarchy$keys[[t]],
        pk_style      = pk_style[[t]],
        role          = roles[[t]],
        secondary_fks = sec_fks_map[[t]],
        diamond_fks   = dia_fks_map[[t]],
        tables_real   = tables,
        syn_so_far    = syn,
        hierarchy     = hierarchy,
        method        = method,
        control       = control
      )
      if (use_seq_sib && !is.null(hub_of_spoke[[t]])) {
        hub_nm <- hub_of_spoke[[t]]
        plan <- hierarchy$sibling_plans[[hub_nm]]
        pos <- match(t, plan$sibling_order)
        if (!is.na(pos) && pos < length(plan$sibling_order) &&
            length(hierarchy$fk[[t]]) == 1L && length(parent_pk_map[[t]]) == 1L) {
          sib_fk <- list(
            child = t,
            fk = hierarchy$fk[[t]][1L],
            parent = hub_nm,
            pk = parent_pk_map[[t]][1L]
          )
          all_fks_t <- unique(unlist(c(
            hierarchy$fk[[t]],
            lapply(sec_fks_map[[t]], `[[`, "fk"),
            lapply(dia_fks_map[[t]], `[[`, "fk")
          )))
          sib_ctrl <- hierarchy$sibling_ctrl %||% sibling_control()
          real_summ <- .extract_sibling_summaries(
            parent_df = tables_work[[hub_nm]],
            child_df = tables[[t]],
            fk = sib_fk,
            child_pk = hierarchy$keys[[t]],
            all_child_fks = all_fks_t,
            control = sib_ctrl,
            spec = NULL
          )
          syn_summ <- .extract_sibling_summaries(
            parent_df = syn[[hub_nm]],
            child_df = syn[[t]],
            fk = sib_fk,
            child_pk = hierarchy$keys[[t]],
            all_child_fks = all_fks_t,
            control = sib_ctrl,
            spec = real_summ$spec
          )
          tables_work[[hub_nm]] <- cbind(tables_work[[hub_nm]], real_summ$summary_df)
          syn[[hub_nm]] <- cbind(syn[[hub_nm]], syn_summ$summary_df)
          helper_cols[[hub_nm]] <- c(helper_cols[[hub_nm]], names(real_summ$summary_df))
        }
      }
    }
  }

  # Strip transient .cnt_ / .lat_ / ..sib_* helper columns from all tables
  for (t in hierarchy$names) {
    if (length(helper_cols[[t]]) || any(!(names(syn[[t]]) %in% names(tables[[t]])))) {
      syn[[t]] <- syn[[t]][names(tables[[t]])]
    }
  }

  # Apply compositional sum conservation (rule_sum)
  if (length(hierarchy$sum_rules)) {
    syn <- apply_sum_rules(syn, hierarchy$sum_rules, tables)
  }

  syn
}
