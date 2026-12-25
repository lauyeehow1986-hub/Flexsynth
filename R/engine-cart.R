# Internal: the Track A sequential-synthesis engine (synthpop lineage).
# Not exported. Everything here works on plain data.frames.
#
# Phase 1 gave flat + subject-level-baseline synthesis. Phase 2 adds two things:
#   * an explicit structural (rows-per-unit) count model, so the synthetic
#     skeleton is drawn from the learned size distribution rather than by
#     copying whole real units, and
#   * within-unit temporal dependence for time-varying variables, via an
#     initial-state model (first row of each unit) plus a Markov transition
#     model that conditions on the previous row (lag-1 predictors), so
#     autocorrelation across visits is preserved.

# ---------------------------------------------------------------------------
# Method resolution
# ---------------------------------------------------------------------------

# Resolve the per-variable method vector from the call-level `method` and any
# per-variable override carried on the control object.
resolve_methods <- function(method, per_var, cols) {
  m <- stats::setNames(rep(method, length(cols)), cols)
  if (length(cols) && !is.null(per_var)) {
    if (length(per_var) == 1L && is.null(names(per_var))) {
      m[] <- per_var
    } else {
      common <- intersect(names(per_var), cols)
      m[common] <- per_var[common]
    }
  }
  supported <- list_methods()
  bad <- setdiff(unique(m), supported)
  if (length(bad)) {
    stop(sprintf(
      "unsupported method(s): %s (registered: %s).",
      paste(bad, collapse = ", "), paste(supported, collapse = ", ")
    ), call. = FALSE)
  }
  m
}

# ---------------------------------------------------------------------------
# Structural / count model + skeleton
# ---------------------------------------------------------------------------

# Row-ordering key: sort by unit identifier, then by each structural index in
# turn, so rows within a unit are in temporal / positional order.
order_rows <- function(data, st) {
  keys <- c(list(data[[st$id]]), lapply(st$nested, function(k) data[[k]]))
  do.call(order, keys)
}

# Learn the rows-per-unit ("count") distribution empirically and draw counts for
# the synthetic units. With `k` the loop accumulates whole units until the row
# budget is met. `sizes` is sampled by position (never with sample()'s scalar
# shortcut) so a length-one size set is handled correctly.
draw_counts <- function(sizes, n_units, k, prob = NULL) {
  draw1 <- function(m) sizes[sample.int(length(sizes), m, replace = TRUE, prob = prob)]
  if (is.null(k)) return(draw1(n_units))
  counts <- integer(0)
  total <- 0L
  while (total < k) {
    cc <- draw1(1L)
    counts <- c(counts, cc)
    total <- total + cc
  }
  counts
}

# Build a synthetic skeleton (identifier + structural indices). The number of
# rows per synthetic unit is an explicit draw from the learned count model; the
# structural-index sequence for a unit is then drawn from a real unit of that
# size (so the index values stay in-distribution and correctly ordered).
synth_skeleton <- function(data, st, control, row_weights = NULL) {
  id <- st$id
  ord <- order_rows(data, st)
  rdat <- data[ord, , drop = FALSE]
  w_ord <- if (!is.null(row_weights)) row_weights[ord] else NULL
  blocks <- split(seq_len(nrow(rdat)), rdat[[id]], drop = TRUE)   # row indices per unit, in order
  sizes <- lengths(blocks)
  by_size <- split(seq_along(blocks), sizes)         # unit positions grouped by size
  w_unit <- if (!is.null(w_ord)) {
    vapply(blocks, function(rows) mean(w_ord[rows]), numeric(1))
  } else NULL

  counts <- draw_counts(sizes, length(blocks), control$k, prob = w_unit)

  keep <- c(id, st$nested)
  parts <- vector("list", length(counts))
  for (j in seq_along(counts)) {
    pool <- by_size[[as.character(counts[[j]])]]     # real units with this many rows
    wp <- if (!is.null(w_unit)) w_unit[pool] else NULL
    u <- pool[sample.int(length(pool), 1L, prob = wp)]
    block <- rdat[blocks[[u]], keep, drop = FALSE]
    block[[id]] <- j                                 # fresh sequential identifier
    parts[[j]] <- block
  }
  skel <- rbind_rows(parts)
  if (!is.null(control$k) && nrow(skel) > control$k) {
    skel <- skel[seq_len(control$k), , drop = FALSE]
  }
  rownames(skel) <- NULL
  skel
}

# ---------------------------------------------------------------------------
# CART primitives (fit / apply are split so a fitted model can be reused across
# time positions without refitting -- essential for the transition model).
# ---------------------------------------------------------------------------

# Coerce character/logical predictors to factors; optionally collapse very
# high-cardinality unordered factors to prevent exponential 2^(k-1) split
# searches in rpart, and align factor levels to a reference frame at apply time.
prep_predictors <- function(x, levels_from = NULL, max_levels = NULL) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  other_lbl <- ".flexsynth_other"
  for (nm in names(x)) {
    if (is.matrix(x[[nm]]) && ncol(x[[nm]]) == 1L) {
      x[[nm]] <- as.vector(x[[nm]])
    } else if (stats::is.ts(x[[nm]])) {
      x[[nm]] <- as.numeric(x[[nm]])
    }
    if (is.character(x[[nm]]) || is.logical(x[[nm]])) {
      x[[nm]] <- factor(x[[nm]])
    }
  }
  if (is.null(levels_from)) {
    if (!is.null(max_levels) && is.numeric(max_levels) && max_levels >= 2L) {
      for (nm in names(x)) {
        col <- x[[nm]]
        if (is.factor(col) && !is.ordered(col) && nlevels(col) > max_levels) {
          ch <- as.character(col)
          tab <- sort(table(ch), decreasing = TRUE)
          keep_k <- min(length(tab), as.integer(max_levels) - 1L)
          top_levs <- names(tab)[seq_len(keep_k)]
          mapped <- ifelse(is.na(ch) | ch %in% top_levs, ch, other_lbl)
          x[[nm]] <- factor(mapped, levels = c(top_levs, other_lbl))
        }
      }
    }
  } else {
    for (nm in names(x)) {
      if (is.factor(levels_from[[nm]])) {
        ref_levs <- levels(levels_from[[nm]])
        is_ord <- is.ordered(levels_from[[nm]])
        if (other_lbl %in% ref_levs) {
          ch <- as.character(x[[nm]])
          unseen <- !is.na(ch) & !(ch %in% ref_levs)
          if (any(unseen)) ch[unseen] <- other_lbl
          x[[nm]] <- factor(ch, levels = ref_levs, ordered = is_ord)
        } else {
          x[[nm]] <- factor(x[[nm]], levels = ref_levs, ordered = is_ord)
        }
      }
    }
  }
  x
}

# Leaf (terminal-node) id for each training row.
train_leaves <- function(fit) {
  as.integer(rownames(fit$frame))[fit$where]
}

# Leaf id for each row of new data. Overwriting `yval` with the node numbers and
# asking for the "vector" prediction makes rpart return the terminal-node id for
# both regression and classification trees.
predict_leaves <- function(fit, newdata) {
  fit$frame$yval <- as.numeric(rownames(fit$frame))
  as.integer(predict(fit, newdata = newdata, type = "vector"))
}

# Draw a synthetic value for each new row by sampling a real observation from the
# training rows that share its terminal node (conditional bootstrap). Preserves
# the target's type (numeric / factor / character) automatically.
draw_from_leaves <- function(y, tr_leaf, syn_leaf, w = NULL) {
  by_leaf <- split(seq_along(y), tr_leaf)
  idx <- integer(length(syn_leaf))
  groups <- split(seq_along(syn_leaf), syn_leaf)
  for (lf in names(groups)) {
    pool <- by_leaf[[lf]]
    if (is.null(pool)) pool <- seq_along(y)   # defensive: unseen node
    pos <- groups[[lf]]
    wp <- if (!is.null(w) && length(w) == length(y)) w[pool] else NULL
    idx[pos] <- pool[sample.int(length(pool), length(pos), replace = TRUE, prob = wp)]
  }
  y[idx]
}

# Fit a CART model of y on the given predictor frame. Returns everything
# apply-time needs (the tree, the training target, per-row leaf ids, and the
# training frame for factor-level alignment). `bootstrap` resamples the training
# rows once, here, so the model is stable across every later apply; it defaults
# to `proper` (posterior-predictive approximation) but the forest turns it off
# because bagging already supplies the resampling.
cart_fit <- function(y, xtrain, control, bootstrap = isTRUE(control$proper)) {
  if (!requireNamespace("rpart", quietly = TRUE)) {
    stop("method = \"cart\" needs the 'rpart' package. install.packages(\"rpart\").",
         call. = FALSE)
  }
  w <- control$.row_weights
  if (!is.null(w) && length(w) != length(y)) w <- NULL
  yy <- y
  ww <- w
  if (isTRUE(bootstrap)) {                      # posterior-predictive approximation
    bi <- sample.int(length(y), length(y), replace = TRUE, prob = w)
    yy <- y[bi]
    xtrain <- xtrain[bi, , drop = FALSE]
    ww <- if (!is.null(w)) w[bi] else NULL
  }
  if (length(unique(yy[!is.na(yy)])) <= 1L) {
    xtrain <- prep_predictors(xtrain)
    return(list(fit = NULL, y = yy, w = ww, tr_leaf = rep(1L, length(yy)), xref = xtrain))
  }
  method <- if (is.numeric(yy)) "anova" else "class"
  resp_fit <- if (method == "class") {
    if (is.character(yy) || is.logical(yy)) {
      factor(yy)
    } else if (is.factor(yy)) {
      droplevels(yy)
    } else {
      yy
    }
  } else {
    yy
  }
  if (method == "class" && is.factor(resp_fit) && !is.ordered(resp_fit) &&
      nlevels(resp_fit) > 20L) {
    ch <- as.character(resp_fit)
    tab <- sort(table(ch), decreasing = TRUE)
    if (length(tab) == 0L || max(tab) <= 1L) {
      xtrain <- prep_predictors(xtrain)
      return(list(fit = NULL, y = yy, w = ww, tr_leaf = rep(1L, length(yy)), xref = xtrain))
    }
    top_levs <- names(tab)[seq_len(min(length(tab), 19L))]
    mapped <- ifelse(is.na(ch) | ch %in% top_levs, ch, ".flexsynth_other")
    resp_fit <- factor(mapped, levels = c(top_levs, ".flexsynth_other"))
  }
  n_cls <- if (method == "class") {
    if (is.factor(resp_fit)) nlevels(resp_fit)
    else length(unique(resp_fit[!is.na(resp_fit)]))
  } else 0L
  max_lv <- if (method == "class" && n_cls >= 3L) 12L else 64L
  xtrain <- prep_predictors(xtrain, max_levels = max_lv)
  ctrl_args <- utils::modifyList(list(minbucket = 5L, cp = 1e-4), control$cart)
  df <- data.frame(.y = resp_fit, xtrain, check.names = FALSE)
  fit <- if (!is.null(ww)) {
    rpart::rpart(.y ~ ., data = df, weights = ww, method = method,
                 control = do.call(rpart::rpart.control, ctrl_args))
  } else {
    rpart::rpart(.y ~ ., data = df, method = method,
                 control = do.call(rpart::rpart.control, ctrl_args))
  }
  tr_leaf <- train_leaves(fit)
  if (length(tr_leaf) != length(yy) && !is.null(fit$na.action)) {
    drop_i <- as.integer(fit$na.action)
    y_used <- yy[-drop_i]
    w_used <- if (!is.null(ww)) ww[-drop_i] else NULL
  } else {
    y_used <- yy
    w_used <- ww
  }
  list(fit = fit, y = y_used, w = w_used, tr_leaf = tr_leaf, xref = xtrain)
}

# Draw synthetic values for new rows from a model returned by cart_fit().
cart_apply <- function(model, xsyn) {
  if (is.null(model$fit)) {
    return(sample_draw(model$y, nrow(xsyn), proper = FALSE, w = model$w))
  }
  xsyn <- prep_predictors(xsyn, levels_from = model$xref)
  draw_from_leaves(model$y, model$tr_leaf, predict_leaves(model$fit, xsyn), w = model$w)
}

# Convenience: fit + apply in one shot (used by the subject-grain sequence).
cart_draw <- function(y, xtrain, xsyn, control) {
  cart_apply(cart_fit(y, xtrain, control), xsyn)
}

# Unconditional (empirical) draw; `proper` adds a bootstrap of the donor pool.
sample_draw <- function(y, n, proper = FALSE, w = NULL) {
  if (!is.null(w) && length(w) != length(y)) w <- NULL
  if (isTRUE(proper)) {
    bi <- sample.int(length(y), length(y), replace = TRUE, prob = w)
    pool <- y[bi]
    wp <- if (!is.null(w)) w[bi] else NULL
  } else {
    pool <- y
    wp <- w
  }
  pool[sample.int(length(pool), n, replace = TRUE, prob = wp)]
}

# A per-variable synthesiser is resolved from the method registry (see
# methods.R): `fit_var` builds a fitted model (falling back to the marginal
# sampler when a predictor-hungry method has no predictors), and `apply_var`
# draws from it. Both live in methods.R so the registry is the single source of
# truth for method dispatch.

# ---------------------------------------------------------------------------
# Column-role detection
# ---------------------------------------------------------------------------

# Which of `cols` are constant within every unit (i.e. subject-level / baseline
# rather than time-varying)? Those are synthesised once per unit.
subject_level_cols <- function(data, id, cols) {
  if (!length(cols)) return(character(0))
  cols[constant_within(data, data[[id]], cols)]
}

# ---------------------------------------------------------------------------
# Sequence synthesis (subject grain: no lags, one row per unit)
# ---------------------------------------------------------------------------

# Synthesise `cols` sequentially at a given grain (`train` = real rows at that
# grain, `syn` = the synthetic frame to fill). Each variable is drawn from its
# registered method, conditioning on the columns synthesised before it (subject
# to any `predictor_matrix` restriction). Returns `syn` with the new cols.
synth_sequence <- function(train, syn, cols, available, methods, control,
                           na_map = NULL, tprep = NULL, row_weights = NULL) {
  n_syn  <- nrow(syn)
  pm     <- control$predictor_matrix
  smooth <- smoothing_targets(control, cols)
  cal_on <- !is.null(tprep) && isTRUE(tprep$active) &&
    identical(tprep$tc$mode, "auto") && isTRUE(tprep$tc$calendar_features)
  cal_anchors <- if (cal_on) {
    setdiff(tprep$temp_cols, c(names(tprep$chains), names(tprep$intervals)))
  } else character(0)

  # Pre-attach calendar features for any already-available anchor predictors
  if (cal_on && length(available)) {
    for (av in intersect(available, cal_anchors)) {
      sp <- tprep$specs[[av]]
      if (sp$kind %in% c("Date", "POSIXct", "POSIXlt")) {
        c_tr <- compute_calendar_predictors(train[[av]], sp, paste0(".cal_", av))
        c_sy <- compute_calendar_predictors(syn[[av]], sp, paste0(".cal_", av))
        for (nm in names(c_tr)) {
          train[[nm]] <- c_tr[[nm]]
          syn[[nm]]   <- c_sy[[nm]]
          if (!(nm %in% available)) available <- c(available, nm)
        }
      }
    }
  }

  for (v in cols) {
    y     <- train[[v]]
    preds <- allowed_predictors(pm, v, available)
    rows  <- fit_rows(train, v, na_map)          # value model fits observed rows
    ctrl_v <- control
    if (!is.null(row_weights)) ctrl_v$.row_weights <- row_weights[rows]
    model <- fit_var(y[rows], train[preds][rows, , drop = FALSE], preds,
                     methods[[v]], ctrl_v)
    val   <- apply_var(model, syn[preds], n_syn, ctrl_v)
    if (v %in% smooth) val <- smooth_draw(val, y[rows])
    syn[[v]] <- val
    available <- c(available, v)
    if (cal_on && v %in% cal_anchors) {
      sp <- tprep$specs[[v]]
      if (sp$kind %in% c("Date", "POSIXct", "POSIXlt")) {
        c_tr <- compute_calendar_predictors(train[[v]], sp, paste0(".cal_", v))
        c_sy <- compute_calendar_predictors(syn[[v]], sp, paste0(".cal_", v))
        for (nm in names(c_tr)) {
          train[[nm]] <- c_tr[[nm]]
          syn[[nm]]   <- c_sy[[nm]]
          available <- c(available, nm)
        }
      }
    }
  }
  syn
}

# ---------------------------------------------------------------------------
# Temporal synthesis (row grain: lag-1 predictors, autoregressive within unit)
# ---------------------------------------------------------------------------

# Lag-1 of `x` within each unit (NA at the first row of a unit). Assumes `ids`
# is sorted so that a unit's rows are contiguous and in positional order.
unit_lag <- function(x, ids) {
  n <- length(x)
  idx <- c(NA_integer_, seq_len(n - 1L))
  idx[!duplicated(ids)] <- NA_integer_
  x[idx]
}

# Assemble a predictor frame from an ordered vector of predictor names. Plain
# names are pulled from `nonlag_df` at `rows`; names of the form ".lag_<v>" are
# supplied by `lag_fun("<v>")`. Building the training and the generation frames
# through this single assembler guarantees identical columns and column order,
# which matters for the parametric (model-matrix) methods.
assemble_frame <- function(pred, nonlag_df, rows, lag_fun = NULL) {
  cols <- lapply(pred, function(p) {
    if (startsWith(p, ".lag_")) lag_fun(sub("^\\.lag_", "", p))
    else nonlag_df[[p]][rows]
  })
  as.data.frame(stats::setNames(cols, pred), stringsAsFactors = FALSE,
                check.names = FALSE)
}

# Fill the time-varying columns of `syn` with an initial-state + Markov
# transition model. For each variable we fit two models on the real data:
#   * initial  -- the first row of each unit, conditioned on baseline + structural
#                indices + earlier-in-sequence current-row variables;
#   * transition -- every later row, additionally conditioned on the lag-1 value
#                of every time-varying variable (autocorrelation + cross-lags).
# Generation then proceeds position by position (t = 1, 2, ...): the lag columns
# for position t are read from the already-synthesised rows at position t - 1.
synth_temporal <- function(data, syn, st, subj_cols, time_cols, fixed_cols,
                           methods, control, na_map = NULL,
                           mono_cols = character(0), row_weights = NULL) {
  id     <- st$id
  pm     <- control$predictor_matrix
  smooth <- smoothing_targets(control, time_cols)

  ## Real side: sort, positions, and lag-1 predictors.
  ord_r <- order_rows(data, st)
  rdat <- data[ord_r, , drop = FALSE]
  w_rdat <- if (!is.null(row_weights)) row_weights[ord_r] else NULL
  rids <- rdat[[id]]
  rpos <- ave(seq_len(nrow(rdat)), rids, FUN = seq_along)
  first <- rpos == 1L
  nonfirst <- !first
  have_nonfirst <- any(nonfirst)

  lag_names <- paste0(".lag_", time_cols)
  rlags <- stats::setNames(
    lapply(time_cols, function(v) unit_lag(rdat[[v]], rids)), lag_names
  )

  ## Per-variable predictor sets (structural indices in `fixed_cols` are always
  ## kept; baseline, earlier current-row and lag predictors honour any
  ## predictor_matrix restriction). Stored so generation rebuilds the exact same
  ## columns the model was fitted on.
  init_pred <- stats::setNames(vector("list", length(time_cols)), time_cols)
  tran_pred <- stats::setNames(vector("list", length(time_cols)), time_cols)
  init_models <- stats::setNames(vector("list", length(time_cols)), time_cols)
  tran_models <- stats::setNames(vector("list", length(time_cols)), time_cols)
  mono_deltas <- list()

  earlier <- character(0)
  for (v in time_cols) {
    meth  <- methods[[v]]
    subj_a    <- allowed_predictors(pm, v, subj_cols)
    earlier_a <- allowed_predictors(pm, v, earlier)
    lag_a     <- paste0(".lag_", allowed_predictors(pm, v, time_cols))
    ipred <- c(subj_a, fixed_cols, earlier_a)
    tpred <- c(ipred, lag_a)
    init_pred[[v]] <- ipred
    tran_pred[[v]] <- tpred

    ## Fit the value models on observed rows only (missing rows carry a
    ## placeholder that must not enter the value distribution). The indicator's
    ## own model, and any variable without missingness, use every row.
    obs_v <- if (!is.null(na_map) && !is.null(na_map[[v]]))
      rdat[[na_map[[v]]$ind]] == "FALSE" else rep(TRUE, nrow(rdat))

    firow <- which(first & obs_v); if (!length(firow)) firow <- which(first)
    iframe <- assemble_frame(ipred, rdat, firow)
    ctrl_i <- control
    if (!is.null(w_rdat)) ctrl_i$.row_weights <- w_rdat[firow]
    init_models[[v]] <- fit_var(rdat[[v]][firow], iframe, ipred, meth, ctrl_i)
    if (have_nonfirst) {
      nfrow <- which(nonfirst & obs_v); if (!length(nfrow)) nfrow <- which(nonfirst)
      tframe <- assemble_frame(tpred, rdat, nfrow,
                               lag_fun = function(w) rlags[[paste0(".lag_", w)]][nfrow])
      y_tran <- rdat[[v]][nfrow]
      if (v %in% mono_cols) {
        prev_r <- rlags[[paste0(".lag_", v)]][nfrow]
        y_tran <- ifelse(is.na(prev_r), 0, pmax(0, y_tran - prev_r))
        mono_deltas[[v]] <- y_tran
      }
      ctrl_t <- control
      if (!is.null(w_rdat)) ctrl_t$.row_weights <- w_rdat[nfrow]
      tran_models[[v]] <- fit_var(y_tran, tframe, tpred, meth, ctrl_t)
    }
    earlier <- c(earlier, v)
  }

  ## Generate: syn is grouped and ordered by unit (from synth_skeleton).
  sids <- syn[[id]]
  spos <- ave(seq_len(nrow(syn)), sids, FUN = seq_along)
  prev_idx <- c(NA_integer_, seq_len(nrow(syn) - 1L))
  prev_idx[!duplicated(sids)] <- NA_integer_

  for (v in time_cols) syn[[v]] <- rdat[[v]][rep(NA_integer_, nrow(syn))]  # typed NA

  for (t in seq_len(max(spos))) {
    rows_t <- which(spos == t)
    if (!length(rows_t)) next
    use_transition <- t > 1L && have_nonfirst
    for (v in time_cols) {
      if (use_transition) {
        model <- tran_models[[v]]
        xsyn  <- assemble_frame(tran_pred[[v]], syn, rows_t,
                                lag_fun = function(w) syn[[w]][prev_idx[rows_t]])
      } else {
        model <- init_models[[v]]
        xsyn  <- assemble_frame(init_pred[[v]], syn, rows_t)
      }
      val <- apply_var(model, xsyn, length(rows_t), control)
      if (use_transition && (v %in% mono_cols)) {
        if (v %in% smooth) val <- smooth_draw(val, mono_deltas[[v]])
        val <- pmax(0, val)
        prev_v <- syn[[v]][prev_idx[rows_t]]
        val <- ifelse(is.na(prev_v), val, prev_v + val)
      } else if (v %in% smooth) {
        val <- smooth_draw(val, rdat[[v]])
      }
      syn[[v]][rows_t] <- val
    }
  }
  syn
}

# ---------------------------------------------------------------------------
# Column filling (shared by single-table and linked-child synthesis)
# ---------------------------------------------------------------------------

# Fill the variable columns of an already-built skeleton `syn` (which carries the
# unit identifier, structural indices, and any predictor columns attached ahead
# of time). Subject-invariant columns are synthesised once per unit and
# broadcast; time-varying columns get the autoregressive temporal model.
#   * `subj_fixed` -- predictor columns available at the subject grain (constant
#     within a unit, e.g. a linked child's parent attributes). For a plain single
#     table this is empty.
#   * `time_fixed` -- predictor columns available at the row grain (structural
#     indices, plus any carried attributes).
# Both must already be present in `train` and in `syn`.
fill_columns <- function(train, syn, st, subj_cols, time_cols,
                         subj_fixed, time_fixed, methods, control,
                         na_map = NULL, tprep = NULL,
                         mono_cols = character(0), row_weights = NULL) {
  id_col <- st$id

  if (length(subj_cols)) {
    keepc <- c(id_col, subj_fixed)
    u_idx <- which(!duplicated(train[[id_col]]))
    sdat <- train[u_idx, c(keepc, subj_cols), drop = FALSE]
    w_u  <- if (!is.null(row_weights)) {
      as.numeric(tapply(row_weights, train[[id_col]], mean)[as.character(sdat[[id_col]])])
    } else NULL
    ssyn <- syn[!duplicated(syn[[id_col]]), keepc, drop = FALSE]
    ssyn <- synth_sequence(sdat, ssyn, subj_cols, subj_fixed, methods, control,
                           na_map, tprep = tprep, row_weights = w_u)
    pos <- match(syn[[id_col]], ssyn[[id_col]])
    for (v in subj_cols) syn[[v]] <- ssyn[[v]][pos]
  }

  if (length(time_cols)) {
    syn <- synth_temporal(train, syn, st, subj_cols, time_cols, time_fixed,
                          methods, control, na_map, mono_cols = mono_cols,
                          row_weights = row_weights)
  }
  syn
}

# ---------------------------------------------------------------------------
# One synthetic dataset (single table)
# ---------------------------------------------------------------------------

# Produce one synthetic data.frame. The skeleton (unit id + structural indices)
# comes from the learned count model; subject-invariant columns are synthesised
# once per unit and broadcast; remaining time-varying columns are synthesised
# with the autoregressive temporal model.
synthesise_once <- function(data, st, subj_cols, time_cols, fixed_cols,
                            methods, control, na_map = NULL, tprep = NULL,
                            mono_cols = character(0), row_weights = NULL) {
  if (identical(control$count_model, "conditional") &&
      length(subj_cols) && length(st$nested)) {
    return(synthesise_once_conditional(data, st, subj_cols, time_cols,
                                       fixed_cols, methods, control, na_map,
                                       tprep = tprep, mono_cols = mono_cols,
                                       row_weights = row_weights))
  }
  syn <- synth_skeleton(data, st, control, row_weights = row_weights)
  syn <- fill_columns(data, syn, st, subj_cols, time_cols,
                      subj_fixed = character(0), time_fixed = fixed_cols,
                      methods, control, na_map, tprep = tprep,
                      mono_cols = mono_cols, row_weights = row_weights)
  syn <- syn[names(data)]          # restore (augmented) column order
  rownames(syn) <- NULL
  syn
}

# Covariate-conditional variant (count_model = "conditional"): the subject-level
# covariates are synthesised first, each unit's row count is drawn from a CART
# model of size on those covariates (leaf-bootstrap of real sizes), and the
# structural-index sequence still comes from a real unit of the drawn size. The
# synthesised covariates are broadcast into the skeleton (not re-synthesised), so
# the size-covariate dependence is preserved; time-varying columns are then filled
# by the usual autoregressive model.
synthesise_once_conditional <- function(data, st, subj_cols, time_cols,
                                        fixed_cols, methods, control, na_map,
                                        tprep = NULL, mono_cols = character(0),
                                        row_weights = NULL) {
  id  <- st$id
  ord <- order_rows(data, st)
  rdat <- data[ord, , drop = FALSE]
  w_ord <- if (!is.null(row_weights)) row_weights[ord] else NULL
  blocks <- split(seq_len(nrow(rdat)), rdat[[id]], drop = TRUE)
  sizes  <- lengths(blocks)
  by_size <- split(seq_along(blocks), sizes)
  n_units <- length(blocks)
  w_unit <- if (!is.null(w_ord)) {
    vapply(blocks, function(rows) mean(w_ord[rows]), numeric(1))
  } else NULL

  # Unit-level real table: one row per unit with its subject covariates + size.
  first_rows <- vapply(blocks, `[`, integer(1), 1L)
  unit <- rdat[first_rows, c(id, subj_cols), drop = FALSE]
  unit_size <- as.integer(sizes)

  # 1. subject covariates, one synthetic row per unit.
  usyn <- data.frame(.row = seq_len(n_units))
  usyn[[id]] <- seq_len(n_units)
  usyn <- synth_sequence(unit, usyn, subj_cols, available = character(0),
                         methods, control, na_map, tprep = tprep,
                         row_weights = w_unit)

  # 2. per-unit size, conditional on the synthesised covariates (CART); fall back
  #    to the marginal size bootstrap when rpart is unavailable.
  if (requireNamespace("rpart", quietly = TRUE)) {
    ctrl_s <- control
    if (!is.null(w_unit)) ctrl_s$.row_weights <- w_unit
    size_model <- cart_fit(unit_size, unit[subj_cols], ctrl_s, bootstrap = FALSE)
    counts <- as.integer(round(cart_apply(size_model, usyn[subj_cols])))
  } else {
    counts <- unit_size[sample.int(n_units, n_units, replace = TRUE, prob = w_unit)]
  }
  counts <- pmax(counts, 1L)

  # 3. build the skeleton: indices from a real unit of the drawn size (nearest if
  #    that exact size is unseen), covariates broadcast from usyn.
  keep  <- c(id, st$nested)
  parts <- vector("list", n_units)
  for (j in seq_len(n_units)) {
    pool <- by_size[[as.character(counts[[j]])]]
    if (is.null(pool)) pool <- which.min(abs(sizes - counts[[j]]))
    wp <- if (!is.null(w_unit)) w_unit[pool] else NULL
    u <- pool[sample.int(length(pool), 1L, prob = wp)]
    block <- rdat[blocks[[u]], keep, drop = FALSE]
    block[[id]] <- j
    for (v in subj_cols) block[[v]] <- usyn[[v]][j]
    parts[[j]] <- block
  }
  syn <- rbind_rows(parts)
  if (!is.null(control$k) && nrow(syn) > control$k)
    syn <- syn[seq_len(control$k), , drop = FALSE]
  rownames(syn) <- NULL

  # 4. time-varying columns (subject covariates already present in `syn`).
  if (length(time_cols))
    syn <- synth_temporal(data, syn, st, subj_cols, time_cols, fixed_cols,
                          methods, control, na_map, mono_cols = mono_cols,
                          row_weights = row_weights)

  syn <- syn[names(data)]
  rownames(syn) <- NULL
  syn
}
