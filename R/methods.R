# Method registry: the single source of truth for per-variable synthesis
# methods. A method is a (fit, draw) pair plus a little metadata. Built-in
# methods are registered in .onLoad (see zzz.R); users add their own with
# register_method().
#
# fit(y, x, control)   -> a fitted model object (opaque to the engine)
# draw(model, x, n, control) -> a length-n vector of synthetic values
#
# `x` is a data.frame of predictor columns (possibly zero columns); `n` is the
# number of rows to synthesise.

# ---------------------------------------------------------------------------
# Registry storage + engine dispatch
# ---------------------------------------------------------------------------

.method_registry <- new.env(parent = emptyenv())

# Look up a method spec by name (used throughout the engine).
get_method <- function(name) {
  if (!exists(name, envir = .method_registry, inherits = FALSE)) {
    stop(sprintf("unsupported method '%s' (registered: %s).",
                 name, paste(list_methods(), collapse = ", ")), call. = FALSE)
  }
  get(name, envir = .method_registry, inherits = FALSE)
}

#' List the available synthesis methods
#'
#' Return the names of every method currently registered (built-in plus any
#' added with [register_method()]).
#'
#' @return A character vector of method names.
#' @export
#' @examples
#' list_methods()
list_methods <- function() sort(ls(envir = .method_registry))

# Build a fitted per-variable synthesiser. A predictor-hungry method with no
# predictors falls back to the marginal sampler; a type check keeps numeric-only
# / categorical-only methods from being applied to the wrong kind of variable.
fit_var <- function(y, xtrain, preds, method, control) {
  if (is.matrix(y) && ncol(y) == 1L) y <- as.vector(y)
  if (stats::is.ts(y)) y <- as.numeric(y)
  spec <- get_method(method)
  if (length(preds) == 0L && isTRUE(spec$needs_predictors)) {
    spec <- get_method("sample")
  }
  if (is.numeric(y) && !isTRUE(spec$numeric)) {
    stop(sprintf("method '%s' cannot synthesise the numeric variable.", method),
         call. = FALSE)
  }
  if (!is.numeric(y) && !isTRUE(spec$categorical)) {
    stop(sprintf("method '%s' cannot synthesise a categorical variable.", method),
         call. = FALSE)
  }
  y_obs <- y[!is.na(y)]
  if (length(unique(y_obs)) <= 1L && isTRUE(spec$needs_predictors)) {
    spec <- get_method("sample")
  }
  list(spec = spec, model = spec$fit(y, xtrain, control))
}

# Draw synthetic values from a model built by fit_var().
apply_var <- function(model, xsyn, n, control) {
  model$spec$draw(model$model, xsyn, n, control)
}

#' Register a synthesis method
#'
#' Add a custom per-variable synthesiser to the method registry so it can be
#' selected by name via the `method` argument of [synth()] / [synth_linked()] or
#' the per-variable `method` in [synth_control()]. Registering a name that
#' already exists overwrites it, so you can override a built-in.
#'
#' A method is a pair of functions:
#' \describe{
#'   \item{`fit(y, x, control)`}{fits a model of the target `y` on the predictor
#'     `data.frame` `x` (which may have zero columns) and returns any object;}
#'   \item{`draw(model, x, n, control)`}{returns a length-`n` vector of synthetic
#'     values for new predictor rows `x`.}
#' }
#' `control` is the [synth_control()] object, so a method can honour `proper`,
#' read its own hyperparameters, and so on.
#'
#' @param name Method name (a single string) used to select it.
#' @param fit A function `function(y, x, control)` returning a fitted model.
#' @param draw A function `function(model, x, n, control)` returning `n` values.
#' @param numeric,categorical Logical flags declaring which target types the
#'   method supports (used for validation). Both default to `TRUE`.
#' @param needs_predictors Logical; if `TRUE` (default) the engine falls back to
#'   marginal sampling when the variable has no predictors.
#'
#' @return Invisibly, the method name.
#' @export
#' @examples
#' # A trivial "mean" method for numeric variables.
#' register_method(
#'   "constant_mean",
#'   fit  = function(y, x, control) mean(y),
#'   draw = function(model, x, n, control) rep(model, n),
#'   categorical = FALSE
#' )
#' "constant_mean" %in% list_methods()
register_method <- function(name, fit, draw, numeric = TRUE,
                            categorical = TRUE, needs_predictors = TRUE) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || name == "") {
    stop("`name` must be a single non-empty string.", call. = FALSE)
  }
  if (!is.function(fit) || !is.function(draw)) {
    stop("`fit` and `draw` must both be functions.", call. = FALSE)
  }
  assign(name, list(fit = fit, draw = draw,
                    numeric = isTRUE(numeric),
                    categorical = isTRUE(categorical),
                    needs_predictors = isTRUE(needs_predictors)),
         envir = .method_registry)
  invisible(name)
}

# ---------------------------------------------------------------------------
# Predictor selection + smoothing (synth_control wiring)
# ---------------------------------------------------------------------------

# Restrict `candidates` to the predictors allowed for `target` by a 0/1
# predictor matrix (rows = targets, cols = predictors). A NULL matrix or an
# absent target row imposes no restriction.
allowed_predictors <- function(pm, target, candidates) {
  if (is.null(pm) || !length(candidates)) return(candidates)
  if (is.null(rownames(pm)) || !target %in% rownames(pm)) return(candidates)
  keep <- colnames(pm)[pm[target, ] != 0]
  ok <- vapply(candidates, function(cnd) {
    if (cnd %in% keep) return(TRUE)
    if (startsWith(cnd, ".cal_")) {
      base_v <- sub("^\\.cal_(.*)_(wday|mon|hsin|hcos)$", "\\1", cnd)
      return(base_v %in% keep)
    }
    FALSE
  }, logical(1))
  candidates[ok]
}

# Which of `cols` should have their numeric draws smoothed? By the time the
# engine runs, `resolve_smoothing()` has turned the NULL default into an explicit
# character vector, so here `smoothing` is TRUE / "density" (all numeric),
# FALSE / "none" (none), or a character vector of names.
smoothing_targets <- function(control, cols) {
  sm <- control$smoothing
  if (is.null(sm)) return(character(0))
  if (isTRUE(sm) || identical(sm, "density")) return(cols)
  if (is.character(sm)) return(intersect(sm, cols))
  character(0)
}

# Resolve the NULL (auto) smoothing default against the data: smooth numeric
# variables that look continuous (more than `min_distinct` observed values), so
# their CART draws are not confined to the observed support. An explicit
# `smoothing` (TRUE / FALSE / "density" / "none" / names) is left untouched.
resolve_smoothing <- function(control, data, cols, min_distinct = 20L) {
  if (!is.null(control$smoothing)) return(control)
  auto <- cols[vapply(cols, function(v) {
    x <- data[[v]]
    is.numeric(x) && length(unique(x[!is.na(x)])) > min_distinct
  }, logical(1))]
  control$smoothing <- auto
  control
}

# Kernel-smooth a numeric synthetic draw: add Gaussian noise with a rule-of-thumb
# bandwidth, then clamp to the observed range. Degenerate (few-valued) or
# non-numeric draws are returned unchanged; integer targets stay integer.
smooth_draw <- function(val, yref) {
  if (!is.numeric(val)) return(val)
  fin <- is.finite(val)
  if (sum(fin) < 3L || length(unique(val[fin])) < 3L) return(val)
  bw <- stats::bw.nrd0(val[fin])
  if (!is.finite(bw) || bw <= 0) return(val)
  yfin <- yref[is.finite(yref)]
  if (!length(yfin)) return(val)
  rng <- range(yfin)
  out <- val
  out[fin] <- val[fin] + stats::rnorm(sum(fin), 0, bw)
  out[fin] <- pmin(pmax(out[fin], rng[1L]), rng[2L])
  if (is.integer(yref)) out <- as.integer(round(out))
  out
}

# ---------------------------------------------------------------------------
# Built-in methods
# ---------------------------------------------------------------------------

# sample: marginal empirical bootstrap (no predictors needed).
method_sample <- list(
  fit  = function(y, x, control) {
    w <- control$.row_weights
    if (!is.null(w) && length(w) != length(y)) w <- NULL
    list(pool = y, w = w)
  },
  draw = function(model, x, n, control)
    sample_draw(model$pool, n, proper = isTRUE(control$proper), w = model$w),
  numeric = TRUE, categorical = TRUE, needs_predictors = FALSE
)

# cart: rpart leaf conditional bootstrap.
method_cart <- list(
  fit  = function(y, x, control) cart_fit(y, x, control),
  draw = function(model, x, n, control) cart_apply(model, x),
  numeric = TRUE, categorical = TRUE, needs_predictors = TRUE
)

# Thread cap for CRAN Six-Sigma compliance (_R_CHECK_LIMIT_CORES_ <= 2 cores).
ranger_threads <- function(control) {
  req <- control$forest$num.threads
  if (!is.null(req) && is.numeric(req) && length(req) == 1L && req >= 1) {
    return(as.integer(req))
  }
  lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (nzchar(lim)) return(1L)
  1L
}

# forest: uses ranger when available (fast C++ multi-tree leaf-bootstrap) and
# falls back to a bagged ensemble of rpart CART trees when ranger is absent or
# backend = "rpart" is requested.
forest_fit <- function(y, x, control) {
  fp    <- control$forest
  w     <- control$.row_weights
  if (!is.null(w) && length(w) != length(y)) w <- NULL
  use_ranger <- requireNamespace("ranger", quietly = TRUE) &&
    !identical(fp$backend, "rpart") &&
    ncol(x) >= 1L &&
    length(unique(y[!is.na(y)])) >= 2L

  if (use_ranger) {
    x_tr <- prep_predictors(x)
    yy   <- y
    ww   <- w
    if (isTRUE(control$proper)) {
      bi   <- sample.int(length(y), length(y), replace = TRUE, prob = w)
      yy   <- y[bi]; x_tr <- x_tr[bi, , drop = FALSE]
      ww   <- if (!is.null(w)) w[bi] else NULL
    }
    resp <- if (is.character(yy) || is.logical(yy)) {
      factor(yy)
    } else if (is.factor(yy)) {
      droplevels(yy)
    } else {
      yy
    }
    df   <- data.frame(.y = resp, x_tr, check.names = FALSE)
    if (all(stats::complete.cases(df))) {
      ntree <- if (!is.null(fp$ntree)) max(1L, as.integer(fp$ntree)) else 25L
      mtry  <- if (!is.null(fp$mtry)) min(as.integer(fp$mtry), ncol(x_tr)) else NULL
      thr   <- ranger_threads(control)
      fit <- ranger::ranger(
        dependent.variable.name = ".y",
        data          = df,
        num.trees     = ntree,
        mtry          = mtry,
        min.node.size = 5L,
        case.weights  = ww,
        num.threads   = thr,
        write.forest  = TRUE,
        verbose       = FALSE
      )
      tr_nodes <- stats::predict(fit, data = x_tr, type = "terminalNodes",
                                 num.threads = thr)$predictions
      if (!is.matrix(tr_nodes)) tr_nodes <- matrix(tr_nodes, nrow = length(yy))
      return(list(backend = "ranger", fit = fit, y = yy, w = ww, tr_nodes = tr_nodes,
                  xref = x_tr, threads = thr, template = y[integer(0)]))
    }
  }

  ntree <- if (!is.null(fp$ntree)) max(1L, as.integer(fp$ntree)) else 10L
  allp  <- names(x)
  mtry  <- if (!is.null(fp$mtry)) min(as.integer(fp$mtry), length(allp)) else length(allp)
  n     <- length(y)
  trees <- lapply(seq_len(ntree), function(b) {
    bi   <- sample.int(n, n, replace = TRUE, prob = w)
    cols <- if (length(allp) && mtry < length(allp)) sample(allp, mtry) else allp
    ctrl_b <- control
    # Weighted bootstrap already enforces sampling weights; avoid double-weighting.
    ctrl_b$.row_weights <- NULL
    cart_fit(y[bi], x[bi, cols, drop = FALSE], ctrl_b, bootstrap = FALSE)
  })
  list(backend = "rpart", trees = trees, w = w, template = y[integer(0)])
}
forest_draw <- function(model, x, n, control) {
  if (identical(model$backend, "ranger")) {
    xs <- prep_predictors(x, levels_from = model$xref)
    out <- model$template[rep(NA_integer_, n)]
    cc <- stats::complete.cases(xs)
    if (any(cc)) {
      syn_nodes <- stats::predict(model$fit, data = xs[cc, , drop = FALSE],
                                  type = "terminalNodes",
                                  num.threads = model$threads)$predictions
      if (!is.matrix(syn_nodes)) syn_nodes <- matrix(syn_nodes, nrow = sum(cc))
      ntree <- ncol(syn_nodes)
      pick  <- sample.int(ntree, sum(cc), replace = TRUE)
      vals  <- model$template[rep(NA_integer_, sum(cc))]
      for (b in sort(unique(pick))) {
        rows <- which(pick == b)
        vals[rows] <- draw_from_leaves(model$y, model$tr_nodes[, b], syn_nodes[rows, b], w = model$w)
      }
      out[cc] <- vals
    }
    if (any(!cc)) {
      out[!cc] <- sample_draw(model$y, sum(!cc), proper = FALSE, w = model$w)
    }
    return(out)
  }

  trees <- model$trees
  out   <- model$template[rep(NA_integer_, n)]        # typed NA vector, length n
  pick  <- sample.int(length(trees), n, replace = TRUE)
  for (b in sort(unique(pick))) {
    rows <- which(pick == b)
    tr   <- trees[[b]]
    out[rows] <- cart_apply(tr, x[rows, names(tr$xref), drop = FALSE])
  }
  out
}
method_forest <- list(fit = forest_fit, draw = forest_draw,
                      numeric = TRUE, categorical = TRUE, needs_predictors = TRUE)

# Rescale large-magnitude double predictors to [0, 1] (or [-1, 1] when hi - lo
# overflows) when inum::inum()'s floor tol = sqrt(.Machine$double.eps) vanishes
# into xmin, preventing interval.numeric() from aborting with "'breaks' are not
# unique". Order-preserving affine map applied identically in ctree_draw().
scale_ctree_num <- function(x) {
  scales <- list()
  eps_tol <- sqrt(.Machine$double.eps)
  for (nm in names(x)) {
    col <- x[[nm]]
    if (!is.double(col)) next
    fin <- is.finite(col)
    if (sum(fin) < 2L) next
    rx <- range(col[fin])
    if (rx[1L] == rx[2L]) next
    if (rx[1L] - eps_tol == rx[1L]) {
      span <- rx[2L] - rx[1L]
      if (is.finite(span) && span > 0) {
        lo <- rx[1L]
        x[[nm]] <- (col - lo) / span
        scales[[nm]] <- c(lo = lo, span = span)
      } else {
        m <- max(abs(rx))
        if (is.finite(m) && m > 0) {
          x[[nm]] <- col / m
          scales[[nm]] <- c(lo = 0, span = m)
        }
      }
    }
  }
  list(x = x, scales = scales)
}
apply_ctree_num_scale <- function(x, scales) {
  if (!length(scales)) return(x)
  for (nm in names(scales)) {
    if (nm %in% names(x) && is.numeric(x[[nm]])) {
      sc <- scales[[nm]]
      x[[nm]] <- (as.double(x[[nm]]) - sc[["lo"]]) / sc[["span"]]
    }
  }
  x
}

# ctree: partykit conditional-inference tree, leaf-bootstrapped like cart.
ctree_fit <- function(y, x, control) {
  if (!requireNamespace("partykit", quietly = TRUE)) {
    stop("method = \"ctree\" needs the 'partykit' package. ",
         "install.packages(\"partykit\").", call. = FALSE)
  }
  w <- control$.row_weights
  if (!is.null(w) && length(w) != length(y)) w <- NULL
  yy <- y
  ww <- w
  if (isTRUE(control$proper)) {
    bi <- sample.int(length(y), length(y), replace = TRUE, prob = w)
    yy <- y[bi]; x <- x[bi, , drop = FALSE]
    ww <- if (!is.null(w)) w[bi] else NULL
  }
  if (length(unique(yy[!is.na(yy)])) <= 1L) {
    x <- prep_predictors(x)
    return(list(fit = NULL, y = yy, w = ww, tr_leaf = rep(1L, length(yy)), xref = x))
  }
  # Bound unordered response cardinality and predictor cardinality for
  # partykit::ctree()'s O((Ky * Kx)^3) covariance pseudoinverse; leaf draws
  # still sample the original uncollapsed values stored in `yy`.
  resp <- if (is.character(yy) || is.logical(yy)) {
    factor(yy)
  } else if (is.factor(yy)) {
    droplevels(yy)
  } else {
    yy
  }
  if (is.factor(resp) && !is.ordered(resp) && nlevels(resp) > 12L) {
    ch <- as.character(resp)
    tab <- sort(table(ch), decreasing = TRUE)
    if (length(tab) == 0L || max(tab) <= 1L) {
      return(list(fit = NULL, y = yy, w = ww, tr_leaf = rep(1L, length(yy)), xref = x))
    }
    top_levs <- names(tab)[seq_len(min(length(tab), 11L))]
    mapped <- ifelse(is.na(ch) | ch %in% top_levs, ch, ".flexsynth_other")
    resp <- factor(mapped, levels = c(top_levs, ".flexsynth_other"))
  }
  # Recode ultra-long factor response labels during tree fitting so partykit's
  # internal model.matrix(~ response - 1) never emits truncation warnings.
  if (is.factor(resp) && isTRUE(any(nchar(levels(resp), type = "bytes", allowNA = TRUE) > 120L, na.rm = TRUE))) {
    levels(resp) <- paste0("L", seq_len(nlevels(resp)))
  }
  n_cls <- if (is.factor(resp)) nlevels(resp) else 0L
  max_x_lv <- if (n_cls >= 8L) 8L else 12L
  x <- prep_predictors(x, max_levels = max_x_lv)
  # partykit::ctree() drops unused factor levels from fit$data internally;
  # align xref to the observed levels here so predict.party() never rejects
  # a level that was dropped during proper = TRUE bootstrap resampling.
  x <- droplevels(x)
  # Drop all-NA, non-finite-only, and constant predictors that cannot split
  # and crash inum::interval() on huge-magnitude constants (xmin - tol == xmin).
  keep_x <- vapply(x, function(col) {
    if (is.numeric(col)) length(unique(col[is.finite(col)])) >= 2L
    else length(unique(col[!is.na(col)])) >= 2L
  }, logical(1L))
  x <- x[, keep_x, drop = FALSE]
  if (!ncol(x)) {
    return(list(fit = NULL, y = yy, w = ww, tr_leaf = rep(1L, length(yy)), xref = x))
  }
  sc <- scale_ctree_num(x)
  x <- sc$x
  df  <- data.frame(.y = resp, x, check.names = FALSE)
  fit <- if (!is.null(ww)) {
    partykit::ctree(stats::as.formula(".y ~ ."), data = df, weights = ww)
  } else {
    partykit::ctree(stats::as.formula(".y ~ ."), data = df)
  }
  node <- predict(fit, type = "node")
  list(fit = fit, y = yy, w = ww, tr_leaf = as.integer(node), xref = x, num_scale = sc$scales)
}
ctree_draw <- function(model, x, n, control) {
  if (is.null(model$fit)) {
    return(sample_draw(model$y, n, proper = FALSE, w = model$w))
  }
  x    <- prep_predictors(x, levels_from = model$xref)
  x    <- apply_ctree_num_scale(x, model$num_scale)
  node <- as.integer(predict(model$fit, newdata = x, type = "node"))
  draw_from_leaves(model$y, model$tr_leaf, node, w = model$w)
}
method_ctree <- list(fit = ctree_fit, draw = ctree_draw,
                     numeric = TRUE, categorical = TRUE, needs_predictors = TRUE)

# --- parametric numeric methods (norm / normrank) --------------------------

# Drop factor predictors with < 2 observed levels on complete-case rows `cc`
# (e.g., constant factors or upstream `.na_*` indicators that are always
# "FALSE" when the current variable is observed). For GLM methods, also prune
# unobserved levels from surviving factors so `predict.glm()` never rejects
# unseen synthetic levels (`model$xref` drives `prep_predictors()`).
prune_linear_predictors <- function(xp, cc, drop_unused_levels = FALSE) {
  if (!ncol(xp) || !any(cc)) return(xp[, character(0), drop = FALSE])
  keep <- vapply(names(xp), function(nm) {
    col <- xp[[nm]][cc]
    if (is.factor(col)) {
      obs <- unique(col[!is.na(col)])
      if (length(obs) < 2L) return(FALSE)
      if (isTRUE(any(nchar(as.character(obs), type = "bytes", allowNA = TRUE) > 120L, na.rm = TRUE))) return(FALSE)
      TRUE
    } else {
      TRUE
    }
  }, logical(1))
  out <- xp[, names(xp)[keep], drop = FALSE]
  if (isTRUE(drop_unused_levels) && ncol(out)) {
    for (nm in names(out)) {
      if (is.factor(out[[nm]])) {
        obs_lv <- levels(droplevels(out[[nm]][cc]))
        out[[nm]] <- factor(out[[nm]], levels = obs_lv,
                            ordered = is.ordered(out[[nm]]))
      }
    }
  }
  if (ncol(out)) {
    for (nm in names(out)) {
      if (is.ordered(out[[nm]]) && nlevels(out[[nm]]) > 12L) {
        out[[nm]] <- factor(as.character(out[[nm]]),
                            levels = levels(out[[nm]]), ordered = FALSE)
      }
      col <- out[[nm]]
      if (is.factor(col) && !is.ordered(col) && nlevels(col) > 32L) {
        ch <- as.character(col)
        obs <- ch[cc]
        tab <- sort(table(obs[!is.na(obs)]), decreasing = TRUE)
        top_levs <- names(tab)[seq_len(min(length(tab), 31L))]
        mapped <- ifelse(is.na(ch) | ch %in% top_levs, ch, ".flexsynth_other")
        out[[nm]] <- factor(mapped, levels = c(top_levs, ".flexsynth_other"))
      }
    }
  }
  out
}

# Rows where every numeric column is finite and every other column is non-NA.
finite_rows <- function(df) {
  ok <- rep(TRUE, nrow(df))
  for (col in df) {
    if (is.numeric(col)) ok <- ok & is.finite(col)
    else ok <- ok & !is.na(col)
  }
  ok
}

# Fit a linear model of a numeric y on predictors, keeping what the draw needs
# to add either Gaussian residual noise (norm) or a rank map (normrank).
norm_fit <- function(y, x, control) {
  if (!is.numeric(y)) {
    stop("method = \"norm\" needs a numeric target.", call. = FALSE)
  }
  x_all <- prep_predictors(x, max_levels = 32L)
  cc <- finite_rows(data.frame(.y = y, x_all, check.names = FALSE))
  if (!any(cc)) {
    if (!any(is.finite(y)))
      stop("method = \"norm\": no finite complete cases to fit on.", call. = FALSE)
    yfin <- y[is.finite(y)]
    return(list(mt = stats::terms(stats::as.formula(".y ~ 1"),
                                  data = data.frame(.y = yfin[1L])),
                beta = mean(yfin),
                s2 = if (length(yfin) > 1L) stats::var(yfin) else 0,
                df = max(length(yfin) - 1L, 1L),
                R = matrix(1, 1L, 1L), full_rank = FALSE,
                xref = x_all[, character(0), drop = FALSE],
                y = y, rng = range(yfin), as_int = is.integer(y)))
  }
  x  <- prune_linear_predictors(x_all, cc, drop_unused_levels = FALSE)
  df <- data.frame(.y = y, x, check.names = FALSE)
  mt <- if (ncol(x)) stats::terms(stats::as.formula(".y ~ ."), data = df)
        else          stats::terms(stats::as.formula(".y ~ 1"), data = df)
  # Fit on finite complete cases only: model.matrix() drops NA rows, so the
  # response must be subset to match or qr.coef() fails on a length mismatch,
  # and Inf/NaN crash qr().
  Xc   <- if (ncol(x)) stats::model.matrix(mt, df[cc, , drop = FALSE])
          else         matrix(1, nrow = sum(cc), ncol = 1L)
  yc   <- y[cc]
  w_all <- control$.row_weights
  if (!is.null(w_all) && length(w_all) != length(y)) w_all <- NULL
  if (!is.null(w_all)) {
    wc <- as.numeric(w_all[cc])
    sw <- sqrt(wc)
    Xw <- Xc * sw
    yw <- yc * sw
    qrX <- qr(Xw)
    beta <- qr.coef(qrX, yw)
    beta[!is.finite(beta)] <- 0
    resid <- as.vector(yc - Xc %*% beta)
    dfres <- max(nrow(Xc) - qrX$rank, 1L)
    s2 <- sum(wc * resid^2) / max(sum(wc) * dfres / nrow(Xc), 1e-12)
  } else {
    qrX  <- qr(Xc)
    beta <- qr.coef(qrX, yc)
    beta[!is.finite(beta)] <- 0
    resid  <- as.vector(yc - Xc %*% beta)
    dfres  <- max(nrow(Xc) - qrX$rank, 1L)
    s2     <- sum(resid^2) / dfres
  }
  if (!is.finite(s2) || s2 < 0) s2 <- 0
  yfin <- y[is.finite(y)]
  list(mt = mt, beta = beta, s2 = s2, df = dfres,
       R = qr.R(qrX), full_rank = qrX$rank == ncol(Xc),
       xref = x, y = y,
       rng = if (length(yfin)) range(yfin) else c(0, 0),
       as_int = is.integer(y))
}

# Continuous prediction mu + noise; `proper` also draws (sigma^2, beta) from the
# Bayesian posterior. Shared by norm (clamp / integerise) and normrank (rank map).
norm_continuous <- function(model, x, control) {
  x    <- prep_predictors(x[, names(model$xref), drop = FALSE],
                          levels_from = model$xref)
  beta <- model$beta; s2 <- model$s2
  if (isTRUE(control$proper) && model$full_rank && is.finite(s2) && s2 > 0) {
    s2   <- model$s2 * model$df / stats::rchisq(1L, model$df)
    Rinv <- backsolve(model$R, diag(length(beta)))
    beta <- beta + sqrt(s2) * as.vector(Rinv %*% stats::rnorm(length(beta)))
  }
  if (!is.finite(s2) || s2 < 0) s2 <- 0
  # Predict only on rows whose predictors are all present and finite; missing or
  # non-finite predictors give a missing prediction rather than a crash.
  out <- rep(NA_real_, nrow(x))
  if (!ncol(x)) {
    return(rep(beta[1L], nrow(x)) + stats::rnorm(nrow(x), 0, sqrt(s2)))
  }
  cc  <- finite_rows(x)
  if (any(cc)) {
    Xs <- stats::model.matrix(model$mt,
                              data.frame(.y = 0, x[cc, , drop = FALSE],
                                         check.names = FALSE))
    out[cc] <- as.vector(Xs %*% beta) + stats::rnorm(nrow(Xs), 0, sqrt(s2))
  }
  out
}

norm_draw <- function(model, x, n, control) {
  out <- norm_continuous(model, x, control)
  out <- pmin(pmax(out, model$rng[1L]), model$rng[2L])
  if (model$as_int) out <- as.integer(round(out))
  out
}
method_norm <- list(fit = norm_fit, draw = norm_draw,
                    numeric = TRUE, categorical = FALSE, needs_predictors = TRUE)

# normrank: predict on the continuous scale, then map each synthetic value to the
# observed value at the matching rank, so the marginal is preserved exactly.
normrank_draw <- function(model, x, n, control) {
  z   <- norm_continuous(model, x, control)          # may hold NA (missing preds)
  obs <- sort(model$y)                               # observed, non-NA, ascending
  out <- model$y[rep(NA_integer_, length(z))]        # typed NA vector
  fin <- is.finite(z)
  if (any(fin)) {
    q   <- (rank(z[fin], ties.method = "first") - 0.5) / sum(fin)
    idx <- pmax(1L, pmin(length(obs), ceiling(q * length(obs))))
    out[fin] <- obs[idx]
  }
  out
}
method_normrank <- list(fit = norm_fit, draw = normrank_draw,
                        numeric = TRUE, categorical = FALSE, needs_predictors = TRUE)

# --- pmm: Predictive Mean Matching (numeric-only) ---------------------------
pmm_fit <- function(y, x, control) {
  base <- norm_fit(y, x, control)
  xp <- prep_predictors(x[, names(base$xref), drop = FALSE],
                        levels_from = base$xref)
  df <- data.frame(.y = y, xp, check.names = FALSE)
  cc <- finite_rows(df)
  Xc <- if (ncol(xp)) stats::model.matrix(base$mt, df[cc, , drop = FALSE])
        else          matrix(1, nrow = sum(cc), ncol = 1L)
  base$mu_train <- as.vector(Xc %*% base$beta)
  base$y_obs    <- y[cc]
  base
}
pmm_draw <- function(model, x, n, control) {
  xs   <- prep_predictors(x[, names(model$xref), drop = FALSE],
                          levels_from = model$xref)
  beta <- model$beta
  if (isTRUE(control$proper) && model$full_rank && is.finite(model$s2) && model$s2 > 0) {
    s2   <- model$s2 * model$df / stats::rchisq(1L, model$df)
    Rinv <- backsolve(model$R, diag(length(beta)))
    beta <- beta + sqrt(s2) * as.vector(Rinv %*% stats::rnorm(length(beta)))
  }
  out <- model$y[rep(NA_integer_, nrow(xs))]
  cc  <- if (ncol(xs)) finite_rows(xs) else rep(TRUE, nrow(xs))
  if (any(cc)) {
    Xs <- if (ncol(xs))
      stats::model.matrix(model$mt, data.frame(.y = 0, xs[cc, , drop = FALSE],
                                               check.names = FALSE))
    else
      matrix(1, nrow = sum(cc), ncol = 1L)
    mu_syn <- as.vector(Xs %*% beta)
    mu_tr  <- model$mu_train
    y_obs  <- model$y_obs
    k_don  <- min(5L, length(y_obs))
    ord_tr <- order(mu_tr)
    mu_s   <- mu_tr[ord_tr]
    y_s    <- y_obs[ord_tr]
    chosen <- vapply(mu_syn, function(mval) {
      # Fast binary search window around nearest sorted training prediction
      pos <- findInterval(mval, mu_s)
      lo  <- max(1L, pos - k_don)
      hi  <- min(length(mu_s), pos + k_don)
      cand <- lo:hi
      d <- abs(mu_s[cand] - mval)
      top <- cand[order(d)[seq_len(min(k_don, length(cand)))]]
      top[sample.int(length(top), 1L)]
    }, integer(1))
    out[cc] <- y_s[chosen]
  }
  out
}
method_pmm <- list(fit = pmm_fit, draw = pmm_draw,
                   numeric = TRUE, categorical = FALSE, needs_predictors = TRUE)

# --- logreg / polyreg / poisson: Base-R GLM synthesisers --------------------
# Safe prediction helper for stats::glm() fits: when IRLS hits complete
# separation with rank-deficient collinear factors, fit$qr$qr can contain
# NaN/Inf entries even though coefficients are finite, causing predict.glm()
# to crash in qr.default(tR) with "NA/NaN/Inf in foreign function call".
glm_safe_predict <- function(fit, newdata, fallback) {
  out <- rep(fallback, nrow(newdata))
  if (is.null(fit) || !nrow(newdata)) return(out)
  qr_mat <- fit$qr$qr
  if (!is.null(qr_mat) && all(is.finite(qr_mat))) {
    pr <- suppressWarnings(
      stats::predict(fit, newdata = newdata, type = "response")
    )
    pr[!is.finite(pr)] <- fallback
    return(pr)
  }
  tt <- stats::delete.response(stats::terms(fit))
  mm <- tryCatch(
    stats::model.matrix(tt, data = newdata, xlev = fit$xlevels),
    error = function(e) NULL
  )
  beta <- stats::coef(fit)
  if (is.null(mm) || is.null(beta) || ncol(mm) != length(beta)) return(out)
  ok <- is.finite(beta)
  if (!any(ok)) return(out)
  eta <- as.vector(mm[, ok, drop = FALSE] %*% beta[ok])
  pr <- fit$family$linkinv(eta)
  pr[!is.finite(pr)] <- fallback
  pr
}

glm_prep_design <- function(y, x, control) {
  x <- prep_predictors(x, max_levels = 32L)
  w <- control$.row_weights
  if (!is.null(w) && length(w) != length(y)) w <- NULL
  yy <- y
  ww <- w
  if (isTRUE(control$proper)) {
    bi <- sample.int(length(y), length(y), replace = TRUE, prob = w)
    yy <- y[bi]; x <- x[bi, , drop = FALSE]
    ww <- if (!is.null(w)) w[bi] else NULL
  }
  list(y = yy, x = x, w = ww)
}

logreg_fit <- function(y, x, control) {
  obs_lv <- if (is.factor(y)) levels(droplevels(y)) else sort(unique(as.character(y[!is.na(y)])))
  if (length(obs_lv) != 2L) {
    stop("method = \"logreg\" needs a binary (2-level) categorical or logical target.",
         call. = FALSE)
  }
  all_lv <- if (is.factor(y)) levels(y) else obs_lv
  d <- glm_prep_design(y, x, control)
  yy <- d$y; xp <- d$x; ww <- d$w
  yb <- ifelse(is.na(yy), NA_integer_, as.integer(as.character(yy) == obs_lv[2L]))
  cc <- stats::complete.cases(data.frame(.y = yb, xp, check.names = FALSE))
  xp_fit <- prune_linear_predictors(xp, cc, drop_unused_levels = TRUE)
  p_marg <- if (any(cc)) {
    if (!is.null(ww)) sum(ww[cc] * yb[cc]) / sum(ww[cc]) else mean(yb[cc])
  } else mean(yb, na.rm = TRUE)
  if (!is.finite(p_marg)) p_marg <- 0.5
  fit <- if (any(cc) && ncol(xp_fit) && length(unique(yb[cc])) == 2L) {
    gdf <- data.frame(.y = yb, xp_fit, check.names = FALSE)[cc, , drop = FALSE]
    if (!is.null(ww)) {
      w_sub <- ww[cc]
      suppressWarnings(do.call(stats::glm, list(
        formula = .y ~ ., data = gdf, weights = w_sub,
        family = stats::quasibinomial()
      )))
    } else {
      suppressWarnings(stats::glm(.y ~ ., data = gdf, family = stats::binomial()))
    }
  } else NULL
  list(fit = fit, levels = all_lv, obs_levels = obs_lv,
       template = y[integer(0)], xref = xp_fit, p_marg = p_marg)
}
logreg_draw <- function(model, x, n, control) {
  p <- rep(model$p_marg, nrow(x))
  if (!is.null(model$fit) && ncol(model$xref)) {
    xs <- prep_predictors(x[, names(model$xref), drop = FALSE],
                          levels_from = model$xref)
    cc <- stats::complete.cases(xs)
    if (any(cc)) {
      pr <- glm_safe_predict(model$fit, xs[cc, , drop = FALSE], model$p_marg)
      p[cc] <- pmin(pmax(pr, 0), 1)
    }
  }
  draw <- stats::rbinom(nrow(x), 1L, p)
  obs_lv <- model$obs_levels %||% model$levels
  vals <- obs_lv[draw + 1L]
  if (is.logical(model$template)) return(vals == "TRUE")
  if (is.factor(model$template))  return(factor(vals, levels = model$levels,
                                                ordered = is.ordered(model$template)))
  vals
}
method_logreg <- list(fit = logreg_fit, draw = logreg_draw,
                      numeric = FALSE, categorical = TRUE, needs_predictors = TRUE)

polyreg_fit <- function(y, x, control) {
  d <- glm_prep_design(y, x, control)
  yy <- d$y; xp <- d$x; ww <- d$w
  lv <- if (is.factor(yy)) levels(yy) else sort(unique(as.character(yy[!is.na(yy)])))
  yc <- as.character(yy)
  obs <- !is.na(yc)
  tab <- if (!is.null(ww) && any(obs)) {
    as.numeric(tapply(ww[obs], factor(yc[obs], levels = lv), sum))
  } else {
    tabulate(match(yc[obs], lv), length(lv))
  }
  tab[is.na(tab)] <- 0
  pmarg <- if (sum(tab) > 0) tab / sum(tab) else rep(1 / length(lv), length(lv))
  cc <- !is.na(yc) & stats::complete.cases(xp)
  xp_fit <- prune_linear_predictors(xp, cc, drop_unused_levels = TRUE)
  fits <- lapply(seq_along(lv), function(k) {
    yb <- as.integer(!is.na(yc) & yc == lv[k])
    if (!any(cc) || !ncol(xp_fit) || sum(yb[cc]) == 0L || sum(yb[cc]) == sum(cc)) {
      return(if (any(cc)) {
        if (!is.null(ww)) sum(ww[cc] * yb[cc]) / sum(ww[cc]) else mean(yb[cc])
      } else pmarg[k])
    }
    gdf <- data.frame(.y = yb, xp_fit, check.names = FALSE)[cc, , drop = FALSE]
    if (!is.null(ww)) {
      w_sub <- ww[cc]
      suppressWarnings(do.call(stats::glm, list(
        formula = .y ~ ., data = gdf, weights = w_sub,
        family = stats::quasibinomial()
      )))
    } else {
      suppressWarnings(stats::glm(.y ~ ., data = gdf, family = stats::binomial()))
    }
  })
  list(fits = fits, levels = lv, template = y[integer(0)], xref = xp_fit, pmarg = pmarg)
}
polyreg_draw <- function(model, x, n, control) {
  K  <- length(model$levels)
  P  <- matrix(rep(model$pmarg, each = nrow(x)), nrow = nrow(x), ncol = K)
  if (ncol(model$xref)) {
    xs <- prep_predictors(x[, names(model$xref), drop = FALSE],
                          levels_from = model$xref)
    cc <- stats::complete.cases(xs)
    if (any(cc)) {
      x_cc <- xs[cc, , drop = FALSE]
      for (k in seq_len(K)) {
        fk <- model$fits[[k]]
        if (is.numeric(fk)) {
          P[cc, k] <- fk
        } else {
          pr <- glm_safe_predict(fk, x_cc, model$pmarg[k])
          P[cc, k] <- pmax(pr, 1e-8)
        }
      }
    }
  }
  rs <- rowSums(P)
  rs[rs <= 0] <- 1
  P <- P / rs
  idx <- apply(P, 1L, function(pr) sample.int(K, 1L, prob = pr))
  vals <- model$levels[idx]
  if (is.logical(model$template)) return(vals == "TRUE")
  if (is.factor(model$template))  return(factor(vals, levels = model$levels,
                                                ordered = is.ordered(model$template)))
  vals
}
method_polyreg <- list(fit = polyreg_fit, draw = polyreg_draw,
                       numeric = FALSE, categorical = TRUE, needs_predictors = TRUE)

poisson_fit <- function(y, x, control) {
  if (!is.numeric(y) || any(y[!is.na(y)] < 0)) {
    stop("method = \"poisson\" needs a non-negative numeric/integer target.",
         call. = FALSE)
  }
  d <- glm_prep_design(y, x, control)
  yy <- round(d$y); xp <- d$x; ww <- d$w
  cc <- stats::complete.cases(data.frame(.y = yy, xp, check.names = FALSE))
  xp_fit <- prune_linear_predictors(xp, cc, drop_unused_levels = TRUE)
  mean_y <- if (any(cc)) {
    if (!is.null(ww)) sum(ww[cc] * yy[cc]) / sum(ww[cc]) else mean(yy[cc], na.rm = TRUE)
  } else mean(yy, na.rm = TRUE)
  if (!is.finite(mean_y)) mean_y <- 0
  mx <- suppressWarnings(if (any(cc)) max(yy[cc], na.rm = TRUE) else max(yy, na.rm = TRUE))
  if (!is.finite(mx)) mx <- mean_y
  fit <- if (any(cc) && ncol(xp_fit)) {
    gdf <- data.frame(.y = yy, xp_fit, check.names = FALSE)[cc, , drop = FALSE]
    if (!is.null(ww)) {
      w_sub <- ww[cc]
      suppressWarnings(do.call(stats::glm, list(
        formula = .y ~ ., data = gdf, weights = w_sub,
        family = stats::quasipoisson()
      )))
    } else {
      suppressWarnings(stats::glm(.y ~ ., data = gdf, family = stats::poisson()))
    }
  } else NULL
  list(fit = fit, xref = xp_fit, mean_y = mean_y, cap = max(mx * 5 + 10, 20))
}
poisson_draw <- function(model, x, n, control) {
  lam <- rep(model$mean_y, nrow(x))
  if (!is.null(model$fit) && ncol(model$xref)) {
    xs  <- prep_predictors(x[, names(model$xref), drop = FALSE],
                           levels_from = model$xref)
    cc  <- stats::complete.cases(xs)
    if (any(cc)) {
      pr <- glm_safe_predict(model$fit, xs[cc, , drop = FALSE], model$mean_y)
      lam[cc] <- pmin(pmax(pr, 0), model$cap)
    }
  }
  as.integer(stats::rpois(nrow(x), lam))
}
method_poisson <- list(fit = poisson_fit, draw = poisson_draw,
                       numeric = TRUE, categorical = FALSE, needs_predictors = TRUE)

# Register every built-in method. Called from .onLoad so the registry is ready
# before any synthesis runs.
register_builtin_methods <- function() {
  register_method("sample", method_sample$fit, method_sample$draw,
                  numeric = TRUE, categorical = TRUE, needs_predictors = FALSE)
  register_method("cart", method_cart$fit, method_cart$draw)
  register_method("forest", method_forest$fit, method_forest$draw)
  register_method("ctree", method_ctree$fit, method_ctree$draw)
  register_method("norm", method_norm$fit, method_norm$draw, categorical = FALSE)
  register_method("normrank", method_normrank$fit, method_normrank$draw,
                  categorical = FALSE)
  register_method("pmm", method_pmm$fit, method_pmm$draw, categorical = FALSE)
  register_method("logreg", method_logreg$fit, method_logreg$draw, numeric = FALSE)
  register_method("polyreg", method_polyreg$fit, method_polyreg$draw, numeric = FALSE)
  register_method("poisson", method_poisson$fit, method_poisson$draw, categorical = FALSE)
  invisible(TRUE)
}
