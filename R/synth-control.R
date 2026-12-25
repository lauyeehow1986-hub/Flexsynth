#' Tuning controls for synthesis
#'
#' Collects the fine-grained knobs for the sequential synthesis engine. Strong
#' defaults mean beginners can ignore this; power users can tune the
#' utility / privacy / speed trade-off. Returns a validated `synth_control`
#' object consumed by [synth()] and [synth_linked()].
#'
#' @param visit_sequence Optional character vector giving the order in which
#'   variables are synthesised. `NULL` uses the natural (left-to-right) order.
#' @param predictor_matrix Optional 0/1 matrix marking, for each variable, which
#'   variables may predict it (including cross-table predictors). `NULL` lets
#'   the engine derive a sensible default.
#' @param method Optional per-variable method override; a single string applies
#'   globally. `NULL` uses the call-level `method`.
#' @param proper Logical; use proper (`TRUE`) vs improper (`FALSE`) synthesis.
#' @param count_model How the number of rows per unit is drawn for nested /
#'   longitudinal data. `"marginal"` (default) resamples the observed unit sizes
#'   independently of any covariate. `"conditional"` synthesises the subject-level
#'   covariates first and draws each unit's size from a CART model of size on
#'   those covariates, so a dependence such as "sicker patients have more visits"
#'   is preserved. Only takes effect when the structure is nested and there are
#'   subject-level covariates; ignored for flat single-row-per-unit data.
#' @param k Optional size of each synthetic dataset. `NULL` matches the input.
#' @param cart,forest Named lists of hyperparameters passed to the CART / random
#'   forest backends. For `forest`, `ntree` (number of trees, default 10) and
#'   `mtry` (predictors tried per tree, default all) are recognised.
#' @param smoothing Numeric-variable kernel smoothing. `NULL` (default) is
#'   **auto**: smooth numeric variables that look continuous (more than 20
#'   distinct values), so their draws are not confined to the observed values --
#'   improving marginal realism and reducing exact-value replication. `TRUE` /
#'   `"density"` smooths every numeric variable; `FALSE` / `"none"` disables
#'   smoothing; a character vector smooths exactly the named variables. Auto
#'   resolution applies to single-table [synth()]; [synth_linked()] children are
#'   unsmoothed unless named explicitly.
#' @param constraint_max_tries Integer; how many times [synth()] may regenerate
#'   while rejection-sampling to satisfy `constraints`. Defaults to 50.
#' @param temporal A [temporal_control()] object (or `"auto"`, `"codec_only"`,
#'   `"off"`) governing native `Date`, `POSIXct`, `POSIXlt`, `difftime`, and
#'   `hms` synthesis. Defaults to `temporal_control()`.
#' @param parallel Controls parallel generation of the `m` synthetic replicates.
#'   `FALSE` (default) synthesises serially. `TRUE` uses all available workers
#'   (`getOption("mc.cores")`, else [parallel::detectCores()]); a positive
#'   integer sets an explicit worker count. Parallelism spreads the independent
#'   replicates over a cluster, so it only helps when `m > 1`. A parallel run is
#'   reproducible for a fixed (`seed`, worker count) via independent L'Ecuyer
#'   RNG streams, but its output differs from a serial run with the same seed.
#' @param missingness How Track A synthesis handles `NA` values: `"preserve"`
#'   (default) synthesises a companion missingness indicator so real `NA` rates
#'   and missing-at-random associations are reproduced; `"impute"` fits each
#'   variable's value model on observed rows only and outputs the conditional
#'   synthetic draws without re-imposing `NA`s (100%-missing columns remain
#'   `NA`).
#' @param blank_as_na Logical; if `FALSE` (default), empty (`""`) and
#'   whitespace-only strings in character and factor columns are left untouched
#'   as ordinary categories (still reported by [check_feasibility()] and
#'   [diagnose()]). If `TRUE`, they are converted to typed `NA` (and blank
#'   factor levels dropped) before modelling.
#' @param weights Optional Track A survey/sampling weights: `NULL` (default), a
#'   single column name in `data`, or a finite strictly positive numeric vector
#'   of length `nrow(data)`. Used for weighted unit resampling, weighted model
#'   fitting, and weighted leaf donor sampling. Rejected under Track B DP
#'   (use [rake_weights()] on synthetic output with public margins instead).
#'
#' @return An object of class `synth_control` (a validated list).
#' @export
#' @examples
#' ctrl <- synth_control(proper = TRUE, cart = list(minbucket = 5))
#' ctrl
synth_control <- function(visit_sequence = NULL,
                          predictor_matrix = NULL,
                          method = NULL,
                          smoothing = NULL,
                          proper = FALSE,
                          count_model = c("marginal", "conditional"),
                          k = NULL,
                          cart = list(),
                          forest = list(),
                          constraint_max_tries = 50L,
                          temporal = temporal_control(),
                          parallel = FALSE,
                          missingness = c("preserve", "impute"),
                          blank_as_na = FALSE,
                          weights = NULL) {
  count_model <- match.arg(count_model)
  missingness <- match.arg(missingness)
  temporal <- normalise_temporal_control(temporal)
  if (!is.null(visit_sequence) && !is.character(visit_sequence)) {
    stop("`visit_sequence` must be NULL or a character vector.", call. = FALSE)
  }
  if (!is.null(predictor_matrix) && !is.matrix(predictor_matrix)) {
    stop("`predictor_matrix` must be NULL or a matrix.", call. = FALSE)
  }
  if (!is.logical(proper) || length(proper) != 1L || is.na(proper)) {
    stop("`proper` must be a single TRUE/FALSE.", call. = FALSE)
  }
  if (!is.null(k) && (!is.numeric(k) || length(k) != 1L || k < 1)) {
    stop("`k` must be NULL or a single positive number.", call. = FALSE)
  }
  if (!is.list(cart) || !is.list(forest)) {
    stop("`cart` and `forest` must be lists of hyperparameters.", call. = FALSE)
  }
  ok_sm <- is.null(smoothing) ||
    (is.logical(smoothing) && length(smoothing) == 1L && !is.na(smoothing)) ||
    is.character(smoothing)
  if (!ok_sm) {
    stop(paste0("`smoothing` must be NULL, TRUE/FALSE, \"density\"/\"none\", or ",
                "a character vector of variable names."), call. = FALSE)
  }
  if (!is.numeric(constraint_max_tries) || length(constraint_max_tries) != 1L ||
      is.na(constraint_max_tries) || constraint_max_tries < 1) {
    stop("`constraint_max_tries` must be a single positive integer.", call. = FALSE)
  }
  ok_parallel <- length(parallel) == 1L && !is.na(parallel) &&
    (is.logical(parallel) ||
       (is.numeric(parallel) && parallel >= 1 && parallel == as.integer(parallel)))
  if (!ok_parallel) {
    stop("`parallel` must be a single TRUE/FALSE or a positive integer.",
         call. = FALSE)
  }
  if (is.numeric(parallel)) parallel <- as.integer(parallel)
  if (!is.logical(blank_as_na) || length(blank_as_na) != 1L || is.na(blank_as_na)) {
    stop("`blank_as_na` must be a single TRUE/FALSE.", call. = FALSE)
  }
  if (!is.null(weights)) {
    ok_w_col <- is.character(weights) && length(weights) == 1L &&
      !is.na(weights) && nzchar(weights)
    ok_w_vec <- is.numeric(weights) && length(weights) >= 1L &&
      all(is.finite(weights)) && all(weights > 0)
    if (!ok_w_col && !ok_w_vec) {
      stop("`weights` must be NULL, a single non-empty column name, or a finite strictly positive numeric vector.",
           call. = FALSE)
    }
    if (ok_w_vec) weights <- as.numeric(weights)
  }

  structure(
    list(
      visit_sequence = visit_sequence,
      predictor_matrix = predictor_matrix,
      method = method,
      smoothing = smoothing,
      proper = proper,
      count_model = count_model,
      k = k,
      cart = cart,
      forest = forest,
      constraint_max_tries = as.integer(constraint_max_tries),
      temporal = temporal,
      parallel = parallel,
      missingness = missingness,
      blank_as_na = blank_as_na,
      weights = weights
    ),
    class = "synth_control"
  )
}

#' @export
print.synth_control <- function(x, ...) {
  fmt <- function(v) if (is.null(v)) "none" else paste(v, collapse = ", ")
  cat("<synth_control>\n")
  cat("  proper           :", x$proper, "\n")
  cat("  count_model      :", x$count_model %||% "marginal", "\n")
  cat("  k                :", if (is.null(x$k)) "match input" else x$k, "\n")
  cat("  method           :", if (is.null(x$method)) "call-level" else fmt(x$method), "\n")
  cat("  smoothing        :", if (isTRUE(x$smoothing)) "all numeric" else fmt(x$smoothing), "\n")
  cat("  missingness      :", x$missingness %||% "preserve", "\n")
  cat("  blank_as_na      :", isTRUE(x$blank_as_na), "\n")
  cat("  weights          :",
      if (is.null(x$weights)) "none"
      else if (is.character(x$weights)) paste0("column '", x$weights, "'")
      else paste0("vector (n=", length(x$weights), ")"), "\n")
  cat("  predictor_matrix :", if (is.null(x$predictor_matrix)) "default" else "custom", "\n")
  cat("  cart params      :", length(x$cart), "\n")
  cat("  forest params    :", length(x$forest), "\n")
  cat("  constraint tries :", x$constraint_max_tries, "\n")
  cat("  parallel         :",
      if (isFALSE(x$parallel)) "serial"
      else if (isTRUE(x$parallel)) "all workers"
      else paste(x$parallel, "workers"), "\n")
  invisible(x)
}
