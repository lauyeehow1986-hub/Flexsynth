# Internal input-validation helpers. Not exported.

# NULL-coalescing helper (base R gained `%||%` only in 4.4; we support >= 4.1).
`%||%` <- function(a, b) if (is.null(a)) b else a

validate_control <- function(tuning) {
  if (!inherits(tuning, "synth_control")) {
    stop("`tuning` must be a synth_control() object.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_privacy <- function(privacy) {
  if (!is.null(privacy) && !inherits(privacy, "dp_control")) {
    stop("`privacy` must be NULL or a dp_control() object.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_m <- function(m) {
  if (!is.numeric(m) || length(m) != 1L || is.na(m) || m < 1 || m != as.integer(m)) {
    stop("`m` must be a single positive integer.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_structure <- function(structure) {
  if (!inherits(structure, "formula") || length(structure) != 2L) {
    stop("`structure` must be a one-sided formula, e.g. ~ id / visit.",
         call. = FALSE)
  }
  invisible(TRUE)
}

validate_synth_inputs <- function(data, structure, tuning, privacy, m) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame in long format.", call. = FALSE)
  }
  bad_mat <- names(data)[vapply(data, function(col) {
    if (is_surv(col)) return(FALSE)
    d <- dim(col)
    !is.null(d) && length(d) >= 2L && d[2L] > 1L
  }, logical(1L))]
  if (length(bad_mat)) {
    stop(sprintf(
      "Unsupported multi-column matrix/array column(s) in `data`: %s. Split into atomic columns (e.g., separate time and status columns for survival::Surv) before calling synth().",
      paste(bad_mat, collapse = ", ")
    ), call. = FALSE)
  }
  validate_structure(structure)
  validate_control(tuning)
  validate_privacy(privacy)
  validate_m(m)
  invisible(TRUE)
}
