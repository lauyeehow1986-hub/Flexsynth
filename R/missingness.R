# Missing-data model for Track A synthesis.
#
# A variable with NAs is split into (1) a companion *missingness indicator* -- a
# factor with levels "FALSE"/"TRUE" -- synthesised in sequence just before the
# variable, so whether a value is missing can depend on the variables already
# synthesised (and, for a time-varying column, carry its own within-unit
# dependence), and (2) the value itself, whose model is fitted on the observed
# rows only. The variable's NAs are meanwhile replaced by a placeholder so its
# role as a *predictor* of later variables never propagates missingness. After
# generation the indicator drives which synthetic rows are set back to NA and is
# then dropped. This mirrors synthpop's approach and preserves both the
# missingness rate and its association with other variables.

# Placeholder for a variable's missing entries: the median for numeric columns,
# the modal observed value otherwise (kept in the column's own type).
impute_placeholder <- function(x) {
  obs <- x[!is.na(x)]
  if (!length(obs)) return(x[[1L]])                 # all-missing: any typed value
  if (is.numeric(obs)) {
    ph <- stats::median(obs)
    if (is.integer(x)) ph <- as.integer(round(ph))
    return(ph)
  }
  ux <- unique(obs)
  ux[which.max(tabulate(match(obs, ux)))]           # modal value, original type
}

# Augment `data` with a missingness indicator for every `synth_cols` variable
# that has any NA, impute those NAs with a placeholder, and return the widened
# data, the new synthesis order (indicator inserted before each variable), and a
# map value-column -> indicator-column.
prepare_missingness <- function(data, synth_cols) {
  na_map    <- list()
  new_order <- character(0)
  data2     <- data
  for (v in synth_cols) {
    if (anyNA(data[[v]])) {
      ind <- paste0(".na_", v)
      while (ind %in% names(data2)) ind <- paste0(ind, "_")
      data2[[ind]] <- factor(ifelse(is.na(data[[v]]), "TRUE", "FALSE"),
                             levels = c("FALSE", "TRUE"))
      col <- data2[[v]]; col[is.na(col)] <- impute_placeholder(data[[v]])
      data2[[v]] <- col
      na_map[[v]] <- list(ind = ind)
      new_order <- c(new_order, ind, v)
    } else {
      new_order <- c(new_order, v)
    }
  }
  list(data = data2, synth_cols = new_order, na_map = na_map)
}

# Names of the indicator columns in a na_map.
indicator_cols <- function(na_map) {
  if (!length(na_map)) return(character(0))
  vapply(na_map, `[[`, character(1), "ind")
}

# The training rows on which a variable's *value* model should be fitted: all
# rows when the variable has no indicator, otherwise only its observed rows.
fit_rows <- function(train, v, na_map) {
  if (is.null(na_map) || is.null(na_map[[v]])) return(seq_len(nrow(train)))
  obs <- which(train[[na_map[[v]]$ind]] == "FALSE")
  if (length(obs)) obs else seq_len(nrow(train))    # guard: no observed rows
}

# Byte-safe detector for empty ("") or ASCII-whitespace-only strings in plain
# character vectors and factors (both unordered and ordered). Returns a logical
# vector of length(x); real NAs return FALSE so blanks and NAs stay distinct.
is_blank_string <- function(x) {
  if (!length(x)) return(logical(0))
  if (is.factor(x)) {
    lv <- levels(x)
    bl_lv <- grepl("^[[:space:]]*$", lv, useBytes = TRUE)
    if (!any(bl_lv)) return(logical(length(x)))
    return(!is.na(x) & bl_lv[as.integer(x)])
  }
  if (is.character(x) && !is.object(x)) {
    return(!is.na(x) & grepl("^[[:space:]]*$", x, useBytes = TRUE))
  }
  logical(length(x))
}

# Convert empty / whitespace-only strings in `cols` to typed NA (character ->
# NA_character_, factor/ordered -> NA with blank levels removed). Opt-in only;
# never called unless blank_as_na = TRUE.
normalise_blank_strings <- function(data, cols = names(data)) {
  if (!length(cols) || !nrow(data)) return(data)
  cols <- intersect(cols, names(data))
  for (v in cols) {
    col <- data[[v]]
    if (is.factor(col)) {
      lv <- levels(col)
      bl_lv <- grepl("^[[:space:]]*$", lv, useBytes = TRUE)
      if (any(bl_lv)) {
        is_bl <- !is.na(col) & bl_lv[as.integer(col)]
        col[is_bl] <- NA
        keep_lv <- lv[!bl_lv]
        data[[v]] <- factor(as.character(col), levels = keep_lv,
                            ordered = is.ordered(col))
      }
    } else if (is.character(col) && !is.object(col)) {
      is_bl <- !is.na(col) & grepl("^[[:space:]]*$", col, useBytes = TRUE)
      if (any(is_bl)) {
        col[is_bl] <- NA_character_
        data[[v]] <- col
      }
    }
  }
  data
}

# Impose the synthesised missingness on `syn`: when mode == "preserve" (default),
# set each value column to NA where its indicator says "TRUE"; when
# mode == "impute", retain the observed-conditional synthetic value instead.
# Always drops the indicator columns.
impose_missingness <- function(syn, na_map, mode = "preserve") {
  preserve <- !identical(mode, "impute")
  for (v in names(na_map)) {
    ind  <- na_map[[v]]$ind
    if (preserve) {
      miss <- !is.na(syn[[ind]]) & syn[[ind]] == "TRUE"
      syn[[v]][miss] <- NA
    }
    syn[[ind]] <- NULL
  }
  syn
}
