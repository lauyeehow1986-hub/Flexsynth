# Internal: lossless codec for native R temporal classes.
# Not exported.
#
# Supports Date, POSIXct, POSIXlt, difftime, hms, and ITime without requiring
# any non-base packages in Imports. Every temporal column carries its exact S3
# class, timezone (`tzone`), `difftime` units, and empirical resolution quantum
# so synthesis, diagnostics, disclosure-risk distances, and DP discretisation
# operate on clean numeric values and restore exact typed vectors on output.

is_temporal <- function(x) {
  inherits(x, c("Date", "POSIXct", "POSIXlt", "difftime", "hms", "ITime"))
}

is_ordered_continuous <- function(x) {
  (is.numeric(x) && !is.object(x)) || is_temporal(x)
}

temporal_kind <- function(x) {
  if (inherits(x, "Date")) return("Date")
  if (inherits(x, "POSIXct")) return("POSIXct")
  if (inherits(x, "POSIXlt")) return("POSIXlt")
  if (inherits(x, "hms")) return("hms")
  if (inherits(x, "ITime")) return("ITime")
  if (inherits(x, "difftime")) return("difftime")
  NA_character_
}

temporal_to_numeric <- function(x) {
  if (inherits(x, "Date")) return(as.numeric(x))
  if (inherits(x, "POSIXct")) return(as.numeric(x))
  if (inherits(x, "POSIXlt")) return(as.numeric(as.POSIXct(x)))
  if (inherits(x, "difftime")) return(as.numeric(x, units = attr(x, "units")))
  if (inherits(x, c("hms", "ITime"))) return(as.numeric(x))
  as.numeric(x)
}

detect_temporal_quantum <- function(num_vals, kind) {
  vals <- num_vals[is.finite(num_vals)]
  if (!length(vals)) {
    return(if (kind %in% c("Date", "ITime")) 1 else NA_real_)
  }
  tol <- 1e-6
  is_multiple <- function(v, q) all(abs(v - round(v / q) * q) <= tol)

  if (kind == "Date") {
    return(if (is_multiple(vals, 1)) 1 else NA_real_)
  }
  if (kind %in% c("POSIXct", "POSIXlt", "hms", "ITime")) {
    for (q in c(86400, 3600, 60, 1)) {
      if (is_multiple(vals, q)) return(q)
    }
    return(if (kind == "ITime") 1 else NA_real_)
  }
  if (kind == "difftime") {
    if (is_multiple(vals, 1)) return(1)
    u <- sort(unique(vals))
    d <- diff(u)
    d <- d[d > tol]
    if (length(d)) {
      q <- min(d)
      if (q >= 1e-3 && is_multiple(vals, q)) return(q)
    }
    return(NA_real_)
  }
  NA_real_
}

temporal_spec <- function(x) {
  kind <- temporal_kind(x)
  num  <- temporal_to_numeric(x)
  tz   <- NULL
  if (kind %in% c("POSIXct", "POSIXlt")) {
    tz <- attr(x, "tzone")
    if (is.null(tz) || !length(tz)) tz <- ""
    if (kind == "POSIXlt" && length(tz) > 1L) tz <- tz[1L]
  }
  units_val <- if (kind %in% c("difftime", "hms")) attr(x, "units") else NULL
  if (kind == "difftime" && is.null(units_val)) units_val <- "secs"
  if (kind == "hms" && is.null(units_val)) units_val <- "secs"

  list(
    kind    = kind,
    class   = class(x),
    tzone   = tz,
    units   = units_val,
    quantum = detect_temporal_quantum(num, kind)
  )
}

snap_to_quantum <- function(num, quantum) {
  if (is.null(quantum) || !is.finite(quantum) || quantum <= 0) return(num)
  out <- num
  ok <- is.finite(out)
  out[ok] <- round(out[ok] / quantum) * quantum
  out
}

temporal_from_numeric <- function(num, spec, snap = TRUE) {
  vals <- as.numeric(num)
  if (isTRUE(snap)) vals <- snap_to_quantum(vals, spec$quantum)
  kind <- spec$kind
  if (kind == "Date") {
    return(as.Date(vals, origin = "1970-01-01"))
  }
  if (kind == "POSIXct") {
    tz <- if (is.null(spec$tzone) || !length(spec$tzone)) "" else spec$tzone[1L]
    out <- as.POSIXct(vals, origin = "1970-01-01", tz = tz)
    if (!is.null(spec$tzone) && length(spec$tzone)) attr(out, "tzone") <- spec$tzone
    return(out)
  }
  if (kind == "POSIXlt") {
    tz <- if (is.null(spec$tzone) || !length(spec$tzone)) "" else spec$tzone[1L]
    pct <- as.POSIXct(vals, origin = "1970-01-01", tz = tz)
    return(as.POSIXlt(pct, tz = tz))
  }
  if (kind == "difftime") {
    return(as.difftime(vals, units = spec$units %||% "secs"))
  }
  if (kind == "hms") {
    return(structure(vals, units = spec$units %||% "secs", class = spec$class))
  }
  if (kind == "ITime") {
    iv <- as.integer(round(vals))
    return(structure(iv, class = spec$class))
  }
  vals
}

temporal_bound_to_numeric <- function(bound, spec) {
  if (is.null(bound)) return(NULL)
  if (is.numeric(bound) && !is.object(bound)) {
    return(as.numeric(bound))
  }
  kind <- spec$kind
  if (kind == "Date") {
    if (inherits(bound, "Date")) return(as.numeric(bound))
    if (inherits(bound, c("POSIXct", "POSIXlt"))) return(as.numeric(as.Date(bound)))
  } else if (kind %in% c("POSIXct", "POSIXlt")) {
    if (inherits(bound, c("POSIXct", "POSIXlt"))) return(as.numeric(as.POSIXct(bound)))
    if (inherits(bound, "Date")) {
      tz <- if (is.null(spec$tzone) || !length(spec$tzone)) "UTC" else spec$tzone[1L]
      if (identical(tz, "")) tz <- "UTC"
      return(as.numeric(as.POSIXct(bound, tz = tz)))
    }
  } else if (kind == "difftime") {
    if (inherits(bound, "difftime")) {
      return(as.numeric(bound, units = spec$units %||% "secs"))
    }
  } else if (kind %in% c("hms", "ITime")) {
    if (inherits(bound, c("hms", "ITime", "difftime"))) {
      return(as.numeric(bound))
    }
  }
  stop(sprintf(
    "incompatible `bounds` class (%s) for %s column.",
    paste(class(bound), collapse = "/"), kind
  ), call. = FALSE)
}
