# Annual minimum of the n-day moving average (generalised version of the course script MAM2.r)
annual_moving_average_minimum <- function(x, interval, value_col = "pr", year = NULL,
                          month = NULL, year_start_month = 1, min_frac = 0.9) {
  if (inherits(x, "xts")) {
    idx   <- zoo::index(x)
    year  <- as.integer(format(idx, "%Y")); month <- as.integer(format(idx, "%m"))
    v     <- as.numeric(zoo::coredata(x)[, 1])
  } else if (is.data.frame(x)) {
    year  <- x$year; month <- x$month; v <- as.numeric(x[[value_col]])
  } else {
    v <- as.numeric(x)
    if (is.null(year)) stop("Give `year` (and `month`) when x is a vector")
  }
  if (is.null(month)) month <- rep(1L, length(v))
  hyear <- if (year_start_month == 1) year else ifelse(month >= year_start_month, year, year - 1L)
  ma <- as.numeric(stats::filter(v, rep(1 / interval, interval), sides = 1))
  if (anyNA(v)) {
    cs  <- cumsum(ifelse(is.na(v), 0, v)); cn <- cumsum(!is.na(v))
    lag <- function(z) c(rep(0, interval), head(z, -interval))
    n_ok <- cn - lag(cn)
    ma <- ifelse(n_ok >= 0.8 * interval, (cs - lag(cs)) / n_ok, NA)
    ma[seq_len(interval - 1)] <- NA
  }
  yrs <- unique(hyear)
  ndays <- table(hyear)
  full  <- as.integer(names(ndays))[ndays >= 0.95 * max(ndays)]
  res <- lapply(yrs, function(y) {
    sel <- hyear == y
    valid <- mean(!is.na(v[sel]))
    m <- if (y %in% full && valid >= min_frac && any(is.finite(ma[sel])))
           min(ma[sel], na.rm = TRUE) else NA_real_
    data.frame(year = y, am_min = m, n_days = sum(sel), frac_valid = valid)
  })
  out <- do.call(rbind, res)
  attr(out, "interval") <- interval
  out
}
