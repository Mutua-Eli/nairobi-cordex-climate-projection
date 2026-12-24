# Functions to read, check and aggregate the station observations
read_station <- function(file) {
  hdr <- names(read.csv(file, nrows = 1))
  if (all(c("ELEMENT", "DATA_VALUE", "Q_FLAG") %in% hdr)) {
    g <- read.csv(file, colClasses = "character", na.strings = "")
    g <- g[g$ELEMENT %in% c("PRCP", "TMAX", "TMIN"), ]
    n_q <- sum(!is.na(g$Q_FLAG))
    g <- g[is.na(g$Q_FLAG), ]
    g$date <- as.Date(g$DATE, "%Y%m%d")
    g$val  <- as.numeric(g$DATA_VALUE) / 10
    dates <- seq(min(g$date), max(g$date), by = "day")
    out <- data.frame(date = dates)
    for (el in c("PRCP", "TMAX", "TMIN")) {
      e <- g[g$ELEMENT == el, ]
      nm <- c(PRCP = "pr", TMAX = "tmax", TMIN = "tmin")[[el]]
      out[[nm]] <- e$val[match(dates, e$date)]
      if (el == "PRCP") out$pr_source <- e$S_FLAG[match(dates, e$date)]
    }
    attr(out, "ghcn_qflag_removed") <- n_q
  } else {
    raw <- read.csv(file, stringsAsFactors = FALSE)
    raw$date <- as.Date(raw$date)
    raw <- raw[!duplicated(raw$date), ]
    dates <- seq(min(raw$date), max(raw$date), by = "day")
    out <- data.frame(date = dates)
    for (v in c("pr", "tmax", "tmin")) out[[v]] <- raw[[v]][match(dates, raw$date)]
    out$pr_source <- NA_character_
    attr(out, "ghcn_qflag_removed") <- 0
  }
  out$year  <- as.integer(format(out$date, "%Y"))
  out$month <- as.integer(format(out$date, "%m"))
  out
}

qc_station <- function(d) {
  f <- data.frame(
    pr_negative = !is.na(d$pr) & d$pr < 0,
    pr_extreme  = !is.na(d$pr) & d$pr > 300,
    t_inverted  = !is.na(d$tmax) & !is.na(d$tmin) & d$tmax < d$tmin,
    tmax_range  = !is.na(d$tmax) & (d$tmax > 40 | d$tmax < 5),
    tmin_range  = !is.na(d$tmin) & (d$tmin > 25 | d$tmin < -3))
  zflag <- function(x) { mu <- ave(x, d$month, FUN = function(z) mean(z, na.rm = TRUE))
    sdv <- ave(x, d$month, FUN = function(z) sd(z, na.rm = TRUE))
    !is.na(x) & abs(x - mu) > 5 * sdv }
  spike <- function(x) { nb <- (c(NA, head(x, -1)) + c(tail(x, -1), NA)) / 2
    !is.na(x) & !is.na(nb) & abs(x - nb) > 7 }
  f$tmax_outlier_5sd <- zflag(d$tmax) | spike(d$tmax)
  f$tmin_outlier_5sd <- zflag(d$tmin) | spike(d$tmin)
  d$pr[f$pr_negative | f$pr_extreme] <- NA
  flagged <- rbind(
    data.frame(date = d$date[f$tmax_outlier_5sd], variable = "tmax", value = d$tmax[f$tmax_outlier_5sd]),
    data.frame(date = d$date[f$tmin_outlier_5sd], variable = "tmin", value = d$tmin[f$tmin_outlier_5sd]))
  d$tmax[f$t_inverted | f$tmax_range | f$tmax_outlier_5sd] <- NA
  d$tmin[f$t_inverted | f$tmin_range | f$tmin_outlier_5sd] <- NA
  attr(d, "flagged_values") <- flagged
  attr(d, "qc_flags") <- colSums(f)
  d
}

month_validity <- function(year, month, x, max_missing, max_consecutive) {
  key <- paste(year, sprintf("%02d", month))
  sp  <- split(is.na(x), key)
  res <- vapply(sp, function(m) {
    r <- rle(m); run <- if (any(r$values)) max(r$lengths[r$values]) else 0
    c(n = length(m), miss = sum(m), run = run)
  }, numeric(3))
  ym <- do.call(rbind, strsplit(names(sp), " "))
  data.frame(year = as.integer(ym[, 1]), month = as.integer(ym[, 2]),
             n_days = res["n", ], n_missing = res["miss", ], max_gap = res["run", ],
             valid = res["miss", ] <= max_missing & res["run", ] <= max_consecutive)
}

var_rules <- function(v, R) {
  if (v == "pr") list(max_missing = R$pr_max_missing, max_consecutive = R$pr_max_missing)
  else list(max_missing = R$t_max_missing, max_consecutive = R$t_max_consecutive)
}

validity_table <- function(d, v, R, period) {
  r <- var_rules(v, R)
  mv <- month_validity(d$year, d$month, d[[v]], r$max_missing, r$max_consecutive)
  mv[in_window(mv$year, period), ]
}

usable_years <- function(mv, v, R) {
  k <- tapply(mv$valid, mv$year, sum)
  need <- if (v == "pr") 12 else R$min_valid_months_t
  as.integer(names(k)[k >= need])
}

longest_run <- function(years) {
  if (!length(years)) return(c(start = NA, end = NA, length = 0))
  y <- sort(years); brk <- c(0, which(diff(y) != 1), length(y))
  len <- diff(brk); i <- which.max(len)
  c(start = y[brk[i] + 1], end = y[brk[i + 1]], length = len[i])
}

neighbour_adjustment <- function(target, donor, month, kind = c("additive", "ratio")) {
  kind <- match.arg(kind)
  ok <- is.finite(target) & is.finite(donor)
  adj <- sapply(1:12, function(m) {
    s <- ok & month == m
    if (sum(s) < 30) return(NA_real_)
    if (kind == "additive") mean(target[s] - donor[s]) else sum(target[s]) / sum(donor[s])
  })
  list(adj = adj, n = sum(ok), corr = if (sum(ok) > 30) cor(target[ok], donor[ok]) else NA)
}

clim_mean <- function(df, v, years, FUN = mean) {
  d  <- df[df$year %in% years, ]
  mm <- monthly_agg(d, v, FUN, min_frac = 0.6)
  mean(tapply(mm$value, mm$month, mean, na.rm = TRUE), na.rm = TRUE)
}

annual_t_anomaly_mean <- function(df, v, min_months = 10) {
  mm <- monthly_agg(df, v, mean, min_frac = 0.6)
  clim <- tapply(mm$value, mm$month, mean, na.rm = TRUE)
  mm$anom <- mm$value - clim[mm$month]
  a <- tapply(mm$anom, mm$year, function(z) if (sum(is.finite(z)) >= min_months)
                mean(z, na.rm = TRUE) else NA_real_)
  data.frame(year = as.integer(names(a)), value = as.numeric(a) + mean(clim))
}
