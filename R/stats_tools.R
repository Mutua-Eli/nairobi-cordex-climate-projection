# Statistical functions: aggregation, trend tests, GEV fitting, SPI, SPEI, PET and quantile delta mapping
roll_sum  <- function(x, k) as.numeric(stats::filter(x, rep(1, k), sides = 1))
roll_mean <- function(x, k) roll_sum(x, k) / k

annual_agg <- function(df, var, FUN = sum, min_frac = 0.9) {
  sp <- split(df[[var]], df$year)
  out <- vapply(sp, function(v) {
    if (mean(!is.na(v)) < min_frac) return(NA_real_)
    FUN(v, na.rm = TRUE)
  }, numeric(1))
  data.frame(year = as.integer(names(sp)), value = unname(out))
}

monthly_agg <- function(df, var, FUN = sum, min_frac = 0.8) {
  key <- paste(df$year, df$month)
  sp  <- split(df[[var]], factor(key, levels = unique(key)))
  out <- vapply(sp, function(v) {
    if (mean(!is.na(v)) < min_frac) return(NA_real_)
    FUN(v, na.rm = TRUE)
  }, numeric(1))
  ym <- do.call(rbind, strsplit(names(sp), " "))
  data.frame(year = as.integer(ym[, 1]), month = as.integer(ym[, 2]),
             value = unname(out))
}

in_window <- function(year, w) year >= w[1] & year <= w[2]
wlab      <- function(w) sprintf("%d-%d", w[1], w[2])

mk_test <- function(x) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < 8) return(c(S = NA, varS = NA, Z = NA, p = NA, tau = NA, n = n))
  s <- 0
  for (k in 1:(n - 1)) s <- s + sum(sign(x[(k + 1):n] - x[k]))
  tp <- table(x); tp <- tp[tp > 1]
  varS <- (n * (n - 1) * (2 * n + 5) - sum(tp * (tp - 1) * (2 * tp + 5))) / 18
  Z <- if (s > 0) (s - 1) / sqrt(varS) else if (s < 0) (s + 1) / sqrt(varS) else 0
  c(S = s, varS = varS, Z = Z, p = 2 * pnorm(-abs(Z)),
    tau = s / (n * (n - 1) / 2), n = n)
}

sen_slope <- function(t, x, conf = 0.95) {
  ok <- is.finite(x) & is.finite(t); t <- t[ok]; x <- x[ok]; n <- length(x)
  if (n < 3) return(c(slope = NA, lower = NA, upper = NA, intercept = NA))
  ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  sl <- sort((x[ij[, 2]] - x[ij[, 1]]) / (t[ij[, 2]] - t[ij[, 1]]))
  N  <- length(sl); b <- median(sl)
  C  <- qnorm(1 - (1 - conf) / 2) * sqrt(mk_test(x)[["varS"]])
  lo <- sl[max(1, round((N - C) / 2))]; hi <- sl[min(N, round((N + C) / 2) + 1)]
  c(slope = b, lower = lo, upper = hi, intercept = median(x - b * t))
}

mk_tfpw <- function(t, x) {
  ok <- is.finite(x); t <- t[ok]; x <- x[ok]; n <- length(x)
  b  <- sen_slope(t, x)[["slope"]]
  y  <- x - b * t
  r1 <- if (n > 3) acf(y, lag.max = 1, plot = FALSE)$acf[2] else 0
  if (abs(r1) > qnorm(0.975) / sqrt(n)) {
    yp <- y[-1] - r1 * y[-n]
    res <- mk_test(yp + b * t[-1]); res["prewhitened"] <- 1
  } else { res <- mk_test(x); res["prewhitened"] <- 0 }
  res["r1"] <- r1
  res
}

trend_summary <- function(year, x, w) {
  sel <- in_window(year, w) & is.finite(x)
  t <- year[sel]; v <- x[sel]
  if (length(v) < 10) return(NULL)
  fit <- summary(lm(v ~ t))$coefficients
  ss  <- sen_slope(t, v); mk <- mk_tfpw(t, v)
  data.frame(window = wlab(w), n_years = length(v), mean = mean(v),
             ols_slope_per_decade = 10 * fit[2, 1],
             ols_p = fit[2, 4],
             ols_intercept = fit[1, 1],
             sen_slope_per_decade = 10 * ss[["slope"]],
             sen_lower = 10 * ss[["lower"]], sen_upper = 10 * ss[["upper"]],
             mk_tau = mk[["tau"]], mk_p = mk[["p"]],
             prewhitened = mk[["prewhitened"]], lag1_acf = mk[["r1"]])
}

lmoments <- function(x) {
  x <- sort(x[is.finite(x)]); n <- length(x); j <- seq_len(n)
  b0 <- mean(x)
  b1 <- sum((j - 1) / (n - 1) * x) / n
  b2 <- sum((j - 1) * (j - 2) / ((n - 1) * (n - 2)) * x) / n
  l1 <- b0; l2 <- 2 * b1 - b0; l3 <- 6 * b2 - 6 * b1 + b0
  c(l1 = l1, l2 = l2, t3 = l3 / l2)
}

gev_lmom <- function(x) {
  if (sum(is.finite(x)) < 5) return(c(loc = NA, scale = NA, shape = NA))
  L <- lmoments(x)
  c0 <- 2 / (3 + L[["t3"]]) - log(2) / log(3)
  k  <- 7.8590 * c0 + 2.9554 * c0^2
  if (abs(k) < 1e-6) return(gumbel_lmom(x))
  a  <- L[["l2"]] * k / ((1 - 2^(-k)) * gamma(1 + k))
  xi <- L[["l1"]] - a * (1 - gamma(1 + k)) / k
  c(loc = xi, scale = a, shape = -k)
}

gumbel_lmom <- function(x) {
  L <- lmoments(x); a <- L[["l2"]] / log(2)
  c(loc = L[["l1"]] - 0.5772157 * a, scale = a, shape = 0)
}

gev_mle <- function(x) {
  x <- x[is.finite(x)]; p0 <- gev_lmom(x)
  nll <- function(p) {
    mu <- p[1]; sg <- exp(p[2]); xi <- p[3]
    z <- (x - mu) / sg
    if (abs(xi) < 1e-6) return(length(x) * log(sg) + sum(z) + sum(exp(-z)))
    y <- 1 + xi * z
    if (any(y <= 0)) return(1e10)
    length(x) * log(sg) + (1 + 1 / xi) * sum(log(y)) + sum(y^(-1 / xi))
  }
  o <- optim(c(p0[["loc"]], log(p0[["scale"]]), max(min(p0[["shape"]], 0.4), -0.4)),
             nll, method = "Nelder-Mead", control = list(maxit = 5000))
  c(loc = o$par[1], scale = exp(o$par[2]), shape = o$par[3], nll = o$value)
}

gev_rl <- function(par, T) {
  if (anyNA(par[c("loc", "scale", "shape")])) return(rep(NA_real_, length(T)))
  p <- 1 - 1 / T; y <- -log(p)
  if (abs(par[["shape"]]) < 1e-6) return(par[["loc"]] - par[["scale"]] * log(y))
  par[["loc"]] + par[["scale"]] / par[["shape"]] * (y^(-par[["shape"]]) - 1)
}

gev_rl_boot <- function(x, T, B = 1000, conf = 0.90, dist = c("gev", "gumbel")) {
  dist <- match.arg(dist); x <- x[is.finite(x)]
  fitf <- if (dist == "gev") gev_lmom else gumbel_lmom
  est  <- sapply(T, function(tt) gev_rl(fitf(x), tt))
  bs   <- replicate(B, { xb <- sample(x, replace = TRUE)
                         sapply(T, function(tt) gev_rl(fitf(xb), tt)) })
  bs   <- matrix(bs, nrow = length(T))
  a    <- (1 - conf) / 2
  data.frame(T = T, estimate = est,
             lower = apply(bs, 1, quantile, a, na.rm = TRUE),
             upper = apply(bs, 1, quantile, 1 - a, na.rm = TRUE))
}

gringorten <- function(n) (seq_len(n) - 0.44) / (n + 0.12)

spi_index <- function(year, month, prec, scale = 3, baseline) {
  acc <- roll_sum(prec, scale)
  out <- rep(NA_real_, length(acc))
  for (m in 1:12) {
    im  <- which(month == m)
    ref <- acc[im][in_window(year[im], baseline) & is.finite(acc[im])]
    if (length(ref) < 10) next
    q0  <- mean(ref <= 0); pos <- ref[ref > 0]
    A   <- log(mean(pos)) - mean(log(pos))
    shp <- (1 + sqrt(1 + 4 * A / 3)) / (4 * A); rte <- shp / mean(pos)
    v   <- acc[im]
    H   <- ifelse(v <= 0, q0, q0 + (1 - q0) * pgamma(v, shp, rte))
    H   <- pmin(pmax(H, 1e-6), 1 - 1e-6)
    out[im] <- qnorm(H)
  }
  out
}

glo_lmom <- function(x) {
  L <- lmoments(x); k <- -L[["t3"]]
  if (abs(k) < 1e-6) return(c(xi = L[["l1"]], alpha = L[["l2"]], k = 0))
  a  <- L[["l2"]] * sin(k * pi) / (k * pi)
  xi <- L[["l1"]] - a * (1 / k - pi / sin(k * pi))
  c(xi = xi, alpha = a, k = k)
}
pglo <- function(x, p) {
  y <- if (abs(p[["k"]]) < 1e-6) (x - p[["xi"]]) / p[["alpha"]] else {
    arg <- 1 - p[["k"]] * (x - p[["xi"]]) / p[["alpha"]]
    ifelse(arg > 0, -log(arg) / p[["k"]], sign(p[["k"]]) * Inf)
  }
  1 / (1 + exp(-y))
}

spei_index <- function(year, month, balance, scale = 3, baseline) {
  acc <- roll_sum(balance, scale)
  out <- rep(NA_real_, length(acc))
  for (m in 1:12) {
    im  <- which(month == m)
    ref <- acc[im][in_window(year[im], baseline) & is.finite(acc[im])]
    if (length(ref) < 10) next
    H <- pglo(acc[im], glo_lmom(ref))
    out[im] <- qnorm(pmin(pmax(H, 1e-6), 1 - 1e-6))
  }
  out
}

pet_hargreaves <- function(tmax, tmin, doy, lat_deg, year_length = 365) {
  J   <- doy * 365 / year_length
  phi <- lat_deg * pi / 180
  dr  <- 1 + 0.033 * cos(2 * pi * J / 365)
  dl  <- 0.409 * sin(2 * pi * J / 365 - 1.39)
  ws  <- acos(pmin(pmax(-tan(phi) * tan(dl), -1), 1))
  Ra  <- 24 * 60 / pi * 0.0820 * dr *
         (ws * sin(phi) * sin(dl) + cos(phi) * cos(dl) * sin(ws))
  tmean <- (tmax + tmin) / 2
  pmax(0, 0.0023 * 0.408 * Ra * (tmean + 17.8) * sqrt(pmax(tmax - tmin, 0)))
}

deficit_runs <- function(year, month, deficit) {
  deficit <- as.numeric(deficit)
  neg <- is.finite(deficit) & deficit < 0
  r   <- rle(neg); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  ev  <- which(r$values)
  if (!length(ev)) return(data.frame())
  do.call(rbind, lapply(ev, function(e) {
    idx <- starts[e]:ends[e]
    data.frame(start_year = year[idx[1]], start_month = month[idx[1]],
               duration_months = length(idx),
               severity_mm = -sum(deficit[idx]),
               intensity_mm_per_month = -mean(deficit[idx]))
  }))
}

qdm_correct <- function(obs_df, mod_df, var, calib, kind = c("ratio", "additive"),
                        half_window = 15, trace = 0.05) {
  kind  <- match.arg(kind)
  out   <- mod_df[[var]]
  years <- sort(unique(mod_df$year))
  jit   <- function(v) { if (kind == "ratio") { z <- v < trace & is.finite(v)
                          v[z] <- runif(sum(z), trace / 100, trace) }; v }
  set.seed(1)
  for (m in 1:12) {
    o  <- jit(obs_df[[var]][obs_df$month == m & in_window(obs_df$year, calib)])
    o  <- o[is.finite(o)]
    mh <- jit(mod_df[[var]][mod_df$month == m & in_window(mod_df$year, calib)])
    mh <- mh[is.finite(mh)]
    for (y in years) {
      w  <- c(max(min(years), y - half_window), min(max(years), y + half_window))
      if (diff(w) < 2 * half_window) {
        if (w[1] == min(years)) w[2] <- min(max(years), w[1] + 2 * half_window)
        else w[1] <- max(min(years), w[2] - 2 * half_window)
      }
      pw <- jit(mod_df[[var]][mod_df$month == m & in_window(mod_df$year, w)])
      pw <- pw[is.finite(pw)]
      tgt <- which(mod_df$month == m & mod_df$year == y)
      x   <- jit(mod_df[[var]][tgt])
      tau <- pmin(pmax(ecdf(pw)(x) - 0.5 / length(pw), 1e-4), 1 - 1e-4)
      if (kind == "ratio") {
        out[tgt] <- quantile(o, tau, type = 8, names = FALSE) *
                    x / pmax(quantile(mh, tau, type = 8, names = FALSE), trace / 100)
        out[tgt][out[tgt] < trace] <- 0
      } else {
        out[tgt] <- quantile(o, tau, type = 8, names = FALSE) +
                    x - quantile(mh, tau, type = 8, names = FALSE)
      }
    }
  }
  out
}
