# Extreme value analysis: annual maxima, GEV fits, return levels and IDF curves
source("config.R")
set.seed(42)
mods <- lapply(names(CFG$models), function(m)
  read_model_series(m))
names(mods) <- names(CFG$models)
obs <- read.csv(file.path(CFG$dirs$series, "OBS.csv"))
windows <- c(list(CFG$baseline), CFG$fut_windows)
T <- CFG$return_periods

ams <- function(df) {
  out <- data.frame(year = sort(unique(df$year)))
  ok <- !is.na(annual_agg(df, "pr", sum, min_frac = 1)$value)
  for (d in CFG$idf_days) {
    df[[paste0("p", d)]] <- roll_sum(df$pr, d)
    a <- annual_agg(df, paste0("p", d), function(v, na.rm) if (all(is.na(v))) NA else max(v, na.rm = TRUE),
                    min_frac = 0)
    a$value[!ok] <- NA
    out[[paste0("Rx", d, "day")]] <- a$value[match(out$year, a$year)]
  }
  out$TXx <- annual_agg(df, "tasmax", max)$value[match(out$year, sort(unique(df$year)))]
  out$TNn <- annual_agg(df, "tasmin", min)$value[match(out$year, sort(unique(df$year)))]
  out
}
A <- lapply(c(list(OBS = obs), mods), ams)
for (n in names(A)) write.csv(A[[n]], file.path(CFG$dirs$tables,
                              sprintf("06_annual_maxima_%s.csv", n)), row.names = FALSE)

ev_vars <- c(paste0("Rx", CFG$idf_days, "day"), "TXx", "TNn")
res <- list(); rl_all <- list()
for (m in names(mods)) for (v in ev_vars) for (w in windows) {
  x <- A[[m]][[v]][in_window(A[[m]]$year, w)]; x <- x[is.finite(x)]
  sgn <- if (v == "TNn") -1 else 1
  pl <- gev_lmom(sgn * x); pm <- gev_mle(sgn * x)
  res[[length(res) + 1]] <- data.frame(model = m, variable = v, window = wlab(w),
    n = length(x), mean_AM = mean(x), max_AM = if (sgn > 0) max(x) else min(x),
    lmom_loc = sgn * pl[["loc"]], lmom_scale = pl[["scale"]], lmom_shape = pl[["shape"]],
    mle_loc = sgn * pm[["loc"]], mle_scale = pm[["scale"]], mle_shape = pm[["shape"]])
  if (v %in% c("Rx1day", "TXx")) {
    b <- gev_rl_boot(x, T, B = CFG$boot_B)
    rl_all[[length(rl_all) + 1]] <- cbind(model = m, variable = v, window = wlab(w), b)
  }
}
par_tab <- do.call(rbind, res); rl_tab <- do.call(rbind, rl_all)
write.csv(par_tab, file.path(CFG$dirs$tables, "06_gev_parameters_windows.csv"), row.names = FALSE)
write.csv(rl_tab, file.path(CFG$dirs$tables, "06_return_levels_windows.csv"), row.names = FALSE)

cf <- do.call(rbind, lapply(names(mods), function(m) {
  r <- rl_tab[rl_tab$model == m & rl_tab$variable == "Rx1day", ]
  b <- r[r$window == wlab(CFG$baseline), ]
  do.call(rbind, lapply(CFG$fut_windows, function(w) {
    f <- r[r$window == wlab(w), ]
    data.frame(model = m, window = wlab(w), T = f$T, CF = f$estimate / b$estimate)
  }))
}))
write.csv(cf, file.path(CFG$dirs$tables, "06_change_factors_Rx1day.csv"), row.names = FALSE)

png(file.path(CFG$dirs$figs, "06_return_levels_Rx1day.png"), 1800, 700, res = 150)
par(mfrow = c(1, length(mods)), mar = c(4.5, 4.5, 2.5, 1))
pal <- c("#2166ac", "#f4a582", "#d6604d", "#b2182b", "#67001f")
for (m in names(mods)) {
  r <- rl_tab[rl_tab$model == m & rl_tab$variable == "Rx1day", ]
  plot(NA, xlim = range(log(T)), ylim = range(c(r$lower, r$upper)), xaxt = "n",
       xlab = "Return period (years)", ylab = "Rx1day (mm)", main = m)
  axis(1, log(T), T)
  for (k in seq_along(windows)) {
    rk <- r[r$window == wlab(windows[[k]]), ]
    polygon(c(log(T), rev(log(T))), c(rk$lower, rev(rk$upper)),
            col = adjustcolor(pal[k], 0.12), border = NA)
    lines(log(T), rk$estimate, col = pal[k], lwd = 2, type = "b", pch = 16)
    x <- sort(A[[m]]$Rx1day[in_window(A[[m]]$year, windows[[k]])])
    pp <- gringorten(length(x)); points(log(1 / (1 - pp)), x, col = pal[k], cex = 0.5)
  }
  legend("topleft", sapply(windows, wlab), col = pal, lwd = 2, bty = "n", cex = 0.8)
}
dev.off()

idf_from_ams <- function(x_ams_daily) {
  P24 <- gev_rl(gev_lmom(CFG$fixed_interval_factor * x_ams_daily), T)
  sapply(CFG$idf_hours, function(h) P24 * (h / 24)^(1 / 3) / h)
}
obs_ok <- A$OBS$Rx1day[is.finite(A$OBS$Rx1day)]
idf_obs <- idf_from_ams(obs_ok)
dimnames(idf_obs) <- list(paste0("T", T), paste0(CFG$idf_hours, "h"))
idf_rows <- list(cbind(model = "OBS", window = "observed", T = T, as.data.frame(idf_obs)))
for (m in names(mods)) for (w in CFG$fut_windows) {
  f <- cf$CF[cf$model == m & cf$window == wlab(w)]
  idf_rows[[length(idf_rows) + 1]] <- cbind(model = m, window = wlab(w), T = T,
                                            as.data.frame(idf_obs * f))
}
idf_tab <- do.call(rbind, idf_rows)
write.csv(idf_tab, file.path(CFG$dirs$tables, "06_IDF_mm_per_hour.csv"), row.names = FALSE)

ddf <- do.call(rbind, lapply(names(A), function(n) do.call(rbind, lapply(
  CFG$idf_days, function(d) {
    x <- A[[n]][[paste0("Rx", d, "day")]]
    sel <- if (n == "OBS") TRUE else in_window(A[[n]]$year, CFG$baseline)
    x <- x[sel & is.finite(x)]
    data.frame(source = n, duration_days = d, T = T,
               depth_mm = sapply(T, function(t) gev_rl(gev_lmom(x), t)))
  }))))
write.csv(ddf, file.path(CFG$dirs$tables, "06_DDF_multiday_baseline.csv"), row.names = FALSE)

png(file.path(CFG$dirs$figs, "06_IDF_obs_vs_endcentury.png"), 1100, 850, res = 150)
last <- wlab(CFG$fut_windows[[length(CFG$fut_windows)]]); m1 <- names(mods)[1]
fut <- as.matrix(idf_tab[idf_tab$model == m1 & idf_tab$window == last, -(1:3)])
plot(NA, xlim = range(log(CFG$idf_hours)), ylim = range(c(idf_obs, fut)), log = "y",
     xaxt = "n", xlab = "Duration", ylab = "Intensity (mm/h)",
     main = sprintf("IDF: observed vs %s %s (dashed)", m1, last))
axis(1, log(CFG$idf_hours), c("15m", "30m", "1h", "2h", "3h", "6h", "12h", "24h"))
tp <- colorRampPalette(c("#9ecae1", "#08306b"))(length(T))
for (k in seq_along(T)) {
  lines(log(CFG$idf_hours), idf_obs[k, ], col = tp[k], lwd = 2)
  lines(log(CFG$idf_hours), fut[k, ], col = tp[k], lwd = 2, lty = 2)
}
legend("topright", paste(T, "yr"), col = tp, lwd = 2, bty = "n", cex = 0.8)
dev.off()
print(par_tab[par_tab$variable %in% c("Rx1day", "TXx"), ], digits = 3)
print(cf, digits = 3)
