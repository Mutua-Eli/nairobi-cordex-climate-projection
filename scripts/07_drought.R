# Meteorological drought: annual minimum of moving averages (MAM), monthly deficits, SPI and SPEI
source("config.R")
mods <- lapply(names(CFG$models), function(m)
  read_model_series(m))
names(mods) <- names(CFG$models)
windows <- c(CFG$hist_windows, CFG$fut_windows)

mamA <- do.call(rbind, lapply(names(mods), function(m) do.call(rbind, lapply(
  CFG$mam_intervals, function(k) {
    am <- annual_moving_average_minimum(mods[[m]], k, "pr", year_start_month = CFG$mam_year_start)
    do.call(rbind, lapply(windows, function(w) {
      x <- am$am_min[in_window(am$year, w)]
      data.frame(model = m, interval_days = k, window = wlab(w),
                 mean_mm_day = mean(x, na.rm = TRUE), median = median(x, na.rm = TRUE),
                 min = min(x, na.rm = TRUE), share_zero = mean(x < 0.05, na.rm = TRUE),
                 q10 = quantile(x, 0.1, na.rm = TRUE, names = FALSE))
    }))
  }))))
write.csv(mamA, file.path(CFG$dirs$tables, "07_MAM_annual_min_moving_avg.csv"), row.names = FALSE)

png(file.path(CFG$dirs$figs, "07_MAM_boxplots.png"), 1800, 600 * length(mods), res = 150)
par(mfrow = c(length(mods), length(CFG$mam_intervals)), mar = c(6, 4.5, 2.5, 1))
for (m in names(mods)) for (k in CFG$mam_intervals) {
  am <- annual_moving_average_minimum(mods[[m]], k, "pr", year_start_month = CFG$mam_year_start)
  lst <- lapply(windows, function(w) am$am_min[in_window(am$year, w)])
  boxplot(lst, names = sapply(windows, wlab), las = 2, cex.axis = 0.7,
          col = c(rep(adjustcolor("#4393c3", 0.75), length(CFG$hist_windows)), rep(adjustcolor("#d6604d", 0.75), length(CFG$fut_windows))),
          ylab = "mm/day", main = sprintf("%s: annual min of %d-day mean", m, k))
}
dev.off()

monthly_table <- function(df) {
  P  <- monthly_agg(df, "pr", sum)
  ylen <- max(table(df$year))
  df$pet <- pet_hargreaves(df$tasmax, df$tasmin, df$doy, CFG$site$lat,
                           year_length = ifelse(ylen <= 360, 360, 365))
  E <- monthly_agg(df, "pet", sum)
  data.frame(year = P$year, month = P$month, P = P$value, PET = E$value)
}
runs_all <- list(); defsum <- list(); idx_all <- list(); defmonth <- list()
for (m in names(mods)) {
  mt <- monthly_table(mods[[m]])
  base_mean <- tapply(mt$P[in_window(mt$year, CFG$baseline)],
                      mt$month[in_window(mt$year, CFG$baseline)], mean)
  mt$deficit <- as.numeric(mt$P - base_mean[mt$month])
  for (s in CFG$spi_scales) {
    mt[[paste0("SPI", s)]]  <- spi_index(mt$year, mt$month, mt$P, s, CFG$baseline)
    mt[[paste0("SPEI", s)]] <- spei_index(mt$year, mt$month, mt$P - mt$PET, s, CFG$baseline)
  }
  write.csv(mt, file.path(CFG$dirs$tables, sprintf("07_monthly_drought_indices_%s.csv", m)),
            row.names = FALSE)
  for (w in windows) {
    sel <- in_window(mt$year, w)
    r <- deficit_runs(mt$year[sel], mt$month[sel], mt$deficit[sel])
    ny <- diff(w) + 1
    defsum[[length(defsum) + 1]] <- data.frame(model = m, window = wlab(w),
      mean_annual_P = sum(mt$P[sel]) / ny,
      mean_annual_deficit_mm = -sum(pmin(mt$deficit[sel], 0)) / ny,
      events_per_decade = 10 * nrow(r) / ny,
      mean_duration_m = mean(r$duration_months), max_duration_m = max(r$duration_months),
      max_severity_mm = max(r$severity_mm),
      pct_SPI3_below_m1 = 100 * mean(mt$SPI3[sel] < -1, na.rm = TRUE),
      pct_SPI12_below_m1 = 100 * mean(mt$SPI12[sel] < -1, na.rm = TRUE),
      pct_SPEI3_below_m1 = 100 * mean(mt$SPEI3[sel] < -1, na.rm = TRUE),
      pct_SPEI12_below_m1 = 100 * mean(mt$SPEI12[sel] < -1, na.rm = TRUE),
      mean_annual_PET = sum(mt$PET[sel]) / ny)
    if (nrow(r)) runs_all[[length(runs_all) + 1]] <- cbind(model = m, window = wlab(w), r)
    defmonth[[length(defmonth) + 1]] <- data.frame(model = m, window = wlab(w), month = 1:12,
      mean_deficit_mm = tapply(mt$deficit[sel], mt$month[sel], mean))
  }
  idx_all[[m]] <- mt
}
write.csv(do.call(rbind, defsum), file.path(CFG$dirs$tables, "07_drought_summary_windows.csv"), row.names = FALSE)
write.csv(do.call(rbind, runs_all), file.path(CFG$dirs$tables, "07_deficit_runs.csv"), row.names = FALSE)
write.csv(do.call(rbind, defmonth), file.path(CFG$dirs$tables, "07_mean_deficit_by_month.csv"), row.names = FALSE)

png(file.path(CFG$dirs$figs, "07_SPI12_SPEI12.png"), 1800, 550 * length(mods), res = 150)
par(mfrow = c(length(mods), 1), mar = c(3, 4.5, 2.5, 1))
for (m in names(mods)) {
  mt <- idx_all[[m]]; t <- mt$year + (mt$month - 0.5) / 12
  plot(t, mt$SPI12, type = "h", col = ifelse(mt$SPI12 < 0, "#d6604d", "#4393c3"),
       ylim = c(-3.5, 3.5), xlab = "", ylab = "index",
       main = sprintf("%s: SPI-12 (bars) and SPEI-12 (line), baseline %s", m, wlab(CFG$baseline)))
  lines(t, mt$SPEI12, col = "black", lwd = 0.8)
  abline(h = c(-1, -1.5), lty = c(2, 3)); abline(v = 2005.5, lty = 3)
}
dev.off()
print(do.call(rbind, defsum), digits = 3)
