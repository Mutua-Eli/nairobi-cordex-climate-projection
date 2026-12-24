# Window means, changes against 1976-2005 and trends for rainfall and temperature
source("config.R")
mods <- lapply(names(CFG$models), function(m)
  read_model_series(m))
names(mods) <- names(CFG$models)
obs <- read.csv(file.path(CFG$dirs$series, "OBS.csv"))
sel <- read.csv(file.path(CFG$dirs$tables, "03_obs_selection.csv"), stringsAsFactors = FALSE)
obs_lab <- sprintf("observed (%s)", paste(unique(sel$station), collapse = "/"))
all_windows <- c(CFG$hist_windows, CFG$fut_windows)

indicators <- function(df, is_obs = FALSE) {
  yrs <- sort(unique(df$year))
  base <- data.frame(year = yrs)
  add <- function(name, a) { base[[name]] <<- a$value[match(yrs, a$year)] }
  fr <- if (is_obs) 1 else 0.9
  add("pr_annual_mm", annual_agg(df, "pr", sum, fr))
  for (sn in names(CFG$seasons))
    add(paste0("pr_", sn, "_mm"), annual_agg(df[df$month %in% CFG$seasons[[sn]], ], "pr", sum, fr))
  add("wetdays", annual_agg(transform(df, wd = as.numeric(pr >= CFG$wet_day)), "wd", sum, fr))
  for (v in c("tas", "tasmax", "tasmin"))
    add(paste0(v, "_mean"), if (is_obs) annual_t_anomaly_mean(df, v, CFG$obs_rules$min_valid_months_t)
                            else annual_agg(df, v, mean))
  base
}
ind <- c(list(OBS = indicators(obs, is_obs = TRUE)), lapply(mods, indicators))
for (n in names(ind)) write.csv(ind[[n]], file.path(CFG$dirs$tables,
                                sprintf("05_annual_indicators_%s.csv", n)), row.names = FALSE)

vars <- setdiff(names(ind[[1]]), "year")
chg <- do.call(rbind, lapply(names(mods), function(m) {
  d <- ind[[m]]
  b <- colMeans(d[in_window(d$year, CFG$baseline), vars], na.rm = TRUE)
  do.call(rbind, lapply(all_windows, function(w) {
    v <- colMeans(d[in_window(d$year, w), vars], na.rm = TRUE)
    delta <- ifelse(grepl("^pr|wet", vars), 100 * (v - b) / b, v - b)
    data.frame(model = m, window = wlab(w), variable = vars, mean = v,
               baseline = b, change = delta,
               change_unit = ifelse(grepl("^pr|wet", vars), "%", "degC"))
  }))
}))
write.csv(chg, file.path(CFG$dirs$tables, "05_window_means_change.csv"), row.names = FALSE)

mclim <- do.call(rbind, lapply(names(mods), function(m) {
  mm <- monthly_agg(mods[[m]], "pr", sum)
  tt <- monthly_agg(mods[[m]], "tas", mean)
  do.call(rbind, lapply(all_windows, function(w) {
    s <- in_window(mm$year, w)
    data.frame(model = m, window = wlab(w), month = 1:12,
               pr_mm = tapply(mm$value[s], mm$month[s], mean),
               tas = tapply(tt$value[s], tt$month[s], mean))
  }))
}))
write.csv(mclim, file.path(CFG$dirs$tables, "05_monthly_climatology_windows.csv"), row.names = FALSE)

tr <- do.call(rbind, lapply(names(ind), function(n) {
  d <- ind[[n]]
  do.call(rbind, lapply(vars, function(v) do.call(rbind, lapply(all_windows, function(w) {
    r <- trend_summary(d$year, d[[v]], w)
    if (is.null(r)) NULL else cbind(source = n, variable = v, r)
  }))))
}))
write.csv(tr, file.path(CFG$dirs$tables, "05_trends_windows.csv"), row.names = FALSE)

plot_windows <- function(v, ylab, file) {
  png(file.path(CFG$dirs$figs, file), 1800, 550 * length(mods), res = 150)
  par(mfrow = c(length(mods), 1), mar = c(3, 4.5, 2.5, 1))
  wcol <- c("#92c5de", "#4393c3", "#2166ac", "#053061",
            "#f4a582", "#d6604d", "#b2182b", "#67001f")
  for (m in names(mods)) {
    d <- ind[[m]]
    yl <- range(c(d[[v]], ind$OBS[[v]]), na.rm = TRUE); dy <- diff(yl)
    plot(d$year, d[[v]], type = "l", col = "grey55", xlab = "", ylab = ylab,
         ylim = c(yl[1], yl[2] + 0.18 * dy),
         main = sprintf("%s: %s, linear trend per window (labels: Sen slope per decade, * = MK p < 0.05)", m, ylab))
    if (v %in% names(ind$OBS) && any(is.finite(ind$OBS[[v]]))) 
      lines(ind$OBS$year, ind$OBS[[v]], type = "o", pch = 16, cex = 0.7, col = "black", lwd = 1.5)  # dots keep isolated years visible
    for (k in seq_along(all_windows)) {
      w <- all_windows[[k]]; r <- tr[tr$source == m & tr$variable == v & tr$window == wlab(w), ]
      if (!nrow(r)) next
      x <- w[1]:w[2]
      lines(x, r$ols_intercept + r$ols_slope_per_decade / 10 * x, col = wcol[k], lwd = 3)
      text(mean(x), yl[2] + (if (k %% 2) 0.06 else 0.14) * dy,
           sprintf("%s: %+.2f%s", wlab(w), r$sen_slope_per_decade,
                   ifelse(r$mk_p < 0.05, "*", "")), col = wcol[k], cex = 0.65, font = 2)
    }
    abline(v = 2005.5, lty = 3)
    legend("bottomright", c("model", obs_lab), col = c("grey55", "black"), lwd = 1.5, pch = c(NA, 16),
           bty = "n", cex = 0.8, horiz = TRUE)
  }
  dev.off()
}
plot_windows("pr_annual_mm", "Annual precipitation (mm)", "05_annual_pr_window_trends.png")
plot_windows("tas_mean", "Annual mean temperature (degC)", "05_annual_tas_window_trends.png")

obs_cycle <- function(df, v, years, min_n = 5) {
  mm <- monthly_agg(df[df$year %in% years, ], v, sum, min_frac = 1)
  f  <- factor(mm$month, levels = 1:12)
  mu <- tapply(mm$value, f, mean, na.rm = TRUE)
  n  <- tapply(is.finite(mm$value), f, sum)
  mu[is.na(n) | n < min_n] <- NA
  as.numeric(mu)
}
yr_pr <- as.integer(strsplit(sel$years[sel$variable == "pr"], " ")[[1]])
ref_cyc <- obs_cycle(obs, "pr", yr_pr)
others <- setdiff(names(CFG$stations), sel$station[sel$variable == "pr"])
oth_cyc <- lapply(others, function(k) {
  d <- read.csv(file.path(CFG$dirs$series, sprintf("OBS_%s.csv", k)))
  obs_cycle(d, "pr", unique(d$year))
})
png(file.path(CFG$dirs$figs, "05_monthly_climatology_windows.png"), 1800, 900, res = 150)
par(mfrow = c(1, length(mods)), mar = c(4, 4.5, 2.5, 1))
wl <- unique(mclim$window); pal <- grDevices::hcl.colors(length(wl), "Dark 3")
ymax <- max(c(mclim$pr_mm, ref_cyc, unlist(oth_cyc)), na.rm = TRUE)
oth_lab <- vapply(seq_along(others), function(i) if (any(is.finite(oth_cyc[[i]])))
  sprintf("%s (months with >= 5 complete values)", others[i]) else
  sprintf("%s: too few complete months to plot", others[i]), character(1))
for (m in names(mods)) {
  d <- mclim[mclim$model == m, ]
  plot(1:12, d$pr_mm[d$window == wl[1]], type = "n", ylim = c(0, ymax * 1.6),
       xaxt = "n", xlab = "", ylab = "mm/month", main = m)
  axis(1, 1:12, month.abb, cex.axis = 0.75)
  for (k in seq_along(wl)) lines(1:12, d$pr_mm[d$window == wl[k]], col = pal[k], lwd = 2)
  lines(1:12, ref_cyc, col = "black", lwd = 3, lty = 2, type = "b", pch = 16)
  for (i in seq_along(oth_cyc)) lines(1:12, oth_cyc[[i]], col = "#D55E00", lwd = 2, lty = 3, type = "b", pch = 17)
  legend("topleft", legend = c(sprintf("observed %s, %d complete years %d-%d", sel$station[sel$variable == "pr"],
                              length(yr_pr), min(yr_pr), max(yr_pr)), oth_lab),
         col = c("black", rep("#D55E00", length(others))), lwd = c(3, rep(2, length(others))),
         lty = c(2, rep(3, length(others))), bty = "n", cex = 0.65)
  legend("topright", wl, col = pal, lwd = 2, bty = "n", cex = 0.6, ncol = 2, inset = c(0, 0.08))
}
dev.off()
print(head(chg[chg$variable %in% c("pr_annual_mm", "tas_mean"), ], 20), digits = 3)
