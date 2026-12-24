# Additional tables and figures used in the report
source("config.R")
set.seed(7)
tab <- CFG$dirs$tables; fig <- CFG$dirs$figs
mods <- lapply(names(CFG$models), function(m) read_model_series(m))
bc   <- lapply(names(CFG$models), function(m) read.csv(file.path(CFG$dirs$series, sprintf("%s_full_bc.csv", m))))
names(mods) <- names(bc) <- names(CFG$models)
obs <- read.csv(file.path(CFG$dirs$series, "OBS.csv"))
sel <- read.csv(file.path(tab, "03_obs_selection.csv"), stringsAsFactors = FALSE)
yrs_of <- function(v) as.integer(strsplit(sel$years[sel$variable == v], " ")[[1]])
yr_pr <- yrs_of("pr"); yr_tx <- yrs_of("tmax"); yr_tn <- yrs_of("tmin"); yr_t <- intersect(yr_tx, yr_tn)
mcol <- c(RCA4_MPI = "#1f77b4", REMO_MPI = "#d62728")
hist_w <- c(1951, 2005)

# The site map needs the model grid, which is only stored in the NetCDF files
f1 <- list.files(CFG$dirs$raw, pattern = "^pr_.*historical.*SMHI-RCA4.*\\.nc$", full.names = TRUE)
if (!length(f1)) {
  message("No NetCDF files in ", CFG$dirs$raw, ": skipping fig_R01_site_grid.png and R00_model_cell.txt")
} else {
  source("R/io_cordex.R")
  f1 <- f1[1]
  nc <- nc_open(f1); LAT <- ncvar_get(nc, "lat"); LON <- ncvar_get(nc, "lon")
  loc <- locate_cells(nc, CFG$site$lat, CFG$site$lon); nc_close(nc)
  png(file.path(fig, "fig_R01_site_grid.png"), 1400, 1100, res = 150)
  par(mar = c(4.5, 4.5, 3, 1))
  plot(LON, LAT, pch = 3, col = "grey40", xlab = "Longitude (deg E)", ylab = "Latitude (deg)",
       main = "AFR-44 grid-cell centres in the downloaded box", asp = 1)
  s <- 0.22
  rect(loc$cell_lon - s, loc$cell_lat - s, loc$cell_lon + s, loc$cell_lat + s, border = "#1f77b4", lwd = 2)
  points(loc$cell_lon, loc$cell_lat, pch = 15, col = "#1f77b4", cex = 1.3)
  points(CFG$site$lon, CFG$site$lat, pch = 17, col = "#d62728", cex = 1.8)
  points(36.8172, -1.2864, pch = 19, col = "black", cex = 1.1)
  text(CFG$site$lon - 0.05, CFG$site$lat - 0.12, "JKIA station", pos = 1, col = "#d62728", cex = 0.85)
  text(36.8172 - 0.05, -1.2864 + 0.05, "Nairobi centre", pos = 2, cex = 0.85)
  text(loc$cell_lon + 0.25, loc$cell_lat + 0.15, sprintf("cell used\n(%.2f, %.2f)", loc$cell_lat, loc$cell_lon),
       pos = 4, col = "#1f77b4", cex = 0.8)
  legend("bottomleft", c("grid-cell centre", "cell used (approx. outline)", "JKIA (WMO 63740)", "Nairobi centre"),
         pch = c(3, 15, 17, 19), col = c("grey40", "#1f77b4", "#d62728", "black"), bty = "n", cex = 0.8)
  dev.off()
  writeLines(sprintf("Model cell %.3f, %.3f; distance to JKIA %.1f km", loc$cell_lat, loc$cell_lon, loc$dist_km),
             file.path(tab, "R00_model_cell.txt"))
}

mcl <- function(df, v, yrs, f, frac) {
  mm <- monthly_agg(df[df$year %in% yrs, ], v, f, min_frac = frac)
  as.numeric(tapply(mm$value, factor(mm$month, levels = 1:12), mean, na.rm = TRUE))
}
o_pr <- mcl(obs, "pr", yr_pr, sum, 1); o_tx <- mcl(obs, "tasmax", yr_tx, mean, 0.6)
o_tn <- mcl(obs, "tasmin", yr_tn, mean, 0.6)
write.csv(data.frame(month = month.abb, pr_mm = o_pr, tmax = o_tx, tmin = o_tn),
          file.path(tab, "R02a_obs_monthly_climatology.csv"), row.names = FALSE)
png(file.path(fig, "fig_R02_obs_climograph.png"), 1500, 900, res = 150)
par(mar = c(4, 4.5, 3, 4.5))
b <- barplot(o_pr, names.arg = month.abb, col = "#9ecae1", border = NA, ylim = c(0, 180),
             ylab = "Rainfall (mm/month)",
             main = sprintf("JKIA observed climate (rain %d-%d, %d complete years; temperature %d-%d)",
                            min(yr_pr), max(yr_pr), length(yr_pr), min(yr_tx), max(yr_tn)))
par(new = TRUE)
plot(b, o_tx, type = "b", pch = 16, col = "#d62728", lwd = 2, ylim = c(5, 32), axes = FALSE,
     xlab = "", ylab = "", xlim = par("usr")[1:2], xaxs = "i")
lines(b, o_tn, type = "b", pch = 16, col = "#2166ac", lwd = 2)
axis(4); mtext("Temperature (degC)", side = 4, line = 3)
legend("topright", c("rainfall", "mean Tmax", "mean Tmin"), fill = c("#9ecae1", NA, NA),
       border = NA, col = c(NA, "#d62728", "#2166ac"), lwd = c(NA, 2, 2), pch = c(NA, 16, 16), bty = "n", cex = 0.85)
dev.off()

ann_pr <- function(df, frac = 0.9) annual_agg(df, "pr", sum, frac)
ann_t  <- function(df, v, is_obs = FALSE) if (is_obs) annual_t_anomaly_mean(df, v, CFG$obs_rules$min_valid_months_t) else annual_agg(df, v, mean)

png(file.path(fig, "fig_R03_historical_series.png"), 1800, 1200, res = 150)
par(mfrow = c(2, 1), mar = c(3, 4.5, 2.5, 1))
op <- ann_pr(obs, 1)
plot(NA, xlim = c(1951, 2020), ylim = c(0, 1600), xlab = "", ylab = "Annual rainfall (mm)",
     main = "Annual rainfall: model historical runs (to 2005), RCP8.5 (2006-2020) and JKIA complete years")
for (m in names(mods)) { a <- ann_pr(mods[[m]]); a <- a[a$year <= 2020, ]
  lines(a$year, a$value, col = mcol[m], lwd = 1.5) }
points(op$year, op$value, pch = 16, cex = 0.9); abline(v = 2005.5, lty = 3)
legend("topleft", c(names(mods), "JKIA observed"), col = c(mcol, "black"), lwd = c(1.5, 1.5, NA),
       pch = c(NA, NA, 16), bty = "n", horiz = TRUE, cex = 0.85)
otx <- ann_t(obs, "tasmax", TRUE); otn <- ann_t(obs, "tasmin", TRUE)
plot(NA, xlim = c(1951, 2020), ylim = c(10, 31), xlab = "", ylab = "degC",
     main = "Annual mean Tmax (upper lines) and Tmin (lower lines): models and JKIA")
for (m in names(mods)) for (v in c("tasmax", "tasmin")) {
  a <- ann_t(mods[[m]], v); a <- a[a$year <= 2020, ]; lines(a$year, a$value, col = mcol[m], lwd = 1.5) }
points(otx$year, otx$value, pch = 16, cex = 0.8); points(otn$year, otn$value, pch = 1, cex = 0.8)
abline(v = 2005.5, lty = 3)
legend("topleft", c(names(mods), "JKIA Tmax", "JKIA Tmin"), col = c(mcol, "black", "black"),
       lwd = c(1.5, 1.5, NA, NA), pch = c(NA, NA, 16, 1), bty = "n", horiz = TRUE, cex = 0.85)
dev.off()

hstat <- function(df, is_obs) {
  frac <- if (is_obs) 1 else 0.9
  d <- if (is_obs) df[df$year %in% yr_pr, ] else df[in_window(df$year, hist_w), ]
  a <- ann_pr(d, frac)$value
  seas <- function(mo) mean(annual_agg(d[d$month %in% mo, ], "pr", sum, frac)$value, na.rm = TRUE)
  wd <- annual_agg(transform(d, w = as.numeric(pr >= CFG$wet_day)), "w", sum, frac)$value
  data.frame(period = if (is_obs) sprintf("%d-%d (%d complete yrs)", min(yr_pr), max(yr_pr), length(yr_pr)) else "1951-2005",
             annual_pr_mean = mean(a, na.rm = TRUE), annual_pr_sd = sd(a, na.rm = TRUE),
             annual_pr_cv_pct = 100 * sd(a, na.rm = TRUE) / mean(a, na.rm = TRUE),
             annual_pr_min = min(a, na.rm = TRUE), annual_pr_max = max(a, na.rm = TRUE),
             MAM = seas(3:5), JJAS = seas(6:9), OND = seas(10:12), JF = seas(1:2),
             wet_days = mean(wd, na.rm = TRUE),
             tas = if (is_obs) clim_mean(df, "tas", yr_t) else clim_mean(d, "tas", unique(d$year)),
             tasmax = if (is_obs) clim_mean(df, "tasmax", yr_tx) else clim_mean(d, "tasmax", unique(d$year)),
             tasmin = if (is_obs) clim_mean(df, "tasmin", yr_tn) else clim_mean(d, "tasmin", unique(d$year)))
}
R01 <- rbind(cbind(source = "JKIA observed", hstat(obs, TRUE)),
             do.call(rbind, lapply(names(mods), function(m) cbind(source = m, hstat(mods[[m]], FALSE)))))
write.csv(R01, file.path(tab, "R01_historical_climatology.csv"), row.names = FALSE)

tr_row <- function(src, var, yrs, x) {
  r <- trend_summary(yrs, x, range(yrs))
  if (is.null(r)) return(NULL)
  cbind(source = src, variable = var, r)
}
seas_series <- function(df, mo, frac) annual_agg(df[df$month %in% mo, ], "pr", sum, frac)
R02 <- list()
add_tr <- function(var, getter, yrs) {
  for (src in c("JKIA", names(mods))) {
    df <- if (src == "JKIA") obs else mods[[src]]
    a <- getter(df, src == "JKIA"); a <- a[a$year %in% yrs, ]
    R02[[length(R02) + 1]] <<- tr_row(src, var, a$year, a$value)
  }
}
add_tr("annual rainfall (mm)", function(d, o) ann_pr(d, if (o) 1 else 0.9), yr_pr)
add_tr("MAM rainfall (mm)", function(d, o) seas_series(d, 3:5, if (o) 1 else 0.9), yr_pr)
add_tr("OND rainfall (mm)", function(d, o) seas_series(d, 10:12, if (o) 1 else 0.9), yr_pr)
add_tr("Rx1day (mm)", function(d, o) annual_agg(d, "pr", max, if (o) 1 else 0.9), yr_pr)
add_tr("mean Tmax (degC)", function(d, o) ann_t(d, "tasmax", o), yr_tx)
add_tr("mean Tmin (degC)", function(d, o) ann_t(d, "tasmin", o), yr_tn)
R02 <- do.call(rbind, R02)
write.csv(R02, file.path(tab, "R02_observed_period_trends.csv"), row.names = FALSE)

am <- lapply(c(OBS = "OBS", setNames(names(mods), names(mods))), function(n)
  read.csv(file.path(tab, sprintf("06_annual_maxima_%s.csv", n))))
R03 <- do.call(rbind, lapply(names(am), function(n) do.call(rbind, lapply(c("Rx1day", "Rx5day", "TXx", "TNn"), function(v)
  do.call(rbind, lapply(c(CFG$hist_windows, CFG$fut_windows), function(w) {
    r <- trend_summary(am[[n]]$year, am[[n]][[v]], w); if (is.null(r)) NULL else cbind(source = n, index = v, r) }))))))
write.csv(R03, file.path(tab, "R03_extreme_index_trends.csv"), row.names = FALSE)

R04 <- do.call(rbind, lapply(names(bc), function(m) do.call(rbind, lapply(c(list(CFG$baseline), CFG$fut_windows), function(w) {
  d <- bc[[m]][in_window(bc[[m]]$year, w), ]
  data.frame(model = m, window = wlab(w), annual_pr = mean(ann_pr(d)$value),
             MAM = mean(seas_series(d, 3:5, 0.9)$value), OND = mean(seas_series(d, 10:12, 0.9)$value),
             tas = mean(d$tas), tasmax = mean(d$tasmax), tasmin = mean(d$tasmin),
             Rx1day = mean(annual_agg(d, "pr", max)$value))
}))))
write.csv(R04, file.path(tab, "R04_bias_corrected_windows.csv"), row.names = FALSE)

T <- CFG$return_periods
R05 <- do.call(rbind, lapply(c("JKIA", paste0(names(mods), "_raw"), paste0(names(mods), "_QDM")), function(src) {
  df <- if (src == "JKIA") obs else if (grepl("_raw$", src)) mods[[sub("_raw$", "", src)]] else bc[[sub("_QDM$", "", src)]]
  a <- annual_agg(df, "pr", max, if (src == "JKIA") 1 else 0.9); x <- a$value[a$year %in% yr_pr]; x <- x[is.finite(x)]
  p <- gev_lmom(x); b <- gev_rl_boot(x, T, B = CFG$boot_B)
  data.frame(source = src, n = length(x), mean = mean(x), max = max(x),
             loc = p[["loc"]], scale = p[["scale"]], shape = p[["shape"]],
             T = b$T, rl = b$estimate, lower = b$lower, upper = b$upper)
}))
write.csv(R05, file.path(tab, "R05_rx1day_historical.csv"), row.names = FALSE)

hd <- function(d, yrs) { d <- d[d$year %in% yrs, ]; a <- annual_agg(transform(d, h = as.numeric(tasmax > 30)), "h", sum, 0.6)
  n <- annual_agg(transform(d, k = as.numeric(!is.na(tasmax))), "k", sum, 0)
  mean(a$value / n$value[match(a$year, n$year)] * 365.25, na.rm = TRUE) }
R06 <- rbind(data.frame(model = "JKIA observed", window = sprintf("%d-%d usable years", min(yr_tx), max(yr_tx)),
                        hot_days_per_year = hd(obs, yr_tx)),
             do.call(rbind, lapply(names(bc), function(m) do.call(rbind, lapply(c(list(CFG$baseline), CFG$fut_windows), function(w)
               data.frame(model = m, window = wlab(w), hot_days_per_year = hd(bc[[m]], w[1]:w[2])))))))
write.csv(R06, file.path(tab, "R06_hot_days_windows.csv"), row.names = FALSE)

obs_ext <- function(v, f, yrs) { a <- annual_agg(obs, v, function(z, na.rm) if (all(is.na(z))) NA else f(z, na.rm = TRUE), 0)
  a[a$year %in% yrs, ] }
o_txx <- obs_ext("tasmax", max, yr_tx); o_tnn <- obs_ext("tasmin", min, yr_tn)
am$OBS$TXx <- o_txx$value[match(am$OBS$year, o_txx$year)]
am$OBS$TNn <- o_tnn$value[match(am$OBS$year, o_tnn$year)]
R07 <- rbind(
  data.frame(source = "JKIA", period = sprintf("usable years %d-%d", min(yr_tx), max(yr_tn)),
             TXx_mean = mean(o_txx$value), TXx_max = max(o_txx$value),
             TNn_mean = mean(o_tnn$value), TNn_min = min(o_tnn$value)),
  do.call(rbind, lapply(names(mods), function(m) {
    a <- am[[m]]
    rbind(data.frame(source = m, period = "same years as JKIA",
                     TXx_mean = mean(a$TXx[a$year %in% yr_tx]), TXx_max = max(a$TXx[a$year %in% yr_tx]),
                     TNn_mean = mean(a$TNn[a$year %in% yr_tn]), TNn_min = min(a$TNn[a$year %in% yr_tn])))
  })))
write.csv(R07, file.path(tab, "R07_temperature_extremes_observed_period.csv"), row.names = FALSE)

png(file.path(fig, "fig_R04_temperature_extremes.png"), 1800, 1100, res = 150)
par(mfrow = c(2, 1), mar = c(3, 4.5, 2.5, 1))
for (v in c("TXx", "TNn")) {
  rng <- range(c(unlist(lapply(am, function(a) a[[v]]))), na.rm = TRUE)
  plot(NA, xlim = c(1951, 2100), ylim = rng, xlab = "", ylab = "degC",
       main = if (v == "TXx") "TXx: hottest day of the year (raw model output)" else "TNn: coldest night of the year (raw model output)")
  for (m in names(mods)) lines(am[[m]]$year, am[[m]][[v]], col = mcol[m], lwd = 1.2)
  o <- am$OBS; points(o$year, o[[v]], pch = 16, cex = 0.7)
  abline(v = 2005.5, lty = 3)
  legend("topleft", c(names(mods), "JKIA (usable years)"), col = c(mcol, "black"), lwd = c(1.2, 1.2, NA),
         pch = c(NA, NA, 16), bty = "n", horiz = TRUE, cex = 0.8)
}
dev.off()
cat("08 done\n")
