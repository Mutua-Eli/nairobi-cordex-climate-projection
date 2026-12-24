# Compares the models with JKIA (averaged values) and bias-corrects them with quantile delta mapping
source("config.R")
obs <- read.csv(file.path(CFG$dirs$series, "OBS.csv"))
mods <- lapply(names(CFG$models), function(m)
  read_model_series(m))
names(mods) <- names(CFG$models)
sel <- read.csv(file.path(CFG$dirs$tables, "03_obs_selection.csv"), stringsAsFactors = FALSE)
yrs_of <- function(v) as.integer(strsplit(sel$years[sel$variable == v], " ")[[1]])
yr_pr  <- yrs_of("pr")
yr_tx  <- yrs_of("tmax"); yr_tn <- yrs_of("tmin")
yr_t   <- intersect(yr_tx, yr_tn)
cal_pr <- c(sel$calib_start[sel$variable == "pr"], sel$calib_end[sel$variable == "pr"])
cal_t  <- range(yr_t)
cat(sprintf("Validation years: rainfall %d years (%d-%d, %s); temperature %d years (%d-%d)\n",
            length(yr_pr), min(yr_pr), max(yr_pr), sel$station[sel$variable == "pr"],
            length(yr_t), min(yr_t), max(yr_t)))

metrics <- function(df) {
  d <- df[df$year %in% yr_pr, ]
  ann  <- annual_agg(d, "pr", sum, min_frac = 1)$value
  amax <- annual_agg(d, "pr", max, min_frac = 1)$value
  seas <- function(mo) mean(annual_agg(d[d$month %in% mo, ], "pr", sum, min_frac = 1)$value, na.rm = TRUE)
  wet  <- d$pr[d$pr >= CFG$wet_day]
  data.frame(
    annual_pr_mean_mm = mean(ann, na.rm = TRUE),
    annual_pr_sd_mm   = sd(ann, na.rm = TRUE),
    MAM_pr_mm  = seas(3:5),
    OND_pr_mm  = seas(10:12),
    wet_day_freq = mean(d$pr >= CFG$wet_day, na.rm = TRUE),
    SDII_mm_per_wetday = mean(wet, na.rm = TRUE),
    pr_q95_wet = quantile(wet, 0.95, na.rm = TRUE, names = FALSE),
    pr_q99_wet = quantile(wet, 0.99, na.rm = TRUE, names = FALSE),
    Rx1day_mean = mean(amax, na.rm = TRUE),
    tas_mean    = clim_mean(df, "tas", yr_t),
    tasmax_mean = clim_mean(df, "tasmax", yr_tx),
    tasmin_mean = clim_mean(df, "tasmin", yr_tn),
    dtr_mean    = clim_mean(df, "tasmax", yr_t) - clim_mean(df, "tasmin", yr_t))
}
tab <- rbind(cbind(source = "OBS", metrics(obs)),
             do.call(rbind, lapply(names(mods), function(m) cbind(source = m, metrics(mods[[m]])))))
for (m in names(mods)) {
  b <- tab[tab$source == m, -1] - tab[tab$source == "OBS", -1]
  pct <- grepl("pr|wet|SDII|Rx1", names(b))
  b[pct] <- 100 * b[pct] / tab[tab$source == "OBS", -1][pct]
  tab <- rbind(tab, cbind(source = paste0(m, "_bias(%|degC)"), b))
}
write.csv(tab, file.path(CFG$dirs$tables, "04_validation_metrics.csv"), row.names = FALSE)

clim <- function(df) {
  mm <- monthly_agg(df[df$year %in% yr_pr, ], "pr", sum, min_frac = 1)
  tt <- monthly_agg(df[df$year %in% yr_t, ], "tas", mean, min_frac = 0.6)
  data.frame(month = 1:12,
             pr  = as.numeric(tapply(mm$value, factor(mm$month, levels = 1:12), mean, na.rm = TRUE)),
             tas = as.numeric(tapply(tt$value, factor(tt$month, levels = 1:12), mean, na.rm = TRUE)))
}
cl <- lapply(c(list(OBS = obs), mods), clim)
cl_tab <- do.call(cbind, lapply(names(cl), function(n)
  setNames(cl[[n]][, -1], paste0(n, "_", names(cl[[n]])[-1]))))
cl_tab <- cbind(month = 1:12, cl_tab)
write.csv(cl_tab, file.path(CFG$dirs$tables, "04_monthly_climatology.csv"), row.names = FALSE)

obs_lab <- sprintf("OBS %s", sel$station[sel$variable == "pr"])
png(file.path(CFG$dirs$figs, "04_annual_cycle.png"), 1600, 700, res = 150)
par(mfrow = c(1, 2), mar = c(4, 4.5, 2.5, 1))
cols <- c("black", "#1f77b4", "#d62728", "#2ca02c", "#9467bd")
yl <- range(sapply(cl, `[[`, "pr"), na.rm = TRUE)
plot(1:12, cl$OBS$pr, type = "n", ylim = c(0, yl[2] * 1.35), xaxt = "n", xlab = "",
     ylab = "Precipitation (mm/month)",
     main = sprintf("Rainfall, %d complete obs years (%d-%d)", length(yr_pr), min(yr_pr), max(yr_pr)))
axis(1, 1:12, month.abb)
for (k in seq_along(cl)) lines(1:12, cl[[k]]$pr, col = cols[k], lwd = 2, type = "b", pch = 16)
legend("top", c(obs_lab, names(mods)), col = cols[seq_along(cl)], lwd = 2, bty = "n", horiz = TRUE, cex = 0.8)
plot(1:12, cl$OBS$tas, type = "n", ylim = range(sapply(cl, `[[`, "tas"), na.rm = TRUE) + c(-1, 1),
     xaxt = "n", xlab = "", ylab = "Mean temperature (degC)",
     main = sprintf("Temperature, %d obs years (%d-%d)", length(yr_t), min(yr_t), max(yr_t)))
axis(1, 1:12, month.abb)
for (k in seq_along(cl)) lines(1:12, cl[[k]]$tas, col = cols[k], lwd = 2, type = "b", pch = 16)
dev.off()

png(file.path(CFG$dirs$figs, "04_qq_wetdays.png"), 900, 850, res = 150)
p <- seq(0.01, 0.995, by = 0.005)
qo <- quantile(obs$pr[obs$year %in% yr_pr & obs$pr >= CFG$wet_day], p, na.rm = TRUE)
plot(qo, qo, type = "l", lty = 2, xlab = sprintf("%s wet-day quantile (mm/day)", obs_lab),
     ylab = "Model wet-day quantile (mm/day)", main = "Q-Q: daily rainfall on wet days")
for (k in seq_along(mods)) {
  d <- mods[[k]]; qm <- quantile(d$pr[d$year %in% yr_pr & d$pr >= CFG$wet_day], p)
  points(qo, qm, col = cols[k + 1], pch = 16, cex = 0.6)
}
legend("topleft", names(mods), col = cols[seq_along(mods) + 1], pch = 16, bty = "n")
dev.off()

obs_all <- obs
obs$pr[!obs$year %in% yr_pr] <- NA
obs$tasmax[!obs$year %in% yr_tx] <- NA
obs$tasmin[!obs$year %in% yr_tn] <- NA
obs$tas[!obs$year %in% yr_t] <- NA
halves <- function(w) list(cal = c(w[1], floor(mean(w))), test = c(floor(mean(w)) + 1, w[2]))
hp <- halves(cal_pr); ht <- halves(cal_t)
ss <- do.call(rbind, lapply(names(mods), function(m) {
  d <- mods[[m]]
  bc <- d; bc$pr <- qdm_correct(obs, d, "pr", hp$cal, "ratio")
  bc$tas <- qdm_correct(obs, d, "tas", ht$cal, "additive")
  f <- function(x, wp, wt) {
    tp <- yr_pr[in_window(yr_pr, wp)]; tt <- yr_t[in_window(yr_t, wt)]
    c(pr  = mean(annual_agg(x[x$year %in% tp, ], "pr", sum, 1)$value, na.rm = TRUE),
      wet = mean(x$pr[x$year %in% tp] >= CFG$wet_day, na.rm = TRUE),
      rx1 = mean(annual_agg(x[x$year %in% tp, ], "pr", max, 1)$value, na.rm = TRUE),
      tas = clim_mean(x, "tas", tt))
  }
  do.call(rbind, lapply(c("calibration", "test"), function(per) {
    wp <- hp[[if (per == "test") "test" else "cal"]]; wt <- ht[[if (per == "test") "test" else "cal"]]
    rbind(data.frame(model = m, years = per, pr_years = wlab(wp), t_years = wlab(wt), version = "raw", t(f(d, wp, wt))),
          data.frame(model = m, years = per, pr_years = wlab(wp), t_years = wlab(wt), version = "QDM", t(f(bc, wp, wt))),
          data.frame(model = m, years = per, pr_years = wlab(wp), t_years = wlab(wt), version = "OBS", t(f(obs, wp, wt))))
  }))
}))
write.csv(ss, file.path(CFG$dirs$tables, "04_qdm_splitsample.csv"), row.names = FALSE)

for (m in names(mods)) {
  d <- mods[[m]]
  d$pr <- qdm_correct(obs, d, "pr", cal_pr, "ratio")
  for (v in c("tas", "tasmax", "tasmin")) d[[v]] <- qdm_correct(obs, d, v, cal_t, "additive")
  write.csv(d, file.path(CFG$dirs$series, sprintf("%s_full_bc.csv", m)), row.names = FALSE)
}

cat("\nElevation check: a model cell lower than the station (", CFG$site$elev_m,
    "m) should be warmer by about", CFG$lapse_rate * 1000, "degC per 1000 m.\n")
print(tab, digits = 3)
print(ss, digits = 3)
