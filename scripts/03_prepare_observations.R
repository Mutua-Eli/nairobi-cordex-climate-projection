# Reads and quality-controls the JKIA observations and keeps the months and years that pass the WMO completeness rules
source("config.R")
R  <- CFG$obs_rules
P  <- CFG$obs_period
st <- CFG$stations
vars <- c("pr", "tmax", "tmin")

S <- lapply(names(st), function(k) {
  d <- qc_station(read_station(st[[k]]$file))
  cat(sprintf("%-10s %s to %s | GHCN Q-flagged values removed: %d | QC flags: %s\n", k,
              min(d$date), max(d$date), attr(d, "ghcn_qflag_removed"),
              paste(names(attr(d, "qc_flags")), attr(d, "qc_flags"), sep = "=", collapse = " ")))
  out <- data.frame(date = format(d$date), year = d$year, month = d$month,
                    day = as.integer(format(d$date, "%d")), doy = as.integer(format(d$date, "%j")),
                    pr = d$pr, tas = (d$tmax + d$tmin) / 2, tasmax = d$tmax, tasmin = d$tmin)
  write.csv(out, file.path(CFG$dirs$series, sprintf("OBS_%s.csv", k)), row.names = FALSE)
  fv <- attr(d, "flagged_values")
  if (nrow(fv)) write.csv(cbind(station = k, fv), file.path(CFG$dirs$tables,
                          sprintf("03_removed_temperature_outliers_%s.csv", k)), row.names = FALSE)
  d
})
names(S) <- names(st)

VT <- list(); scores <- list()
for (k in names(S)) for (v in vars) {
  d  <- S[[k]]
  mv <- validity_table(d, v, R, P); VT[[paste(k, v)]] <- mv
  uy <- usable_years(mv, v, R); lr <- longest_run(uy)
  inP <- in_window(d$year, P)
  rep_days <- sum(!is.na(d[[v]][inP]))
  scores[[length(scores) + 1]] <- data.frame(
    station = k, variable = v,
    first_data = suppressWarnings(min(d$year[!is.na(d[[v]])])),
    last_data  = suppressWarnings(max(d$year[!is.na(d[[v]])])),
    days_reported_in_period = rep_days,
    valid_months = sum(mv$valid),
    usable_years = length(uy),
    first_usable = if (length(uy)) min(uy) else NA,
    last_usable  = if (length(uy)) max(uy) else NA,
    longest_run_start = lr[["start"]], longest_run_end = lr[["end"]],
    longest_run_years = lr[["length"]],
    dry_day_share = if (v == "pr" && rep_days) mean(d$pr[inP] == 0, na.rm = TRUE) else NA,
    dry_day_share_usable_years = if (v == "pr" && length(uy))
      mean(d$pr[d$year %in% uy] == 0, na.rm = TRUE) else NA)
}
scores <- do.call(rbind, scores)
write.csv(scores, file.path(CFG$dirs$tables, "03_station_scores.csv"), row.names = FALSE)

ov <- list()
if (length(S) > 1) for (a in 1:(length(S) - 1)) for (b in (a + 1):length(S)) for (v in vars) {
  A <- S[[a]]; B <- S[[b]]
  m <- match(A$date, B$date); x <- A[[v]]; y <- B[[v]][m]
  ok <- is.finite(x) & is.finite(y)
  ov[[length(ov) + 1]] <- data.frame(station_a = names(S)[a], station_b = names(S)[b],
    variable = v, common_days = sum(ok),
    daily_corr = if (sum(ok) > 30) cor(x[ok], y[ok]) else NA,
    mean_a = mean(x[ok]), mean_b = mean(y[ok]),
    dry_share_a = if (v == "pr") mean(x[ok] == 0) else NA,
    dry_share_b = if (v == "pr") mean(y[ok] == 0) else NA)
}
if (length(ov)) write.csv(do.call(rbind, ov), file.path(CFG$dirs$tables, "03_station_overlap.csv"), row.names = FALSE)

top <- do.call(rbind, lapply(names(S), function(k) {
  d <- S[[k]]; o <- order(d$pr, decreasing = TRUE)[1:10]
  data.frame(station = k, date = format(d$date[o]), pr_mm = d$pr[o],
             ghcn_source_flag = d$pr_source[o],
             in_usable_year = d$year[o] %in% usable_years(VT[[paste(k, "pr")]], "pr", R))
}))
write.csv(top, file.path(CFG$dirs$tables, "03_largest_daily_rainfall_CHECK.csv"), row.names = FALSE)

pick <- sapply(vars, function(v) {
  f <- CFG$force_station[[v]]
  if (!is.null(f) && !is.na(f)) return(f)
  s <- scores[scores$variable == v, ]
  s <- s[order(-s$usable_years, -s$longest_run_years), ]
  s$station[1]
})
cat("\nChosen reference station per variable:",
    paste(names(pick), pick, sep = " -> ", collapse = ", "), "\n")

all_dates <- sort(unique(unlist(lapply(S, function(d) format(d$date[in_window(d$year, P)])))))
obs <- data.frame(date = all_dates)
obs$year  <- as.integer(substr(all_dates, 1, 4))
obs$month <- as.integer(substr(all_dates, 6, 7))
obs$day   <- as.integer(substr(all_dates, 9, 10))
obs$doy   <- as.integer(format(as.Date(all_dates), "%j"))
filled <- c(pr = 0, tmax = 0, tmin = 0)
for (v in vars) {
  d <- S[[pick[[v]]]]
  x <- d[[v]][match(obs$date, format(d$date))]
  do_fill <- (v == "pr" && CFG$fill_precip) || (v != "pr" && CFG$fill_temperature)
  if (do_fill) for (k in setdiff(names(S), pick[[v]])) {
    donor <- S[[k]][[v]][match(obs$date, format(S[[k]]$date))]
    na <- neighbour_adjustment(x, donor, obs$month, if (v == "pr") "ratio" else "additive")
    if (is.na(na$corr) || na$corr < CFG$fill_min_corr) {
      cat(sprintf("  no filling of %s from %s (daily corr %.2f < %.2f)\n", v, k, na$corr, CFG$fill_min_corr))
      next
    }
    est <- if (v == "pr") donor * na$adj[obs$month] else donor + na$adj[obs$month]
    gap <- is.na(x) & is.finite(est)
    x[gap] <- est[gap]; filled[[v]] <- filled[[v]] + sum(gap)
    cat(sprintf("  filled %d days of %s from %s (daily corr %.2f, monthly offsets %s)\n",
                sum(gap), v, k, na$corr, paste(round(na$adj, 1), collapse = " ")))
  }
  obs[[v]] <- x
}

sel <- list()
for (v in vars) {
  mv <- month_validity(obs$year, obs$month, obs[[v]],
                       var_rules(v, R)$max_missing, var_rules(v, R)$max_consecutive)
  bad <- paste(mv$year, mv$month)[!mv$valid]
  obs[[v]][paste(obs$year, obs$month) %in% bad] <- NA
  uy <- usable_years(mv, v, R); lr <- longest_run(uy)
  sel[[v]] <- data.frame(variable = v, station = pick[[v]], station_name = st[[pick[[v]]]]$name,
                         usable_years = length(uy),
                         first_usable = min(uy), last_usable = max(uy),
                         longest_run = sprintf("%d-%d", lr[["start"]], lr[["end"]]),
                         calib_start = min(uy), calib_end = max(uy),
                         filled_days = filled[[v]],
                         years = paste(uy, collapse = " "))
}
sel <- do.call(rbind, sel)
write.csv(sel, file.path(CFG$dirs$tables, "03_obs_selection.csv"), row.names = FALSE)

out <- data.frame(date = obs$date, year = obs$year, month = obs$month, day = obs$day,
                  doy = obs$doy, pr = obs$pr, tas = (obs$tmax + obs$tmin) / 2,
                  tasmax = obs$tmax, tasmin = obs$tmin)
write.csv(out, file.path(CFG$dirs$series, "OBS.csv"), row.names = FALSE)

yrs <- P[1]:max(sapply(S, function(d) max(d$year)))
png(file.path(CFG$dirs$figs, "03_station_coverage.png"), 1800, 120 + 110 * length(VT), res = 150)
par(mar = c(3, 11, 3, 6))
M <- t(sapply(VT, function(mv) {
  k <- tapply(mv$valid, mv$year, sum); z <- k[as.character(yrs)]; z[is.na(z)] <- 0; z
}))
pal <- colorRampPalette(c("#f7f7f7", "#c6dbef", "#4292c6", "#08306b"))(13)
image(yrs, seq_len(nrow(M)), t(M), col = pal, zlim = c(0, 12), yaxt = "n", xlab = "", ylab = "",
      main = "Valid months per year (WMO rules); boxed = chosen reference")
axis(2, seq_len(nrow(M)), rownames(M), las = 1, cex.axis = 0.8)
for (v in vars) {
  r <- which(rownames(M) == paste(pick[[v]], v))
  rect(min(yrs) - 0.5, r - 0.5, max(yrs) + 0.5, r + 0.5, border = "#d62728", lwd = 2)
}
abline(v = P + c(-0.5, 0.5), lty = 3)
legend(par("usr")[2], par("usr")[4], legend = c(0, 6, 12), fill = pal[c(1, 7, 13)],
       title = "months", bty = "n", xpd = TRUE, cex = 0.8)
dev.off()

png(file.path(CFG$dirs$figs, "03_station_comparison.png"), 1800, 1100, res = 150)
layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE)); par(mar = c(4, 4.5, 2.5, 1))
cols <- c("#1f77b4", "#d62728", "#2ca02c", "#9467bd")[seq_along(S)]
ann <- lapply(names(S), function(k) {
  mv <- VT[[paste(k, "pr")]]; uy <- usable_years(mv, "pr", R)
  a <- annual_agg(S[[k]], "pr", sum, min_frac = 1); a[a$year %in% uy, ]
})
plot(NA, xlim = range(yrs), ylim = range(c(0, unlist(lapply(ann, `[[`, "value")))) * c(1, 1.1),
     xlab = "", ylab = "mm", main = "Annual rainfall, complete years only")
for (i in seq_along(S)) if (nrow(ann[[i]])) points(ann[[i]]$year, ann[[i]]$value, col = cols[i], pch = 16, type = "b")
legend("topright", sprintf("%s (%d complete years)", names(S), sapply(ann, nrow)),
       col = cols, pch = 16, bty = "n")
cyc <- function(k, v, agg) {
  mm <- monthly_agg(S[[k]][S[[k]]$year %in% P[1]:P[2], ], v, agg, min_frac = 0)
  key <- paste(mm$year, mm$month); mv <- VT[[paste(k, v)]]
  ok <- key %in% paste(mv$year, mv$month)[mv$valid]
  tapply(mm$value[ok], factor(mm$month[ok], levels = 1:12), mean)
}
pr_c <- lapply(names(S), cyc, v = "pr", agg = sum)
plot(NA, xlim = c(1, 12), ylim = c(0, max(unlist(pr_c), na.rm = TRUE) * 1.15), xaxt = "n",
     xlab = "", ylab = "mm/month", main = "Rainfall annual cycle (valid months)")
axis(1, 1:12, month.abb, cex.axis = 0.8)
for (i in seq_along(S)) lines(1:12, pr_c[[i]], col = cols[i], lwd = 2, type = "b", pch = 16)
nvm <- sapply(names(S), function(k) sum(VT[[paste(k, "pr")]]$valid))
legend("topright", sprintf("%s (%d complete months)", names(S), nvm), col = cols, lwd = 2, bty = "n")
tx <- lapply(names(S), cyc, v = "tmax", agg = mean); tn <- lapply(names(S), cyc, v = "tmin", agg = mean)
plot(NA, xlim = c(1, 12), ylim = range(c(unlist(tx), unlist(tn)), na.rm = TRUE) + c(-1, 1),
     xaxt = "n", xlab = "", ylab = "degC", main = "Tmax (solid) and Tmin (dashed)")
axis(1, 1:12, month.abb, cex.axis = 0.8)
for (i in seq_along(S)) { lines(1:12, tx[[i]], col = cols[i], lwd = 2); lines(1:12, tn[[i]], col = cols[i], lwd = 2, lty = 2) }
legend("right", names(S), col = cols, lwd = 2, bty = "n")
dev.off()

print(scores[, c("station", "variable", "usable_years", "first_usable", "last_usable",
                 "longest_run_years", "dry_day_share")], digits = 3)
print(sel[, setdiff(names(sel), "years")])
