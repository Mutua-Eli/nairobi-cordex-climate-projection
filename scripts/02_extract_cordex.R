# Extracts the JKIA grid cell from the CORDEX NetCDF files and joins the historical and RCP8.5 series
source("config.R")
source("R/io_cordex.R")
s <- CFG$site
log_lines <- c()

for (mname in names(CFG$models)) {
  mod <- CFG$models[[mname]]
  per_exp <- list()
  for (exp in CFG$experiments) {
    vars <- list()
    for (v in CFG$variables) {
      ser <- read_point_series(CFG$dirs$raw, v, mod, exp, s$lat, s$lon,
                               CFG$n_cells, CFG$domain)
      loc <- attr(ser, "loc")
      log_lines <- c(log_lines, sprintf(
        "%s %s %-6s calendar=%s files=%d cell=(%.3f, %.3f) dist=%.1f km  %s..%s",
        mname, exp, v, attr(ser, "calendar"), length(attr(ser, "files")),
        loc$cell_lat, loc$cell_lon, loc$dist_km, ser$date[1], tail(ser$date, 1)))
      names(ser)[names(ser) == "value"] <- v
      vars[[v]] <- ser
    }
    df <- Reduce(function(a, b) merge(a, b[, c("date", names(b)[ncol(b)])],
                                      by = "date", all = TRUE), vars)
    df <- df[order(df$date), ]
    dpy <- table(df$year)
    if (length(unique(dpy[-c(1, length(dpy))])) > 2)
      warning(mname, " ", exp, ": irregular number of days per year - gaps?")
    bad_t <- sum(df$tasmax < df$tasmin, na.rm = TRUE)
    if (bad_t) warning(mname, " ", exp, ": ", bad_t, " days with tasmax < tasmin")
    if (any(df$pr < 0, na.rm = TRUE)) df$pr[df$pr < 0] <- 0
    write.csv(df, file.path(CFG$dirs$series, sprintf("%s_%s.csv", mname, exp)),
              row.names = FALSE)
    per_exp[[exp]] <- df
  }
  h <- per_exp[["historical"]]; f <- per_exp[["rcp85"]]
  full <- rbind(h, f[f$year > max(h$year), ])
  write.csv(full, file.path(CFG$dirs$series, sprintf("%s_full.csv", mname)),
            row.names = FALSE)
  log_lines <- c(log_lines, sprintf("%s full series: %d-%d, %d days, days/yr = %s",
                 mname, min(full$year), max(full$year), nrow(full),
                 paste(unique(table(full$year)), collapse = "/")))
}
writeLines(log_lines, file.path(CFG$dirs$tables, "02_extraction_log.txt"))
cat(log_lines, sep = "\n")
