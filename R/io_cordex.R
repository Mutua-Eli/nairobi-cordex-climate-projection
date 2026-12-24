# Functions to read CORDEX NetCDF files at a point, with calendar handling and unit conversion
suppressPackageStartupMessages({ library(ncdf4); library(PCICt) })

haversine_km <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 +
       cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  a[a > 1] <- 1
  2 * 6371 * asin(sqrt(a))
}

cf_to_pcict_cal <- function(cal) {
  cal <- tolower(cal)
  if (cal %in% c("360_day", "360")) return("360")
  if (cal %in% c("365_day", "noleap", "365")) return("365")
  if (cal %in% c("366_day", "all_leap")) stop("all_leap calendar is not supported by PCICt")
  if (cal == "proleptic_gregorian") return("proleptic_gregorian")
  "gregorian"
}

nc_dates <- function(nc) {
  tv  <- ncvar_get(nc, "time")
  u   <- ncatt_get(nc, "time", "units")$value
  ca  <- ncatt_get(nc, "time", "calendar")
  cal <- if (isTRUE(ca$hasatt)) ca$value else "standard"
  m   <- regmatches(u, regexec("^\\s*(\\w+)\\s+since\\s+(.+?)\\s*$", u))[[1]]
  if (length(m) != 3) stop("Cannot parse time units: ", u)
  mult <- switch(tolower(m[2]), days = 86400, day = 86400, hours = 3600,
                 hour = 3600, minutes = 60, seconds = 1,
                 stop("Unsupported time unit: ", m[2]))
  org  <- strsplit(substr(sub("T", " ", m[3]), 1, 19), " ")[[1]]
  ymd  <- as.integer(strsplit(org[1], "-")[[1]])
  hms  <- if (length(org) > 1) as.numeric(strsplit(org[2], ":")[[1]]) else 0
  sec0 <- sum(c(hms, 0, 0)[1:3] * c(3600, 60, 1))
  t0   <- as.PCICt(sprintf("%04d-%02d-%02d", ymd[1], ymd[2], ymd[3]),
                   cal = cf_to_pcict_cal(cal), format = "%Y-%m-%d")
  tt   <- t0 + sec0 + tv * mult
  list(date = format(tt, "%Y-%m-%d"),
       year = as.integer(format(tt, "%Y")),
       month = as.integer(format(tt, "%m")),
       day = as.integer(format(tt, "%d")),
       doy = as.integer(format(tt, "%j")),
       calendar = cal)
}

convert_units <- function(x, units, var) {
  u <- tolower(gsub("[[:space:]]", "", units))
  if (var == "pr") {
    if (u %in% c("kgm-2s-1", "kg/m2/s", "kgm**-2s**-1", "mm/s", "mms-1")) return(x * 86400)
    if (u %in% c("mm/day", "mmd-1", "mm", "mmday-1")) return(x)
  } else {
    if (u %in% c("k", "kelvin")) return(x - 273.15)
    if (u %in% c("degc", "c", "celsius", "degreesc")) return(x)
  }
  stop(sprintf("Unknown units '%s' for %s - check the file", units, var))
}

locate_cells <- function(nc, lat0, lon0, n_cells = 1) {
  lat <- ncvar_get(nc, "lat"); lon <- ncvar_get(nc, "lon")
  if (is.null(dim(lat)) || length(dim(lat)) == 1) {
    LON <- matrix(lon, length(lon), length(lat))
    LAT <- matrix(lat, length(lon), length(lat), byrow = TRUE)
  } else { LON <- lon; LAT <- lat }
  LON <- ifelse(LON > 180, LON - 360, LON)
  d   <- haversine_km(LAT, LON, lat0, lon0)
  ij  <- which(d == min(d), arr.ind = TRUE)[1, ]
  h   <- if (n_cells == 9) 1 else 0
  ii  <- max(1, ij[1] - h):min(nrow(d), ij[1] + h)
  jj  <- max(1, ij[2] - h):min(ncol(d), ij[2] + h)
  list(i = ii, j = jj, centre = ij, dist_km = d[ij[1], ij[2]],
       cell_lat = LAT[ij[1], ij[2]], cell_lon = LON[ij[1], ij[2]])
}

read_point_file <- function(path, var, lat0, lon0, n_cells = 1) {
  nc <- nc_open(path); on.exit(nc_close(nc))
  vinfo <- nc$var[[var]]
  if (is.null(vinfo)) stop(var, " not found in ", basename(path))
  if (vinfo$ndims != 3) stop("Expected (x, y, time) for ", var, " in ", basename(path))
  loc <- locate_cells(nc, lat0, lon0, n_cells)
  arr <- ncvar_get(nc, var, start = c(min(loc$i), min(loc$j), 1),
                   count = c(length(loc$i), length(loc$j), -1),
                   collapse_degen = FALSE)
  val <- apply(arr, 3, mean, na.rm = TRUE)
  tm  <- nc_dates(nc)
  data.frame(date = tm$date, year = tm$year, month = tm$month, day = tm$day,
             doy = tm$doy, value = convert_units(val, vinfo$units, var),
             stringsAsFactors = FALSE) -> out
  attr(out, "loc") <- loc; attr(out, "calendar") <- tm$calendar
  out
}

read_point_series <- function(dir, var, model, experiment, lat0, lon0, n_cells = 1,
                              domain = "AFR-44") {
  pat <- sprintf("^%s_%s_%s_%s_%s_%s_.*_day_.*\\.nc$", var, domain, model$gcm,
                 experiment, model$member, model$rcm)
  files <- sort(list.files(dir, pattern = pat, full.names = TRUE, recursive = TRUE))
  if (!length(files)) stop("No files match ", pat, " in ", dir)
  parts <- lapply(files, read_point_file, var = var, lat0 = lat0, lon0 = lon0,
                  n_cells = n_cells)
  out <- do.call(rbind, parts)
  out <- out[!duplicated(out$date), ]
  out <- out[order(out$date), ]
  attr(out, "loc") <- attr(parts[[1]], "loc")
  attr(out, "calendar") <- attr(parts[[1]], "calendar")
  attr(out, "files") <- basename(files)
  out
}
