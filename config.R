# Settings for the Nairobi CORDEX analysis: site, JKIA station, models, periods and thresholds
# Every script is run from the repository root. Two folders can be moved with environment variables:
#   CORDEX_RAW     NetCDF files     (default data/raw)
#   CORDEX_OUTPUT  generated output (default output)
out_dir <- Sys.getenv("CORDEX_OUTPUT", "output")

CFG <- list(
  site = list(name = "Nairobi - JKIA (WMO 63740)",
              lat = -1.3345, lon = 36.9173, elev_m = 1624),

  stations = list(
    JKIA = list(name = "Nairobi JKIA (WMO 63740, GHCN-Daily KE000063740)",
                file = "data/obs/KE000063740.csv",
                lat = -1.3345, lon = 36.9173, elev_m = 1624)
  ),
  obs_period = c(1951, 2020),
  obs_rules = list(pr_max_missing = 0, t_max_missing = 10, t_max_consecutive = 4,
                   min_valid_months_t = 10),
  force_station = list(pr = NA, tmax = NA, tmin = NA),
  fill_temperature = FALSE,
  fill_precip      = FALSE,
  fill_min_corr    = 0.8,

  domain = "AFR-44",
  models = list(
    RCA4_MPI = list(gcm = "MPI-M-MPI-ESM-LR", rcm = "SMHI-RCA4",        member = "r1i1p1"),
    REMO_MPI = list(gcm = "MPI-M-MPI-ESM-LR", rcm = "MPI-CSC-REMO2009", member = "r1i1p1")
  ),
  experiments = c("historical", "rcp85"),
  variables   = c("pr", "tas", "tasmax", "tasmin"),
  n_cells     = 1,

  dirs = list(raw = Sys.getenv("CORDEX_RAW", "data/raw"),
              series = file.path(out_dir, "series"),
              tables = file.path(out_dir, "tables"),
              figs = file.path(out_dir, "figures")),
  processed = "data/processed",

  baseline = c(1976, 2005),
  hist_windows = list(c(1951, 1980), c(1966, 1995), c(1976, 2005), c(1991, 2020)),
  fut_windows  = list(c(2020, 2050), c(2040, 2070), c(2060, 2090), c(2070, 2100)),

  wet_day        = 1.0,
  seasons        = list(MAM = 3:5, JJAS = 6:9, OND = 10:12, JF = 1:2),
  return_periods = c(2, 5, 10, 25, 50, 100),
  idf_days       = c(1, 2, 3, 5, 10),
  idf_hours      = c(0.25, 0.5, 1, 2, 3, 6, 12, 24),
  fixed_interval_factor = 1.13,
  mam_intervals  = c(30, 90, 180),
  mam_year_start = 1,
  spi_scales     = c(3, 12),
  boot_B         = 1000,
  lapse_rate     = 0.0065
)

for (d in CFG$dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
source("R/paths.R")
source("R/stats_tools.R")
source("R/moving_average_minimum.R")
source("R/obs_tools.R")
