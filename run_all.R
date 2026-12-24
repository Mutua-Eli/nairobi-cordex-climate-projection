# Runs the whole analysis in order. Call it from the repository root: Rscript run_all.R
if (!file.exists("config.R")) stop("Run this from the repository root: Rscript run_all.R")
source("config.R")

steps <- c("02_extract_cordex.R", "03_prepare_observations.R", "04_validate_and_biascorrect.R",
           "05_means_trends.R", "06_extremes_idf.R", "07_drought.R", "08_additional_outputs.R",
           "09_export_workbook.R")
if (!has_netcdf()) {
  message("No NetCDF files in ", CFG$dirs$raw, ": skipping step 02 and using the series in ", CFG$processed)
  steps <- setdiff(steps, "02_extract_cordex.R")
}

for (s in steps) {
  cat("\n==================", s, "==================\n")
  t0 <- Sys.time()
  source(file.path("scripts", s), echo = FALSE, local = new.env())
  cat(sprintf("-- %s finished in %.1f s\n", s, as.numeric(Sys.time() - t0, units = "secs")))
}
