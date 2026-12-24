# Locates the daily model series: freshly extracted ones first, then the copies shipped in data/processed
has_netcdf <- function() length(list.files(CFG$dirs$raw, pattern = "\\.nc$", recursive = TRUE)) > 0

model_series_path <- function(model) {
  extracted <- file.path(CFG$dirs$series, sprintf("%s_full.csv", model))
  shipped   <- file.path(CFG$processed, sprintf("%s_full.csv.gz", model))
  if (file.exists(extracted)) return(extracted)
  if (file.exists(shipped)) return(shipped)
  stop("No daily series for ", model, ": run scripts/02_extract_cordex.R or restore ", shipped)
}

read_model_series <- function(model) read.csv(model_series_path(model))
