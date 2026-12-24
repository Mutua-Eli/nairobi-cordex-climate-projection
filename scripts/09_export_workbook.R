# Collects every CSV table in one Excel workbook, one sheet per table (needs the openxlsx package)
source("config.R")
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  message("Package openxlsx is not installed: skipping the Excel workbook")
} else {
  files  <- sort(list.files(CFG$dirs$tables, pattern = "\\.csv$", full.names = TRUE))
  sheets <- lapply(files, read.csv, check.names = FALSE)
  names(sheets) <- make.unique(substr(sub("\\.csv$", "", basename(files)), 1, 29))
  target <- file.path(out_dir, "Nairobi_CORDEX_results.xlsx")
  openxlsx::write.xlsx(sheets, target, overwrite = TRUE)
  cat("Wrote", length(sheets), "sheets to", target, "\n")
}
