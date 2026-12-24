# Compares freshly generated tables with the published ones in results/tables.
# Run after run_all.R, from the repository root: Rscript tests/check_results.R
source("config.R")
files <- list.files("results/tables", pattern = "\\.csv$")
bad <- 0
for (f in files) {
  path <- file.path(CFG$dirs$tables, f)
  if (!file.exists(path)) { cat("MISSING  ", f, "\n"); bad <- bad + 1; next }
  res <- all.equal(read.csv(file.path("results/tables", f)), read.csv(path), tolerance = 1e-6)
  if (!isTRUE(res)) { cat("DIFFERENT", f, "-", res[1], "\n"); bad <- bad + 1 }
}
cat(sprintf("%d of %d tables match the published results\n", length(files) - bad, length(files)))
if (bad) quit(status = 1)
