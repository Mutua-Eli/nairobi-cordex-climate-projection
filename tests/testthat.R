# Unit tests. Run from the repository root: Rscript tests/testthat.R
library(testthat)
ROOT <- normalizePath(".")
source("R/stats_tools.R"); source("R/moving_average_minimum.R"); source("R/obs_tools.R")
test_dir("tests/testthat", env = globalenv(), stop_on_failure = TRUE)
