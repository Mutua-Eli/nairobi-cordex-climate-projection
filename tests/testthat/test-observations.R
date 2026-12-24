test_that("month validity applies both WMO limits", {
  y <- rep(2000, 60); m <- rep(1:2, each = 30)
  x <- rep(1, 60); x[1:5] <- NA; x[c(31, 33, 35, 37, 39)] <- NA
  v <- month_validity(y, m, x, max_missing = 10, max_consecutive = 4)
  expect_equal(v$valid, c(FALSE, TRUE))
  expect_equal(v$max_gap, c(5, 1))
})

test_that("longest run of usable years is found", {
  expect_equal(longest_run(c(1960:1965, 1970, 1980:1981)), c(start = 1960, end = 1965, length = 6))
  expect_equal(longest_run(integer(0))[["length"]], 0)
})

test_that("the JKIA record is read in mm and degC, without flagged values", {
  d <- qc_station(read_station(file.path(ROOT, "data/obs/KE000063740.csv")))
  expect_true(all(diff(d$date) == 1))
  expect_true(all(d$pr >= 0 & d$pr <= 300, na.rm = TRUE))
  expect_true(all(d$tmax >= d$tmin, na.rm = TRUE))
})

test_that("annual minimum of the moving average handles a dry spell", {
  x <- data.frame(year = rep(2001:2002, each = 365), month = 1, pr = 2)
  x$pr[100:129] <- 0
  r <- annual_moving_average_minimum(x, 30)
  expect_equal(r$am_min, c(0, 2))
})
