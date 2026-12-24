test_that("Mann-Kendall matches a hand-checked series", {
  r <- mk_test(1:10)
  expect_equal(r[["S"]], 45)
  expect_equal(r[["tau"]], 1)
  expect_equal(r[["varS"]], 10 * 9 * 25 / 18)
  expect_equal(mk_test(rep(3, 10))[["Z"]], 0)
  expect_equal(mk_test(10:1)[["p"]], mk_test(1:10)[["p"]])
})

test_that("Sen's slope resists an outlier and brackets the true slope", {
  t <- 1:30; x <- 2 + 0.5 * t; x[30] <- 500
  s <- sen_slope(t, x)
  expect_equal(s[["slope"]], 0.5)
  expect_true(s[["lower"]] <= 0.5 && s[["upper"]] >= 0.5)
})

test_that("both GEV estimators recover known parameters", {
  set.seed(1)
  u <- runif(20000); par <- c(loc = 50, scale = 15, shape = 0.1)
  x <- par[["loc"]] + par[["scale"]] / par[["shape"]] * ((-log(u))^(-par[["shape"]]) - 1)
  for (fit in list(gev_lmom(x), gev_mle(x))) {
    expect_equal(fit[["loc"]], 50, tolerance = 0.02)
    expect_equal(fit[["scale"]], 15, tolerance = 0.03)
    expect_equal(fit[["shape"]], 0.1, tolerance = 0.15)
  }
})

test_that("a return level is exceeded with probability 1/T", {
  par <- c(loc = 50, scale = 15, shape = 0.1)
  rl <- gev_rl(par, 100)
  p <- exp(-(1 + par[["shape"]] * (rl - par[["loc"]]) / par[["scale"]])^(-1 / par[["shape"]]))
  expect_equal(p, 0.99)
})

test_that("SPI and SPEI are standard normal over the baseline", {
  set.seed(2)
  year <- rep(1951:2050, each = 12); month <- rep(1:12, 100)
  p <- rgamma(1200, 2, 0.02)
  for (z in list(spi_index(year, month, p, 3, c(1951, 2050)),
                 spei_index(year, month, p - 80, 3, c(1951, 2050)))) {
    expect_equal(mean(z, na.rm = TRUE), 0, tolerance = 0.03)
    expect_equal(sd(z, na.rm = TRUE), 1, tolerance = 0.05)
    expect_equal(sum(is.na(z)), 2)
  }
})

test_that("Hargreaves PET is plausible at the equator", {
  pet <- pet_hargreaves(26, 14, 80, -1.33)
  expect_true(pet > 4 && pet < 6)
})

test_that("deficit runs are split and summed correctly", {
  r <- deficit_runs(rep(2000, 6), 1:6, c(-1, -2, 3, -4, NA, 5))
  expect_equal(r$duration_months, c(2, 1))
  expect_equal(r$severity_mm, c(3, 4))
})

test_that("quantile delta mapping removes a constant bias and keeps the change signal", {
  set.seed(3)
  mk <- function(shift) {
    d <- data.frame(year = rep(1961:2000, each = 360), month = rep(rep(1:12, each = 30), 40))
    d$tas <- 20 + rnorm(nrow(d)) + shift + ifelse(d$year > 1980, 2, 0); d
  }
  obs <- mk(0); mod <- mk(3)
  bc <- qdm_correct(obs, mod, "tas", c(1961, 1980), "additive", half_window = 5)
  early <- mod$year < 1975; late <- mod$year > 1986
  expect_equal(mean(bc[early]), mean(obs$tas[early]), tolerance = 0.005)
  expect_equal(mean(bc[late]) - mean(bc[early]), 2, tolerance = 0.05)
})
