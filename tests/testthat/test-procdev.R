test_that("STARS core finds a clear step and none in a constant series", {
  set.seed(1)
  x <- c(rnorm(25, 0, 0.1), rnorm(25, 1, 0.1))
  st <- ss3_stars(data.frame(year = 1971:2020, value = x), L = 8, ndraws = 0, nsim = 50)
  expect_equal(st$shifts$start[1], 1996)                   # STARS can also confirm a shift in the last year
  expect_equal(st$regimes$mean[1], mean(x[1:25]))
  expect_length(ss3diags2:::.stars_all(rep(1, 40), 8, 1.7), 0)
})

test_that("surplus-production anomalies and time-varying components of the herring run", {
  her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
  pd <- ss3_procdev(her)
  expect_s3_class(pd, "ss3procdev")
  expect_equal(pd$SP[1:5], pd$B[2:6] - pd$B[1:5] + pd$C[1:5])
  expect_true(all(is.finite(pd$d)))
  expect_equal(attr(pd, "amat"), 2L)
  tv <- ss3_tvdevs(her)
  expect_true(all(c("Recruitment deviation", "Natural mortality", "Weight-at-age (year effect)") %in% tv$component))
  sm <- ss3_stars(tv, component = "Natural mortality", ndraws = 0, nsim = 10)
  expect_equal(sm$series$median, tv[component == "Natural mortality"][order(year), value])
  dg <- ss3_procdiag(pd, years = c(1974, 2023), env = data.frame(year = 1960:2024, z = rnorm(65)), nsim = 50)
  expect_s3_class(dg, "ss3procdiag")
  expect_equal(nrow(ss3_procdecomp(pd, tv)), 3)
})

test_that("SSB in numbers is refused", {
  e <- load_ss3("natl.sma")
  expect_error(ss3_procdev(e$ss3sma), "numbers")
  expect_true("Recruitment deviation" %in% ss3_tvdevs(e$ss3sma)$component)
})
