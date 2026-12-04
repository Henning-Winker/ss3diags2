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

test_that("covariate effect recovers a known slope and corrects for shrinkage", {
  set.seed(3)
  n <- 50; z <- as.numeric(scale(arima.sim(list(ar = 0.4), n))); sR <- 0.6
  eps <- 0.3*z + rnorm(n, 0, 0.3)
  se <- rep(c(0.45, 0.25, 0.45), c(10, 30, 10)); lam <- 1 - se^2/sR^2
  s2 <- se^2/lam                                      # data error behind each penalised estimate
  est <- lam*(eps + rnorm(n, 0, sqrt(s2)))
  x <- data.frame(year = 1971:2020, component = "Recruitment deviation", value = est, se = se, type = "Main")
  env <- data.frame(year = 1971:2020, z = z)
  e0 <- ss3_coveffect(x, env, sigmaR = sR, shrink = FALSE, method = "draws", ndraws = 400)
  e1 <- ss3_coveffect(x, env, sigmaR = sR, method = "draws", ndraws = 400)
  em <- ss3_coveffect(x, env, sigmaR = sR)
  expect_s3_class(e1, "ss3coveffect")
  expect_gt(e1$pars[parameter == "beta", estimate], e0$naive[["beta"]])        # shrinkage undone
  expect_true(e1$pars[parameter == "beta", lci] < 0.3*sd(z)/sd(z) & e1$pars[parameter == "beta", uci] > 0.25)
  expect_lt(abs(em$pars[parameter == "beta", estimate] - e1$pars[parameter == "beta", estimate]), 0.1)
  expect_s3_class(ss3plot_coveffect(e1, truth = 0.3), "ggplot")
  expect_s3_class(ss3plot_coveffect(em, truth = 0.3), "ggplot")
  expect_true(em$pars[parameter == "beta", lci] < 0.3 & em$pars[parameter == "beta", uci] > 0.3)
})

test_that("STARS table and STARS bands in the components plot", {
  her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
  tv <- ss3_tvdevs(her)
  s1 <- ss3_stars(tv, years = c(1974, 2023), ndraws = 50, nsim = 50)
  s2 <- ss3_stars(tv, component = "Natural mortality", years = c(1974, 2023), nsim = 50)
  tb <- ss3_starstab(`Recruitment deviation` = s1, `Natural mortality` = s2)
  expect_equal(nrow(tb), 2)
  expect_equal(names(tb), c("series", "years", "shifts", "P.shift.pm1", "acf1", "P.null"))
  expect_true(is.na(tb$P.shift.pm1[2]))                        # no draws for M
  expect_equal(nrow(ss3_starstab(list(a = s1, b = s2))), 2)
  expect_true(is.na(ss3_stars(tv, nsim = 0, ndraws = 0)$null[["P.null"]]))
  p <- ss3plot_tvdevs(tv, years = c(1960, 2024), stars = TRUE)
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"), TRUE)))
  expect_equal(levels(p$data$component)[1], "Recruitment deviation")
})
