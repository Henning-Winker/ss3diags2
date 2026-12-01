test_that("dynamic B0: annual denominator and reference year", {
  data(ss3sma, package = "ss3diags2")
  db <- ss3sma$Dynamic_Bzero
  b0y <- function(y) db$SSB_nofishing[db$Yr == y & db$Era != "VIRG"]
  s1 <- ss3stk(ss3sma, dynB0 = "annual", btgt = 0.4)
  q <- ss3_flqs(s1, c("SSB", "B/Btgt", "B/B0"))
  ssb <- c(q$SSB[, "2015"])
  expect_equal(c(q$`B/B0`[, "2015"]), ssb/b0y(2015), tolerance = 1e-6)
  expect_equal(c(q$`B/Btgt`[, "2015"]), ssb/(0.4*b0y(2015)), tolerance = 1e-6)
  expect_equal(c(s1@refpts["B0"]), b0y(2015), tolerance = 1e-6)
  s2 <- ss3stk(ss3sma, dynB0 = 2000:2004, btgt = 0.4)
  B0 <- mean(sapply(2000:2004, b0y))
  expect_equal(c(s2@refpts["B0"]), B0, tolerance = 1e-6)
  expect_equal(c(s2@refpts["Btgt"]), 0.4*B0, tolerance = 1e-6)
  expect_equal(c(ss3_flqs(s2, "B/Btgt")[[1]][, "2015"]), ssb/(0.4*B0), tolerance = 1e-6)
  expect_match(attr(s2, "basis")$B, "B40\\[2000-2004\\]")
  expect_error(ss3stk(ss3sma, dynB0 = 1800), "not in Dynamic_Bzero")
  si <- ss3stk(ss3sma, output = "iters", iters = 50, dynB0 = "annual", btgt = 0.4)
  expect_equal(attr(si, "mle")[year == 2015]$stock, ssb/(0.4*b0y(2015)), tolerance = 1e-6)
  expect_true(!is.null(attr(si, "status")$depl))
})

test_that("ss3plot_dynb0 draws SSB with and without fishing", {
  data(ss3phk, package = "ss3diags2")
  expect_s3_class(ss3plot_dynb0(ss3phk), "ggplot")
  expect_s3_class(ss3plot_dynb0(ss3phk, ref = 1966:1975, btgt = 0.4, text = FALSE), "ggplot")
})
