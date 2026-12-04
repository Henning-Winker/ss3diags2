yr_range <- function(p, panel = 1) ggplot2::ggplot_build(p)$layout$panel_params[[panel]]$y.range

test_that("ss3plot_retro scales the y axes to the years shown", {
  data(retro.sma)
  rt <- ss3_retro(retro.sma)
  ssb <- ss3diags2:::.qval(rt[[1]], "SSB")
  p_all <- ss3plot_retro(rt, type = "SSB", xmin = min(as.numeric(names(ssb))))
  p_rec <- ss3plot_retro(rt, type = "SSB", xmin = 2005)
  expect_lt(yr_range(p_rec)[2], yr_range(p_all)[2])
  # the axis still covers the reference interval of the years shown
  expect_gte(yr_range(p_rec)[2], max(ssb[as.numeric(names(ssb)) >= 2005]))
})

test_that("ylim sets panel limits in ss3plot_trj, ss3plot_ensemble and ss3plot_retro", {
  data(ss3sma)
  stk <- ss3stk(ss3sma)
  p <- ss3plot_trj(stk, type = c("SSB", "B/Btgt"), ylim = list(`B/Btgt` = c(0, 0.5)))
  r <- yr_range(p, 2)
  expect_lt(r[2], 0.5 * 1.1); expect_gte(r[2], 0.5)
  p1 <- ss3plot_trj(stk, type = "B/Btgt", ylim = c(0.2, 0.8))
  expect_gte(yr_range(p1)[1], 0.2 - 0.05); expect_lt(yr_range(p1)[1], 0.2)
  # one side only
  p2 <- ss3plot_trj(stk, type = "B/Btgt", ylim = c(0, NA))
  expect_equal(yr_range(p2), yr_range(ss3plot_trj(stk, type = "B/Btgt")))
  her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))
  ens <- ss3_ensemble(her, iters = 50)
  pe <- ss3plot_ensemble(ens, start = 1990, type = "SSB", ylim = c(0, 1e6))
  expect_lt(yr_range(pe)[2], 1.1e6)
  data(retro.sma)
  pr <- ss3plot_retro(ss3_retro(retro.sma), type = c("SSB", "F"), xmin = 1990, ylim = list(F = c(0, 0.1)))
  expect_lt(yr_range(pr, 2)[2], 0.11)
})

test_that("bad ylim is refused", {
  data(ss3sma)
  stk <- ss3stk(ss3sma)
  expect_error(ss3plot_trj(stk, type = "SSB", ylim = list(B = c(0, 1))), "named by quantity")
  expect_error(ss3plot_trj(stk, type = "SSB", ylim = c(1, 0)), "below")
  expect_error(ss3plot_trj(stk, type = "SSB", ylim = 1), "c\\(lower, upper\\)")
})
