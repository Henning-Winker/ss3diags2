# Process deviations, time-varying components, STARS and process diagnostics (trial; not in the user guide yet).
# Design: "Process-error evaluation, STARS and environmental covariates: design log for JABBA3 and ss3diags2" (Dec 2026).
# The STARS core follows JARA2 (R/stars.R): Rodionov (2004) as modified by Szuwalski (search resumes one regime length
# after a confirmed shift; no Huber weights). The screen statistics follow JARA2 (R/procdiag.R) and the
# autocorrelation checks of the JARA2 process-error report (effective n, Holm, AR(1) null).

utils::globalVariables(c("Yr", "Era", "Seas", "SpawnBio", "Bio_smry", "value", "component", "se", "type", "cohort",
                         "anom", "age", "wt", "iter", "d", "lag", "r", "neff", "p.adj", "variable", "regime",
                         "P.shift", "lci", "uci", "median", "lo", "hi", "start", "end", "Parm_StDev", "Value",
                         "Label", "fleet", "Sex", "base", "crit", "n", "m", "statistic", "SSB", "yield", "xmin",
                         "xmax", "ymin", "ymax", "B", "SP", "catch", "C", "EB", "note", "sex", "sig", "ptype"))

# STARS core (as JARA2 R/stars.R; keep in step with a shared JABBA3 core once that exists) ---------------------

#' First STARS shift after index `start` (0 = none); the new regime starts at i + L
#' @noRd
.stars_first <- function(x, L, sig, start = 1){
  n <- length(x)
  if(start > n - L) return(0)
  for(i in seq(start, n - L)){
    w <- x[i:(i + L - 1)]; mw <- mean(w); v <- stats::var(w)
    if(!is.finite(v) || v <= 0) next
    dd <- sig*sqrt(2*v/L); xi <- x[i + L]
    if(xi > mw + dd || xi < mw - dd){
      up <- xi > mw + dd; lev <- if(up) mw + dd else mw - dd
      cnt <- min(L - 1, n - (L + i - 1)); rsi <- 0; ok <- FALSE
      for(j in seq_len(cnt)){
        z <- x[i + L + j - 1]
        rsi <- rsi + (if(up) z - lev else lev - z)/(L*sqrt(v))
        if(rsi < 0 || !is.finite(rsi)) break
        if(j == cnt) ok <- TRUE
      }
      if(ok) return(i)
    }
  }
  0
}

#' All STARS shifts: start indices of the new regimes
#' @noRd
.stars_all <- function(x, L, sig){
  st <- integer(0); s <- .stars_first(x, L, sig, 1)
  while(s > 0){
    st <- c(st, s + L)
    nxt <- s + L                                            # resume one regime length after the shift
    if(nxt + 2*L - 1 > length(x)) break
    s <- .stars_first(x, L, sig, nxt)
  }
  st
}

#' Autocorrelation at lags 1..K
#' @noRd
.acfk <- function(e, K){ e <- e - mean(e); dd <- sum(e^2)
  vapply(seq_len(K), function(k) sum(e[-(1:k)]*e[seq_len(length(e) - k)])/dd, 0) }

#' Lag-1 autocorrelation
#' @noRd
.ac1 <- function(e) .acfk(e, 1)

#' Stationary AR(1) series with lag-1 autocorrelation rho and marginal SD s
#' @noRd
.ar1sim <- function(n, rho, s){
  rho <- max(min(rho, 0.98), -0.98)
  e <- stats::rnorm(n, 0, s*sqrt(1 - rho^2))
  x <- numeric(n); x[1] <- stats::rnorm(1, 0, s)
  for(t in seq_len(n)[-1]) x[t] <- rho*x[t - 1] + e[t]
  x
}

#' Effective number of observations for the correlation of two autocorrelated series (Pyper & Peterman 1998)
#' @noRd
.neff <- function(x, y){
  N <- length(x); K <- max(1, floor(N/5))
  min(N, max(3, N/(1 + 2*sum((N - seq_len(K))/N*.acfk(x, K)*.acfk(y, K)))))
}

# Annual SS3 time series ----------------------------------------------------------------------------------------

#' Annual SSB, summary biomass and dead catch (biomass) from ss3rep$timeseries
#'
#' SSB is summed over areas in its spawning season, summary biomass over areas in season 1, the dead catch over
#' seasons, areas and fleets. Years run from the start year to the end year + 1 (B(t + 1) of the last year).
#' @noRd
.ts_annual <- function(ss3rep){
  ts <- as.data.table(ss3rep$timeseries)
  ey <- .endyr(ss3rep)
  ts <- ts[Yr >= ss3rep$startyr & Yr <= ey + 1]
  dc <- grep("^dead\\(B\\)", names(ts), value = TRUE)
  ts[, catch := if(length(dc)) rowSums(.SD, na.rm = TRUE) else NA_real_, .SDcols = dc]
  ssb <- ts[is.finite(SpawnBio) & SpawnBio > 0, .(SSB = sum(SpawnBio)), by = .(Yr, Seas)][, .SD[1], by = Yr]
  eb <- ts[Seas == min(Seas), .(EB = sum(Bio_smry)), by = Yr]
  cc <- ts[, .(C = sum(catch)), by = Yr]
  out <- merge(merge(eb, ssb[, .(Yr, SSB)], by = "Yr", all = TRUE), cc, by = "Yr", all = TRUE)
  setnames(out, "Yr", "year")
  out[year > ey, C := NA_real_]
  out[]
}

#' Age at 50% maturity (first age with relative maturity x fecundity >= 0.5; sex 1, end-year biology)
#'
#' With empirical weight at age, maturity is taken as fecundity (fleet -2) / weight (fleet 0), averaged over years,
#' because SS3 then writes -1 for maturity in endgrowth.
#' @noRd
.amat <- function(ss3rep){
  w <- ss3rep$wtatage
  if(is.data.frame(w) && nrow(w) && all(c(-2, 0) %in% w$fleet)){
    w <- as.data.table(w); if("sex" %in% names(w)) w <- w[sex == min(sex)]
    ac <- intersect(as.character(0:200), names(w))
    f <- colMeans(as.matrix(w[fleet == -2, lapply(.SD, as.numeric), .SDcols = ac]), na.rm = TRUE)
    s <- colMeans(as.matrix(w[fleet == 0, lapply(.SD, as.numeric), .SDcols = ac]), na.rm = TRUE)
    mt <- f/s; mt <- mt/max(mt, na.rm = TRUE)
    return(as.integer(ac[which(mt >= 0.5)[1]]))
  }
  eg <- as.data.table(ss3rep$endgrowth)
  if(!nrow(eg)) return(NA_integer_)
  if("Sex" %in% names(eg)) eg <- eg[Sex == 1]
  a <- .col(eg, c("int_Age", "Age_Beg", "Age"))
  mt <- if(all(c("Len_Mat", "Age_Mat") %in% names(eg))) abs(eg$Len_Mat)*abs(eg$Age_Mat) else .col(eg, "Mat*Fecund")
  if(is.null(mt) || is.null(a) || diff(range(mt, na.rm = TRUE)) < 1e-8) return(NA_integer_)   # e.g. -1 everywhere
  mt <- mt/max(mt, na.rm = TRUE)
  as.integer(a[which(mt >= 0.5)[1]])
}

#' Time-varying parameters other than recruitment, by kind
#' @noRd
.tvparms <- function(ss3rep){
  lab <- ss3rep$parameters$Label
  tv <- lab[grepl("_(DEV|BLK|ENV)", lab) & !grepl("RecrDev", lab)]
  sel <- grepl("^(Size_|Age_|AgeSel|SzSel|Retain|Ret_|Disc)", tv)
  q <- grepl("^(Q_|LnQ)", tv)
  list(selectivity = tv[sel], catchability = tv[q], biology = tv[!sel & !q])
}

# Process deviations --------------------------------------------------------------------------------------------

#' Surplus-production anomalies of an SS3 assessment
#'
#' \code{d(t) = log B(t+1) - log(B(t) + SPeq(B(t)) - C(t))}, with B the SSB, C the dead catch (biomass) and SPeq the SS3
#' equilibrium surplus production at B(t), interpolated on \code{ss3_eqcurve()} (SPeq(0) = 0, SPeq = 0 above B0).
#' This is Eq. (1) of the process-error paper applied to SS3 output, so SS3 and JABBA3 deviations are on the same
#' footing. The SS3 equilibrium uses the benchmark-year biology and selectivity, so d(t) contains everything that
#' departs from it: recruitment, time-varying biology and selectivity. Time-varying selectivity is flagged
#' (attribute \code{flags}), not corrected. By default the deviation of the end year is left out: it needs SSB at
#' the start of the first forecast year, which SS3 computes with forecast-year biology (e.g. averaged weights).
#'
#' @param ss3rep SS3 report (\code{r4ss::SS_output()})
#' @param stk optional FLStockR with iterations from \code{ss3stk(ss3rep, output = "iters")}: deviations per MVLN draw
#' @param eq optional equilibrium curve (default \code{ss3_eqcurve(ss3rep)})
#' @param endyr keep the deviation of the end year (default FALSE)
#' @return data.table year, B, C, SP (realised surplus production), SPeq, d (and iter with \code{stk}); attributes
#'   B0, Bmsy, MSY, amat (age at 50\% maturity) and flags
#' @seealso \code{\link{ss3plot_procdev}()}, \code{\link{ss3_stars}()}, \code{\link{ss3_tvdevs}()}
#' @examples
#' her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
#' pd <- ss3_procdev(her)
#' attr(pd, "flags")
#' ss3plot_procdev(pd, her)
#' @export
ss3_procdev <- function(ss3rep, stk = NULL, eq = NULL, endyr = FALSE){
  if(identical(ss3rep$SpawnOutputUnits, "numbers"))
    stop("SSB is spawning output in numbers: catch and SSB are not on the same scale, so surplus-production ",
         "deviations cannot be computed (use ss3_tvdevs() for the recruitment deviations)", call. = FALSE)
  eq <- eq %||% ss3_eqcurve(ss3rep)
  b0 <- attr(eq, "B0"); if(!isTRUE(is.finite(b0))) b0 <- max(eq$SSB)
  cx <- c(0, eq$SSB); cy <- c(0, eq$yield); o <- order(cx); cx <- cx[o]; cy <- cy[o]
  speq <- function(b) ifelse(b >= b0, 0, stats::approx(cx, cy, xout = pmin(b, b0), rule = 2, ties = mean)$y)
  one <- function(B, C, yrs){
    n <- length(B); Bn <- c(B[-1], NA); den <- B + speq(B) - C
    data.table(year = yrs, B = B, C = C, SP = Bn - B + C, SPeq = speq(B),
               d = ifelse(den > 0, log(Bn) - log(pmax(den, 1e-12)), NA_real_))[seq_len(n - 1)]
  }
  if(is.null(stk)){
    ts <- .ts_annual(ss3rep)
    res <- one(ts$SSB, ts$C, ts$year)
  } else {
    Bq <- FLCore::ssb(stk); Cq <- FLCore::catch(stk)
    yrs <- as.numeric(dimnames(Bq)$year); yrs <- yrs[yrs <= .endyr(ss3rep) + 1]
    Bq <- Bq[, as.character(yrs)]; Cq <- Cq[, as.character(yrs)]
    nc <- dim(Cq)[6]
    res <- rbindlist(lapply(seq_len(dim(Bq)[6]), function(i)
      one(c(Bq@.Data[1, , 1, 1, 1, i]), c(Cq@.Data[1, , 1, 1, 1, min(i, nc)]), yrs)[, iter := i]))
  }
  if(!endyr) res <- res[year < .endyr(ss3rep)]
  tv <- .tvparms(ss3rep)
  flags <- c(time.varying.selectivity = length(tv$selectivity) > 0, time.varying.biology = length(tv$biology) > 0,
             wtatage = isTRUE(ss3rep$wtatage_switch), above.B0 = any(res$B > b0, na.rm = TRUE))
  structure(res, B0 = b0, Bmsy = attr(eq, "Bmsy"), MSY = attr(eq, "MSY"), amat = .amat(ss3rep), flags = flags,
            class = c("ss3procdev", class(res)))
}

# Time-varying components ---------------------------------------------------------------------------------------

#' Time-varying components of an SS3 assessment (no selectivity)
#'
#' One long table of the time-varying components that feed the surplus-production anomalies:
#' \itemize{
#'   \item recruitment deviations with their SEs (early and late deviations are shrunk towards 0 by the
#'     bias-adjustment ramp);
#'   \item natural mortality: log(M(y) / mean M) of the mean M over \code{ages} (\code{M_at_age}), where M varies
#'     over years;
#'   \item other time-varying biology parameters (growth, weight-length, maturity): their annual deviations or block
#'     offsets as estimated (\code{_DEV}, \code{_BLK}, \code{_ENV} labels);
#'   \item empirical weight at age (\code{ss3rep$wtatage}, fleet \code{wtfleet}): anomalies log(w(a,y)) minus the
#'     mean over years of log w(a), as a year effect (mean over ages, condition-like) and a cohort effect (mean along
#'     the diagonal, at the birth year, growth-like). The age x year anomalies are kept in attribute \code{wtanom}.
#' }
#' Selectivity is out of scope; its time-varying parameters are listed in attribute \code{tvsel}.
#'
#' @param ss3rep SS3 report (\code{r4ss::SS_output()})
#' @param wtfleet weight-at-age fleet (0 = population at the start of the year, -2 = fecundity, 1.. = fleets)
#' @param ages ages for the M and weight-at-age summaries (default: 1 to the age before the plus group)
#' @return data.table year, component, value, se, type; attributes wtanom, tvsel and sigmaR (input sigma R)
#' @seealso \code{\link{ss3plot_tvdevs}()}, \code{\link{ss3_stars}()}, \code{\link{ss3_procdev}()}
#' @examples
#' her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
#' tv <- ss3_tvdevs(her)
#' tv[, .N, by = component]
#' ss3plot_tvdevs(tv, years = c(1960, 2024))
#' @export
ss3_tvdevs <- function(ss3rep, wtfleet = 0, ages = NULL){
  ey <- .endyr(ss3rep); sy <- ss3rep$startyr
  out <- list()
  rp <- as.data.table(ss3rep$recruitpars)
  if(nrow(rp)){
    rp <- rp[Yr >= sy & Yr <= ey]
    out$rec <- rp[, .(year = Yr, component = "Recruitment deviation", value = Value, se = Parm_StDev,
                      type = sub("_RecrDev", "", type))]
  }
  ma <- as.data.table(ss3rep$M_at_age)
  if(nrow(ma)){
    ac <- intersect(as.character(0:200), names(ma))
    aa <- intersect(as.character(ages %||% as.numeric(ac)[-c(1, length(ac))]), ac)
    ma <- ma[Yr >= sy & Yr <= ey]
    mm <- suppressWarnings(as.matrix(ma[, lapply(.SD, as.numeric), .SDcols = aa]))
    mbar <- data.table(year = ma$Yr, m = rowMeans(mm, na.rm = TRUE))[, .(m = mean(m)), by = year]
    if(diff(range(mbar$m, na.rm = TRUE)) > 1e-6)
      out$M <- mbar[, .(year, component = "Natural mortality", value = log(m/mean(m, na.rm = TRUE)), se = NA_real_,
                        type = "log(M/mean)")]
  }
  tv <- .tvparms(ss3rep)
  bio <- tv$biology
  if(!is.null(out$M)) bio <- bio[!grepl("^NatM", bio)]          # already summarised by the M component
  if(length(bio)){
    p <- as.data.table(ss3rep$parameters)[Label %in% bio]
    p[, year := suppressWarnings(as.numeric(sub(".*_(\\d{4})$", "\\1", Label)))]
    p[, base := sub("_(DEV|BLK|ENV).*$", "", Label)]
    out$bio <- p[is.finite(year), .(year, component = base, value = Value, se = Parm_StDev,
                                    type = sub("^.*_((DEV|BLK|ENV)[A-Za-z0-9]*)_.*$", "\\1", Label))]
  }
  wtanom <- NULL
  w <- ss3rep$wtatage
  if(is.data.frame(w) && nrow(w)){
    w <- as.data.table(w)[fleet == wtfleet]
    if("sex" %in% names(w)) w <- w[sex == min(sex)]
    w[, year := abs(year)]
    w <- w[year >= sy & year <= ey]
    ac <- intersect(as.character(0:200), names(w))
    aa <- intersect(as.character(ages %||% as.numeric(ac)[-c(1, length(ac))]), ac)
    lw <- melt(w[, c("year", aa), with = FALSE], id.vars = "year", variable.name = "age", value.name = "wt")
    lw[, `:=`(age = as.numeric(as.character(age)), wt = as.numeric(wt))]
    lw <- lw[is.finite(wt) & wt > 0]
    lw[, anom := log(wt) - mean(log(wt)), by = age][, cohort := year - age]
    if(nrow(lw) && max(abs(lw$anom)) > 1e-6){
      out$wy <- lw[, .(value = mean(anom)), by = year][, .(year, component = "Weight-at-age (year effect)", value,
                                                         se = NA_real_, type = paste0("fleet ", wtfleet))]
      out$wc <- lw[, .(value = mean(anom), n = .N), by = cohort][n >= 3][
        , .(year = cohort, component = "Weight-at-age (cohort effect)", value, se = NA_real_, type = "by birth year")]
      wtanom <- lw[, .(year, age, cohort, anom)]
    }
  }
  res <- rbindlist(out, use.names = TRUE)
  sr <- ss3rep$sigma_R_in %||% NA_real_
  structure(res, wtanom = wtanom, tvsel = tv$selectivity, sigmaR = sr, class = c("ss3tvdevs", class(res)))
}

# Series helper -------------------------------------------------------------------------------------------------

#' A procdev / tvdevs object or data.frame(year, value) with optional iter and se columns, as a draws matrix and median series
#'
#' Without iterations but with SEs, draws come from independent normals (value, se): this ignores the correlation
#' of the estimates across years.
#' @noRd
.as_series <- function(x, component = NULL, ndraws = 500, years = NULL){
  x <- as.data.table(x)
  if("d" %in% names(x)) x[, value := d]
  if("component" %in% names(x)){
    cc <- unique(x$component)
    component <- component %||% cc[1]
    if(!component %in% cc) stop("component must be one of: ", paste(cc, collapse = ", "), call. = FALSE)
    comp <- component; x <- x[x$component == comp]
  }
  if(!is.null(years)) x <- x[year >= min(years) & year <= max(years)]
  x <- x[is.finite(value)]
  if("iter" %in% names(x) && length(unique(x$iter)) > 1){
    E <- as.matrix(dcast(x, iter ~ year, value.var = "value")[, -1])
    E <- E[, colSums(!is.finite(E)) == 0, drop = FALSE]
    yrs <- as.numeric(colnames(E)); med <- apply(E, 2, stats::median); src <- "MVLN draws"
  } else {
    setorder(x, year); yrs <- x$year; med <- x$value
    if("se" %in% names(x) && any(is.finite(x$se) & x$se > 0) && ndraws > 0){
      s <- ifelse(is.finite(x$se), x$se, 0)
      E <- matrix(stats::rnorm(ndraws*length(med), rep(med, each = ndraws), rep(s, each = ndraws)), ndraws)
      src <- "independent normal (estimate, SE)"
    } else { E <- NULL; src <- "none" }
  }
  list(year = yrs, med = med, E = E, component = component, src = src)
}

# STARS ---------------------------------------------------------------------------------------------------------

#' Regime shifts (STARS) in process deviations or time-varying components
#'
#' STARS (Rodionov 2004) in the version of Szuwalski (as in JARA2), run on the median series and on draws (MVLN draws
#' from \code{ss3_procdev(stk = )}, or independent normal draws from the SEs) to give P(shift) per year and within
#' +-1 year of each shift. Process deviations are autocorrelated even without regimes, so the number of shifts is
#' compared with \code{nsim} stationary AR(1) series with the lag-1 autocorrelation and SD of the median series:
#' \code{P.null} is the share of null series with at least as many shifts (at least one when none is found).
#'
#' @param x \code{ss3_procdev()} or \code{ss3_tvdevs()} object, or a data.frame with columns year and value (optional: iter, se)
#' @param component component of a \code{ss3_tvdevs()} object (default: the first)
#' @param years optional range of years to use (e.g. the main recruitment-deviation period)
#' @param L minimum regime length (years; at most a third of the series)
#' @param p significance level of the t-test (two-sided); ignored if \code{sig} is given
#' @param sig critical t value (default \code{qt(1 - p/2, 2L - 2)})
#' @param ndraws number of draws for P(shift) (0: none)
#' @param nsim number of AR(1) null series (0: none)
#' @param seed random seed
#' @return list of class \code{ss3stars}: shifts, regimes, series, null and settings
#' @seealso \code{\link{ss3plot_stars}()}, \code{\link{ss3_starstab}()}, \code{\link{ss3plot_tvdevs}()}
#' @examples
#' her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
#' tv <- ss3_tvdevs(her)
#' st <- ss3_stars(tv, component = "Recruitment deviation", years = c(1974, 2023), nsim = 200)
#' st
#' ss3plot_stars(st)
#' @export
ss3_stars <- function(x, component = NULL, years = NULL, L = 10, p = 0.1, sig = NULL, ndraws = 500, nsim = 500,
                      seed = 1){
  set.seed(seed)
  s <- .as_series(x, component, ndraws, years); yrs <- s$year; med <- s$med; n <- length(med)
  L <- max(3, min(L, floor(n/3)))
  if(is.null(sig)) sig <- stats::qt(1 - p/2, 2*L - 2)
  st <- .stars_all(med, L, sig)
  bnd <- c(1, st, n + 1)
  regimes <- rbindlist(lapply(seq_len(length(bnd) - 1), function(k){ w <- bnd[k]:(bnd[k + 1] - 1)
    data.table(regime = k, start = yrs[w[1]], end = yrs[max(w)], mean = mean(med[w]), sd = stats::sd(med[w])) }))
  ps <- rep(NA_real_, n)
  if(!is.null(s$E)){
    E <- s$E; j <- unique(round(seq(1, nrow(E), length.out = min(ndraws, nrow(E)))))
    cnt <- numeric(n)
    for(rr in j){ sr <- .stars_all(E[rr, ], L, sig); if(length(sr)) cnt[sr] <- cnt[sr] + 1 }
    ps <- cnt/length(j)
  }
  rho <- .ac1(med); sdv <- stats::sd(med)
  n0 <- if(nsim > 0) vapply(seq_len(nsim), function(i) length(.stars_all(.ar1sim(n, rho, sdv), L, sig)), 0) else NA_real_
  q <- if(!is.null(s$E)) apply(s$E, 2, stats::quantile, c(0.025, 0.975)) else matrix(NA_real_, 2, n)
  series <- data.table(year = yrs, median = med, lci = q[1, ], uci = q[2, ], P.shift = ps,
                       regime = findInterval(yrs, regimes$start))
  pm1 <- vapply(st, function(k) sum(ps[max(1, k - 1):min(n, k + 1)]), 0)
  shifts <- data.table(start = yrs[st], P.shift = ps[st], P.shift.pm1 = pmin(pm1, 1))
  null <- c(rho = rho, sd = sdv, n.shifts = length(st), median.null = stats::median(n0), P.any.null = mean(n0 > 0),
            P.null = mean(n0 >= max(1, length(st))))
  structure(list(shifts = shifts, regimes = regimes, series = series, null = null, L = L, sig = sig,
                 component = s$component, draws = s$src), class = "ss3stars")
}

#' @export
print.ss3stars <- function(x, ...){
  cat("STARS", if(!is.null(x$component)) paste0("(", x$component, ")"), "| L =", x$L, " t =", round(x$sig, 2),
      "| draws:", x$draws, "\n")
  if(nrow(x$shifts)) print(x$shifts, row.names = FALSE) else cat("no shift\n")
  cat(sprintf("AR(1) null (rho = %.2f): median %g shifts, %.0f%% of null series have >= 1; P(null >= %d) = %.2f\n",
              x$null[["rho"]], x$null[["median.null"]], 100*x$null[["P.any.null"]], max(1, x$null[["n.shifts"]]),
              x$null[["P.null"]]))
  invisible(x)
}

#' Table of STARS regime shifts for several series
#'
#' Summarises \code{\link{ss3_stars}()} results of several series (e.g. the surplus-production anomalies and the
#' time-varying components) in one table: the shift years (start of each new regime), their support across draws
#' (P(shift) within +-1 year; \code{NA} where there are no draws), the lag-1 autocorrelation of the series and the
#' share of AR(1) series with the same autocorrelation and SD that have at least as many shifts. A shift count that is
#' common under the AR(1) null is not evidence of a regime.
#'
#' @param ... named \code{ss3stars} objects, or one named list of them
#' @param digits rounding of the probabilities and autocorrelation
#' @return data.table: series, years, shifts, P.shift.pm1, acf1, P.null
#' @seealso \code{\link{ss3_stars}()}
#' @examples
#' her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
#' tv <- ss3_tvdevs(her)
#' ss3_starstab(`Recruitment deviation` = ss3_stars(tv, years = c(1974, 2023), nsim = 200),
#'              `Natural mortality` = ss3_stars(tv, component = "Natural mortality", years = c(1974, 2023), nsim = 200))
#' @export
ss3_starstab <- function(..., digits = 2){
  x <- list(...)
  if(length(x) == 1 && is.list(x[[1]]) && !inherits(x[[1]], "ss3stars")) x <- x[[1]]
  if(!all(vapply(x, inherits, TRUE, "ss3stars"))) stop("all arguments must be ss3_stars() objects", call. = FALSE)
  nm <- names(x); if(is.null(nm)) nm <- rep("", length(x))
  nm[!nzchar(nm)] <- vapply(x[!nzchar(nm)], function(s) s$component %||% "series", "")
  rbindlist(lapply(seq_along(x), function(i){ s <- x[[i]]
    pm <- s$shifts$P.shift.pm1
    data.table(series = nm[i], years = paste(range(s$series$year), collapse = "-"),
               shifts = if(nrow(s$shifts)) paste(s$shifts$start, collapse = ", ") else "none",
               P.shift.pm1 = if(!nrow(s$shifts)) "" else if(all(is.na(pm))) NA_character_ else
                 paste(round(pm, digits), collapse = ", "),
               acf1 = round(s$null[["rho"]], digits), P.null = round(s$null[["P.null"]], digits)) }))
}

# Process diagnostics -------------------------------------------------------------------------------------------

#' Screen of process deviations: endogenous or exogenous?
#'
#' The JARA2 screen statistics on the median series of \code{ss3_procdev()} (or a component of \code{ss3_tvdevs()}):
#' lag-1 autocorrelation before and after removing the STARS regime means; slope of d(t) on the centred log state
#' log B(t), minus the mean slope of a random walk of the same length (Dickey-Fuller bias), with the share of
#' random-walk slopes at or below the observed one; SD ratio of the last to the first regime; number of STARS shifts
#' against the AR(1) null. Covariates in \code{env} are scanned over lags 0..\code{maxlag} (a covariate at lag k is
#' paired with the deviation in year + k; for recruitment on an SSB basis expect the peak at age at maturity - 1): correlation, effective n (Pyper & Peterman 1998), p-value on the effective
#' n, naive p-value, and a Holm adjustment across the lags of each covariate. With \code{prewhiten}, both series are
#' replaced by their AR(1) residuals first. A screen, not a test.
#'
#' @param x \code{ss3_procdev()} or \code{ss3_tvdevs()} object, or data.frame(year, value)
#' @param component component of a \code{ss3_tvdevs()} object
#' @param years optional range of years to use
#' @param env optional data.frame(year, covariate1, ...)
#' @param maxlag largest lag scanned (default: age at 50\% maturity + 2 for a procdev object, else 5)
#' @param prewhiten replace both series by their AR(1) residuals before correlating
#' @param L,p passed to \code{ss3_stars()}
#' @param nsim number of random-walk and AR(1) null series
#' @param seed random seed
#' @return list of class \code{ss3procdiag}: summary, lagscan, stars, series
#' @keywords internal
#' @export
ss3_procdiag <- function(x, component = NULL, years = NULL, env = NULL, maxlag = NULL, prewhiten = FALSE, L = 10,
                         p = 0.1, nsim = 1000, seed = 1){
  st <- ss3_stars(x, component, years, L = L, p = p, ndraws = 0, nsim = nsim, seed = seed)
  yrs <- st$series$year; e <- st$series$median; reg <- st$series$regime; nr <- max(reg); n <- length(e)
  acf.raw <- .ac1(e)
  acf.reg <- if(nr > 1) .ac1(e - stats::ave(e, reg)) else acf.raw
  slp <- function(z, e) { z <- z - mean(z); sum(z*e)/sum(z^2) }
  slope.c <- P.slope <- NA_real_
  if(inherits(x, "ss3procdev") && !"iter" %in% names(x)){
    xs <- log(as.data.table(x)[match(yrs, year), B])
    null <- vapply(seq_len(nsim), function(i){ e0 <- stats::rnorm(n); x0 <- cumsum(c(0, e0))[seq_len(n)]; slp(x0, e0) }, 0)
    slope <- slp(xs, e); slope.c <- slope - mean(null); P.slope <- mean(null <= slope)
  }
  long <- which(tabulate(reg, nr) >= 3)                    # regimes of at least 3 years
  sdr <- if(length(long) > 1) stats::sd(e[reg == max(long)])/stats::sd(e[reg == min(long)]) else NA_real_
  summ <- data.table(statistic = c("acf1 (raw)", "acf1 (regime means removed)",
                                   "slope on lagged log state (DF-corrected)", "SD ratio last / first regime (>= 3 years)",
                                   "number of STARS shifts"),
                     value = c(acf.raw, acf.reg, slope.c, sdr, nrow(st$shifts)),
                     note = c("> 0: persistent", "drops to ~0: step changes explain the persistence",
                              if(is.finite(P.slope)) sprintf("< 0: compensation; share of random-walk slopes <= observed: %.2f", P.slope) else "only for ss3_procdev()",
                              "far from 1: change in variability",
                              sprintf("P(AR(1) null >= this many) = %.2f", st$null[["P.null"]])))
  lagscan <- NULL
  if(!is.null(env)){
    env <- as.data.frame(env)
    am <- attr(x, "amat")
    if(is.null(maxlag)) maxlag <- if(inherits(x, "ss3procdev") && isTRUE(is.finite(am))) am + 2 else 5
    pw <- function(z){ r1 <- .ac1(z); c(NA, z[-1] - r1*z[-length(z)]) }
    lagscan <- rbindlist(lapply(names(env)[-1], function(v) rbindlist(lapply(0:maxlag, function(k){
      z <- env[[v]][match(yrs - k, env[[1]])]; ok <- is.finite(z) & is.finite(e)
      if(sum(ok) < 8) return(NULL)
      a <- e[ok]; b <- z[ok]
      if(prewhiten){ a <- pw(a); b <- pw(b); k2 <- is.finite(a) & is.finite(b); a <- a[k2]; b <- b[k2] }
      rr <- stats::cor(a, b); ne <- .neff(a, b); N <- length(a)
      pf <- function(m) 2*stats::pt(-abs(rr*sqrt((m - 2)/(1 - rr^2))), m - 2)
      data.table(variable = v, lag = k, n = N, r = rr, neff = ne, p = pf(ne), p.naive = pf(N))
    }))))
    if(nrow(lagscan)) lagscan[, p.adj := stats::p.adjust(p, "holm"), by = variable]
  }
  structure(list(summary = summ, lagscan = lagscan, stars = st, series = st$series, prewhiten = prewhiten),
            class = "ss3procdiag")
}

#' @export
print.ss3procdiag <- function(x, ...){
  print(x$summary[, .(statistic, value = round(value, 3), note)], row.names = FALSE)
  if(!is.null(x$lagscan) && nrow(x$lagscan)){
    cat("\nCovariate lag scan, best lag per covariate (p on the effective n; Holm across lags):\n")
    print(x$lagscan[, .SD[which.max(abs(r))], by = variable][, .(variable, lag, r = round(r, 2), n,
          neff = round(neff, 1), p.naive = signif(p.naive, 2), p = signif(p, 2), p.adj = signif(p.adj, 2))],
          row.names = FALSE)
  }
  invisible(x)
}

# Decomposition -------------------------------------------------------------------------------------------------

#' Link the time-varying components to the surplus-production anomalies (descriptive)
#'
#' Regresses d(t) on the recruitment deviation at lag \code{rec.lag} (default: age at 50\% maturity - 1: d(t) spans
#' t to t + 1, so a cohort born in year c first enters SSB(t + 1) at t = c + amat - 1), the weight-at-age year effect in year t + 1 (SSB(t + 1) is weighed with it) and the M anomaly in year t.
#' The share of the variance of d(t) attributed to each component is Pratt's measure (standardised coefficient x
#' correlation), which sums to R^2. The components are estimated jointly and can be confounded.
#'
#' @param procdev \code{ss3_procdev()} object without iterations
#' @param tvdevs \code{ss3_tvdevs()} object
#' @param rec.lag lag of the recruitment deviations (years)
#' @param main.only use main-period recruitment deviations only (early and late ones are shrunk)
#' @return data.table component, lag, coef (standardised), r, share; attributes R2, n and years
#' @keywords internal
#' @export
ss3_procdecomp <- function(procdev, tvdevs, rec.lag = max(0, attr(procdev, "amat") - 1), main.only = TRUE){
  if(!isTRUE(is.finite(rec.lag))) stop("age at maturity unknown: give rec.lag", call. = FALSE)
  pd <- as.data.table(procdev)[is.finite(d), .(year, d)]
  tv <- as.data.table(tvdevs)
  get <- function(comp, shift, keep = NULL){
    z <- tv[component == comp]; if(!is.null(keep)) z <- z[type %in% keep]
    if(!nrow(z)) return(NULL)
    z[, .(year = year + shift, value)]
  }
  X <- list(`Recruitment deviation` = get("Recruitment deviation", rec.lag, if(main.only) "Main"),
            `Weight-at-age (year effect)` = get("Weight-at-age (year effect)", -1),
            `Natural mortality` = get("Natural mortality", 0))
  X <- X[!vapply(X, is.null, TRUE)]
  dd <- pd
  for(k in names(X)) dd <- merge(dd, setnames(copy(X[[k]]), "value", k), by = "year")
  dd <- dd[stats::complete.cases(dd)]
  if(nrow(dd) < 10) stop("fewer than 10 years with all components", call. = FALSE)
  Z <- scale(as.matrix(dd[, -(1:2)])); y <- as.numeric(scale(dd$d))
  fit <- stats::lm(y ~ Z)
  b <- stats::coef(fit)[-1]; rr <- as.numeric(stats::cor(Z, y))
  lags <- c(`Recruitment deviation` = rec.lag, `Weight-at-age (year effect)` = 1, `Natural mortality` = 0)[names(X)]
  res <- data.table(component = names(X), lag = lags, coef = b, r = rr, share = b*rr)
  structure(res, R2 = summary(fit)$r.squared, n = nrow(dd), years = range(dd$year))
}

# Plots ---------------------------------------------------------------------------------------------------------

#' Axis labels with k / M / B suffixes
#' @noRd
.lab_short <- function(x) vapply(x, function(v){
  if(!is.finite(v)) return(NA_character_); a <- abs(v)
  if(a >= 1e9) paste0(signif(v/1e9, 3), "B") else if(a >= 1e6) paste0(signif(v/1e6, 3), "M") else
    if(a >= 1e3) paste0(signif(v/1e3, 3), "k") else format(signif(v, 3))
}, "")

#' Plot surplus-production anomalies: realised SP against the SS3 equilibrium curve, and d(t) over time
#'
#' @param x \code{ss3_procdev()} object
#' @param ss3rep SS3 report, for the equilibrium curve
#' @return patchwork of two ggplots
#' @seealso \code{\link{ss3_procdev}()}
#' @examples
#' her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
#' ss3plot_procdev(ss3_procdev(her), her)
#' @export
ss3plot_procdev <- function(x, ss3rep){
  eq <- as.data.table(ss3_eqcurve(ss3rep))
  dt <- as.data.table(x)
  if("iter" %in% names(dt)) dt <- dt[, .(B = stats::median(B), SP = stats::median(SP),
                                          lo = stats::quantile(d, 0.025, na.rm = TRUE),
                                          hi = stats::quantile(d, 0.975, na.rm = TRUE), d = stats::median(d)), by = year]
  p1 <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    ggplot2::geom_line(data = eq, ggplot2::aes(SSB, yield), colour = "blue", linewidth = 0.9) +
    ggplot2::geom_path(data = dt, ggplot2::aes(B, SP), colour = "grey50", na.rm = TRUE) +
    ggplot2::geom_point(data = dt, ggplot2::aes(B, SP, colour = year), size = 1.4, na.rm = TRUE) +
    ggplot2::scale_colour_viridis_c(name = NULL) +
    ggplot2::scale_x_continuous(labels = .lab_short) + ggplot2::scale_y_continuous(labels = .lab_short) +
    ggplot2::labs(x = "SSB", y = "Surplus production", subtitle = "Realised SP (points), SS3 equilibrium (line)") +
    theme_ss3(legend.position = "right")
  p2 <- ggplot2::ggplot(dt, ggplot2::aes(year, d)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    (if("lo" %in% names(dt)) ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "grey85")) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 0.9) +
    ggplot2::labs(x = "Year", y = "d(t)", subtitle = "Surplus-production anomaly") + theme_ss3()
  patchwork::wrap_plots(p1, p2, ncol = 2)
}

#' Plot time-varying components, one panel each
#'
#' Plots the components of \code{\link{ss3_tvdevs}()}: recruitment deviations (with 95\% intervals, coloured by
#' period), the natural mortality anomaly, other time-varying biology and the weight-at-age year and cohort
#' effects. With \code{stars = TRUE}, the STARS regimes of each component (\code{\link{ss3_stars}()}) are added as
#' bands (regime mean +- SD); for the recruitment deviations they are computed over the main period only, because
#' early and late deviations are shrunk towards zero.
#'
#' @param x \code{ss3_tvdevs()} object
#' @param components components to show (default: all), in the order given
#' @param years range of years to show (default: all)
#' @param stars add STARS regime bands
#' @param L,p minimum regime length and significance level passed to \code{ss3_stars()}
#' @param ncol number of panel columns
#' @return ggplot
#' @seealso \code{\link{ss3_tvdevs}()}, \code{\link{ss3_stars}()}, \code{\link{ss3plot_stars}()}
#' @examples
#' her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
#' tv <- ss3_tvdevs(her)
#' ss3plot_tvdevs(tv, years = c(1960, 2024))
#' ss3plot_tvdevs(tv, components = c("Recruitment deviation", "Natural mortality"), years = c(1960, 2024),
#'                stars = TRUE)
#' @export
ss3plot_tvdevs <- function(x, components = NULL, years = NULL, stars = FALSE, L = 10, p = 0.1, ncol = 1){
  dt <- as.data.table(x)
  first <- c("Recruitment deviation", "Natural mortality", "Weight-at-age (year effect)", "Weight-at-age (cohort effect)")
  cc <- components %||% c(intersect(first, unique(dt$component)), setdiff(unique(dt$component), first))
  dt <- dt[component %in% cc]
  if(!is.null(years)) dt <- dt[year >= min(years) & year <= max(years)]
  dt[, component := factor(component, levels = cc)]
  dt[, ptype := ifelse(component == "Recruitment deviation", type, "estimate")]
  dt[, `:=`(lo = value - 1.96*se, hi = value + 1.96*se)]
  rtypes <- intersect(c("Early_InitAge", "Early", "Main", "Late", "ForeRecr"), unique(dt$ptype))
  cols <- c(Early_InitAge = "#E69F00", Early = "#D55E00", Main = "black", Late = "#0072B2", ForeRecr = "grey60",
            estimate = "black")
  p0 <- ggplot2::ggplot(dt, ggplot2::aes(year, value))
  if(stars){
    rg <- rbindlist(lapply(cc, function(k){
      yk <- if(k == "Recruitment deviation" && any(dt[component == k, type] == "Main"))
        range(dt[component == k & type == "Main", year]) else range(dt[component == k, year])
      if(sum(dt$component == k & dt$year >= yk[1] & dt$year <= yk[2]) < 6) return(NULL)
      st <- ss3_stars(x, component = k, years = yk, L = L, p = p, ndraws = 0, nsim = 0)
      st$regimes[, component := factor(k, levels = cc)]
    }))
    if(nrow(rg)){
      rg[, `:=`(xmin = start - 0.5, xmax = end + 0.5, ymin = mean - sd, ymax = mean + sd)]
      rg[!is.finite(sd), `:=`(ymin = mean, ymax = mean)]
      p0 <- p0 + ggplot2::geom_rect(data = rg, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                                    inherit.aes = FALSE, fill = "steelblue", alpha = 0.2) +
        ggplot2::geom_segment(data = rg, ggplot2::aes(x = xmin, xend = xmax, y = mean, yend = mean),
                              inherit.aes = FALSE, colour = "steelblue", linewidth = 0.9)
    }
  }
  p0 + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    ggplot2::geom_linerange(data = dt[is.finite(se) & se > 0], ggplot2::aes(ymin = lo, ymax = hi, colour = ptype),
                            alpha = 0.6) +
    ggplot2::geom_line(colour = "grey50") + ggplot2::geom_point(ggplot2::aes(colour = ptype), size = 1) +
    ggplot2::scale_colour_manual(values = cols, breaks = rtypes, name = NULL) +
    ggplot2::facet_wrap(~component, scales = "free_y", ncol = ncol) +
    ggplot2::labs(x = "Year", y = "Deviation / log anomaly",
                  caption = if(stars) sprintf("bands: STARS regimes (L = %d), mean +- SD", L)) + theme_ss3()
}

#' Plot STARS regimes (mean +- SD boxes) with P(shift) across draws
#'
#' @param x \code{ss3_stars()} object
#' @param ylab y-axis label
#' @return patchwork of two ggplots (one ggplot without draws)
#' @seealso \code{\link{ss3_stars}()}, \code{\link{ss3_starstab}()}
#' @examples
#' her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
#' pd <- ss3_procdev(her)
#' ss3plot_stars(ss3_stars(pd, years = c(1974, 2023), ndraws = 0, nsim = 200), ylab = "d(t)")
#' @export
ss3plot_stars <- function(x, ylab = NULL){
  s <- x$series; rg <- copy(x$regimes)
  rg[, `:=`(xmin = start - 0.5, xmax = end + 0.5, ymin = mean - sd, ymax = mean + sd)]
  p1 <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = rg, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                       fill = "steelblue", alpha = 0.2) +
    ggplot2::geom_segment(data = rg, ggplot2::aes(x = xmin, xend = xmax, y = mean, yend = mean),
                          colour = "steelblue", linewidth = 0.9) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    (if(any(is.finite(s$lci))) ggplot2::geom_ribbon(data = s, ggplot2::aes(year, ymin = lci, ymax = uci),
                                                    fill = "grey80", alpha = 0.6)) +
    ggplot2::geom_line(data = s, ggplot2::aes(year, median)) +
    ggplot2::geom_point(data = s, ggplot2::aes(year, median), size = 0.8) +
    ggplot2::labs(x = NULL, y = ylab %||% x$component %||% "value",
                  subtitle = sprintf("STARS (L = %d): regime mean +- SD | AR(1) null: rho = %.2f, P(null >= %d shifts) = %.2f",
                                     x$L, x$null[["rho"]], max(1, x$null[["n.shifts"]]), x$null[["P.null"]])) +
    theme_ss3()
  if(all(is.na(s$P.shift))) return(p1)
  p2 <- ggplot2::ggplot(s, ggplot2::aes(year, P.shift)) + ggplot2::geom_col(fill = "grey40", width = 0.8) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::labs(x = "Year", y = "P(shift)") + theme_ss3()
  patchwork::wrap_plots(p1, p2, ncol = 1, heights = c(3, 1))
}

#' Plot a covariate lag scan from ss3_procdiag()
#'
#' @param x \code{ss3_procdiag()} object with \code{env}
#' @param mark lag to mark (e.g. the age at maturity)
#' @return ggplot
#' @keywords internal
#' @export
ss3plot_lagscan <- function(x, mark = NULL){
  ls <- copy(x$lagscan)
  if(is.null(ls) || !nrow(ls)) stop("no covariate scan in x", call. = FALSE)
  ls[, crit := vapply(neff, function(ne){ tc <- stats::qt(0.975, ne - 2); tc/sqrt(ne - 2 + tc^2) }, 0)]
  ls[, sig := factor(ifelse(p.adj < 0.05, "Holm p < 0.05", "Holm p >= 0.05"), levels = c("Holm p >= 0.05", "Holm p < 0.05"))]
  ggplot2::ggplot(ls, ggplot2::aes(lag, r)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = -crit, ymax = crit), fill = "grey85") +
    (if(!is.null(mark)) ggplot2::geom_vline(xintercept = mark, linetype = 2, colour = "red")) +
    ggplot2::geom_line() + ggplot2::geom_point(ggplot2::aes(shape = sig), size = 2) +
    ggplot2::scale_shape_manual(values = c(`Holm p >= 0.05` = 1, `Holm p < 0.05` = 16), name = NULL, drop = FALSE) +
    ggplot2::facet_wrap(~variable) +
    ggplot2::labs(x = "Lag (years)", y = "Correlation", subtitle = "Grey band: 95% limits on the effective n") +
    theme_ss3()
}
