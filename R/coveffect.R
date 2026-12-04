# Covariate effects on SS3 deviations with estimation error (errors in variables). Trial; not in the user guide yet.

utils::globalVariables(c("value", "se", "z", "lambda", "fit", "lo", "hi", "AICc", "dAICc", "lag", "model", "naive",
                         "zz", "component", "year"))

#' Negative log-likelihood of the errors-in-variables covariate model
#'
#' y = lambda * (b0 + b * z + u + eta), u stationary AR(1) (rho, sigma.u), eta ~ N(0, s^2) with s^2 = se^2 / lambda
#' (the data error behind a penalised estimate whose posterior SE is se); so Cov(y) = L (sigma.u^2 R) L + diag(lambda se^2).
#' With lambda = 1 this is a GLS regression with AR(1) errors and known heteroscedastic observation error.
#' @noRd
.eiv_nll <- function(theta, y, z, lambda, se, cov = TRUE, rho = TRUE){
  n <- length(y)
  b0 <- theta[1]; b <- if(cov) theta[2] else 0
  k <- 1 + cov
  su <- exp(theta[k + 1]); r <- if(rho) tanh(theta[k + 2]) else 0
  R <- r^abs(outer(seq_len(n), seq_len(n), "-"))
  S <- (lambda %o% lambda)*su^2*R + diag(lambda*se^2, n)
  U <- tryCatch(chol(S), error = function(e) NULL)
  if(is.null(U)) return(1e10)
  res <- y - lambda*(b0 + b*z)
  w <- backsolve(U, res, transpose = TRUE)
  0.5*sum(w^2) + sum(log(diag(U))) + 0.5*n*log(2*pi)
}

#' Fit the errors-in-variables model by maximum likelihood
#' @noRd
.eiv_fit <- function(y, z, lambda, se, cov = TRUE, rho = TRUE){
  ols <- stats::lm(y ~ z)
  th0 <- c(mean(y), if(cov) unname(stats::coef(ols)[2]), log(max(stats::sd(y), 0.05)), if(rho) 0)
  o <- stats::optim(th0, .eiv_nll, y = y, z = z, lambda = lambda, se = se, cov = cov, rho = rho, method = "BFGS",
                    hessian = TRUE, control = list(maxit = 500))
  V <- tryCatch(solve(o$hessian), error = function(e) matrix(NA_real_, length(o$par), length(o$par)))
  k <- length(o$par); n <- length(y)
  list(par = o$par, V = V, nll = o$value, k = k, n = n, AICc = 2*o$value + 2*k + 2*k*(k + 1)/max(1, n - k - 1),
       conv = o$convergence)
}

#' Covariate effect on SS3 deviations, with estimation error and shrinkage (errors in variables)
#'
#' Fits a covariate effect on recruitment deviations (or on surplus-production anomalies) while accounting for their
#' estimation error. SS3 recruitment deviations are penalised estimates: where the data are weak they are shrunk
#' towards 0 by about lambda = 1 - SE^2 / sigmaR^2 (the quantity behind the bias-adjustment ramp; Methot & Taylor
#' 2011). A naive regression of the estimates on a covariate therefore estimates about lambda x beta, an attenuated
#' effect. The model here is
#' \deqn{\hat\epsilon_t = \lambda_t (\beta_0 + \beta z_{t-\ell} + u_t + \eta_t)}
#' with u a stationary AR(1) process (the part of the deviations not explained by the covariate; rho and sigma.u
#' estimated) and eta the data error behind each estimate, with variance SE^2 / lambda (so the estimate has
#' posterior SD SE). Without shrinkage (\code{shrink = FALSE}, or for \code{ss3_procdev()} anomalies, whose SEs come
#' from the MVLN draws) lambda = 1 and the model is a regression with AR(1) errors and known observation error. The
#' covariate is standardised over the years used, so beta is per SD of the covariate. Fitted by maximum likelihood
#' (\code{optim}); intervals from the Hessian. The model without the covariate is fitted for comparison (AICc).
#'
#' Error in the covariate itself (a noisy index, or a proxy for the conditions the fish experience) is not modelled:
#' it attenuates beta further (regression dilution), so beta is then a lower bound.
#'
#' @param x \code{ss3_tvdevs()} object, \code{ss3_procdev()} object, or a data.frame with columns year and value (optional: se, iter)
#' @param env data.frame(year, covariate1, ...)
#' @param var covariate name (default: the first covariate in \code{env})
#' @param lag lag(s) in years; the covariate in year y is paired with the deviation in year y + lag. With several
#'   lags, each is fitted and the best is returned (lowest AICc, or largest |median beta| / SD for draws); a
#'   data-selected lag overstates the effect
#' @param component component of a \code{ss3_tvdevs()} object (default "Recruitment deviation")
#' @param years range of years (default: main-period recruitment deviations, else all)
#' @param sigmaR sigma R used for the shrinkage (default: attribute \code{sigmaR} of a tvdevs object)
#' @param shrink correct for SS3 shrinkage (recruitment deviations only)
#' @param rho estimate the AR(1) autocorrelation of u (else independent)
#' @param minlambda years with lambda below this are left out (deviations shrunk almost to 0 carry no information)
#' @param method \code{"ml"} (default): the errors-in-variables likelihood above, a regression of the SS3 estimates
#'   on the covariate in which each year's SE and shrinkage are known from the SS3 output; only the intercept, beta,
#'   sigma.u and rho are estimated. \code{"draws"}: the deviations are drawn from their SS3 estimates and SEs (or taken
#'   from MVLN iterations), divided by lambda, and regressed on the covariate draw by draw (OLS), each slope drawn from
#'   its sampling distribution with the SE inflated by the effective n (Pyper & Peterman 1998). In simulations the
#'   draws are unbiased but conservative (intervals about twice as wide as needed, low power), because poorly informed
#'   years divided by a small lambda are very noisy and the estimation error is counted twice.
#' @param ndraws number of draws for \code{method = "draws"}
#' @param seed random seed
#' @return list of class \code{ss3coveffect}: pars (estimates and 95\% intervals), naive (OLS slope on the
#'   estimates), lagtab (by lag), data, curve and settings; with \code{"draws"} also draws of beta and P(beta > 0),
#'   with \code{"ml"} also aic (models with and without the covariate; the lag with the lowest AICc is returned)
#' @keywords internal
#' @export
ss3_coveffect <- function(x, env, var = NULL, lag = 0, component = "Recruitment deviation", years = NULL,
                          sigmaR = attr(x, "sigmaR"), shrink = TRUE, rho = TRUE, minlambda = 0.1,
                          method = c("ml", "draws"), ndraws = 1000, seed = 1){
  method <- match.arg(method); set.seed(seed)
  env <- as.data.frame(env); var <- var %||% names(env)[2]
  if(!var %in% names(env)) stop("covariate '", var, "' not in env", call. = FALSE)
  dt <- as.data.table(x)
  isrec <- FALSE
  if("component" %in% names(dt)){
    comp <- component; dt <- dt[dt$component == comp]
    isrec <- comp == "Recruitment deviation"
    if(is.null(years) && isrec && any(dt$type == "Main")) years <- range(dt[type == "Main", year])
  }
  if("d" %in% names(dt)) dt[, value := d]
  Y <- NULL
  if("iter" %in% names(dt) && length(unique(dt$iter)) > 1){
    Y <- dcast(dt[is.finite(value)], year ~ iter, value.var = "value")
    dt <- dt[, .(value = stats::median(value, na.rm = TRUE), se = stats::sd(value, na.rm = TRUE)), by = year]
  }
  if(!"se" %in% names(dt)) dt[, se := 0]
  dt <- dt[is.finite(value)][, se := ifelse(is.finite(se), se, 0)]
  if(!is.null(years)) dt <- dt[year >= min(years) & year <= max(years)]
  setorder(dt, year)
  doshrink <- shrink && isrec && isTRUE(is.finite(sigmaR))
  dt[, lambda := if(doshrink) pmax(0, 1 - se^2/sigmaR^2) else 1]
  dt <- dt[lambda >= minlambda]
  one <- function(l){
    d <- copy(dt); d[, z := env[[var]][match(year - l, env[[1]])]]; d <- d[is.finite(z)]
    if(nrow(d) < 10) return(NULL)
    zm <- mean(d$z); zs <- stats::sd(d$z); d[, zz := (z - zm)/zs]
    if(method == "ml"){
      f1 <- .eiv_fit(d$value, d$zz, d$lambda, d$se, cov = TRUE, rho = rho)
      f0 <- .eiv_fit(d$value, d$zz, d$lambda, d$se, cov = FALSE, rho = rho)
      return(list(lag = l, d = d, f1 = f1, f0 = f0, zm = zm, zs = zs))
    }
    # draws: deviations from their estimates and SEs (or MVLN iterations), undo the shrinkage, OLS per draw
    E <- if(!is.null(Y)) t(as.matrix(Y[match(d$year, Y$year), -1])) else
      matrix(stats::rnorm(ndraws*nrow(d), rep(d$value, each = ndraws), rep(d$se, each = ndraws)), ndraws)
    E <- sweep(E, 2, d$lambda, "/")
    X <- cbind(1, d$zz); XtXi <- solve(crossprod(X)); n <- nrow(d)
    B <- E %*% X %*% XtXi                                   # intercept and slope per draw
    res <- E - B %*% t(X)
    s2 <- rowSums(res^2)/(n - 2)
    ne <- vapply(seq_len(nrow(E)), function(i) .neff(res[i, ], d$zz), 0)
    seb <- sqrt(s2*XtXi[2, 2]*n/ne)
    b <- B[, 2] + stats::rnorm(nrow(E))*seb
    a <- B[, 1] + stats::rnorm(nrow(E))*sqrt(s2*XtXi[1, 1]*n/ne)
    r2 <- 1 - mean(s2*(n - 2))/mean(rowSums(sweep(E, 1, rowMeans(E))^2))
    list(lag = l, d = d, a = a, b = b, zm = zm, zs = zs, r2 = r2, mstat = abs(stats::median(b))/stats::sd(b))
  }
  fits <- Filter(Negate(is.null), lapply(lag, one))
  if(!length(fits)) stop("fewer than 10 years with covariate and deviations", call. = FALSE)
  if(method == "draws"){
    lagtab <- rbindlist(lapply(fits, function(f) data.table(lag = f$lag, n = nrow(f$d), beta = stats::median(f$b),
                                                            P.pos = mean(f$b > 0), R2 = f$r2)))
    best <- fits[[which.max(vapply(fits, function(f) f$mstat, 0))]]
    d <- best$d; b <- best$b; a <- best$a
    q <- function(v) stats::quantile(v, c(0.5, 0.025, 0.975))
    pars <- data.table(parameter = c("intercept", "beta"), estimate = c(q(a)[1], q(b)[1]), lci = c(q(a)[2], q(b)[2]),
                       uci = c(q(a)[3], q(b)[3]))
    ols <- stats::lm(value ~ zz, d)
    naive <- c(beta = unname(stats::coef(ols)[2]), se = unname(summary(ols)$coefficients[2, 2]))
    zg <- seq(min(d$zz), max(d$zz), length.out = 101)
    Fm <- outer(a, rep(1, length(zg))) + outer(b, zg)
    curve <- data.table(zz = zg, z = best$zm + zg*best$zs, fit = stats::median(a) + stats::median(b)*zg,
                        lo = apply(Fm, 2, stats::quantile, 0.025), hi = apply(Fm, 2, stats::quantile, 0.975))
    return(structure(list(pars = pars, aic = NULL, P.pos = mean(b > 0), naive = naive, lagtab = lagtab, data = d,
                          curve = curve, draws = b, var = var, lag = best$lag, shrink = doshrink, sigmaR = sigmaR,
                          method = method, n = nrow(d), years = range(d$year)), class = "ss3coveffect"))
  }
  lagtab <- rbindlist(lapply(fits, function(f) data.table(lag = f$lag, n = f$f1$n, beta = f$f1$par[2],
                                                          AICc = f$f1$AICc, AICc.null = f$f0$AICc)))
  lagtab[, dAICc := AICc - AICc.null]
  best <- fits[[which.min(lagtab$AICc)]]
  f1 <- best$f1; d <- best$d
  se1 <- sqrt(pmax(diag(f1$V), 0))
  nm <- c("intercept", "beta", "sigma.u", if(rho) "rho")
  est <- f1$par; tr <- list(identity, identity, exp, tanh)
  pars <- rbindlist(lapply(seq_along(nm), function(i){
    g <- tr[[i]]; data.table(parameter = nm[i], estimate = g(est[i]), lci = g(est[i] - 1.96*se1[i]),
                             uci = g(est[i] + 1.96*se1[i])) }))
  ols <- stats::lm(value ~ zz, d)
  naive <- c(beta = unname(stats::coef(ols)[2]), se = unname(summary(ols)$coefficients[2, 2]))
  aic <- data.table(model = c(paste0(var, " (lag ", best$lag, ")"), "no covariate"),
                    logLik = -c(f1$nll, best$f0$nll), df = c(f1$k, best$f0$k), AICc = c(f1$AICc, best$f0$AICc))
  aic[, dAICc := AICc - min(AICc)]
  zg <- seq(min(d$zz), max(d$zz), length.out = 101)
  vb <- f1$V[1:2, 1:2]
  curve <- data.table(zz = zg, z = best$zm + zg*best$zs, fit = est[1] + est[2]*zg,
                      se = sqrt(pmax(vb[1, 1] + zg^2*vb[2, 2] + 2*zg*vb[1, 2], 0)))
  curve[, `:=`(lo = fit - 1.96*se, hi = fit + 1.96*se)]
  structure(list(pars = pars, aic = aic, naive = naive, lagtab = lagtab, data = d, curve = curve, var = var,
                 lag = best$lag, shrink = doshrink, sigmaR = sigmaR, rho = rho, method = method, n = nrow(d),
                 years = range(d$year), conv = f1$conv), class = "ss3coveffect")
}

#' @export
print.ss3coveffect <- function(x, ...){
  cat(sprintf("Covariate effect of %s at lag %d on %d years (%d-%d) | shrinkage correction: %s\n", x$var, x$lag, x$n,
              x$years[1], x$years[2], if(x$shrink) sprintf("yes (sigmaR = %.2f)", x$sigmaR) else "no"))
  print(x$pars[, .(parameter, estimate = round(estimate, 3), lci = round(lci, 3), uci = round(uci, 3))], row.names = FALSE)
  cat(sprintf("Naive OLS slope on the estimates: %.3f (SE %.3f)\n", x$naive[["beta"]], x$naive[["se"]]))
  if(!is.null(x$aic)) print(x$aic[, .(model, logLik = round(logLik, 2), df, AICc = round(AICc, 2), dAICc = round(dAICc, 2))], row.names = FALSE)
  if(!is.null(x$P.pos)) cat(sprintf("P(beta > 0) = %.3f across %d draws\n", x$P.pos, length(x$draws)))
  if(nrow(x$lagtab) > 1) cat("Lag chosen from", nrow(x$lagtab), "lags: the effect of a data-selected lag is overstated\n")
  invisible(x)
}

#' Plot a covariate effect on SS3 deviations
#'
#' The fitted effect beta x z (standardised covariate) with its 95\% interval, over the estimated deviations
#' (+-1.96 SE). With the shrinkage correction, the points are also shown divided by lambda (open circles), and the
#' naive OLS slope on the estimates is drawn dashed. An optional true effect (simulations) is drawn in red.
#'
#' @param x \code{ss3_coveffect()} object
#' @param truth optional true slope per SD of the covariate
#' @param ylab y-axis label
#' @return ggplot
#' @keywords internal
#' @export
ss3plot_coveffect <- function(x, truth = NULL, ylab = "Deviation"){
  d <- copy(x$data); cv <- x$curve; b <- x$pars
  d[, `:=`(lo = value - 1.96*se, hi = value + 1.96*se)]
  nv <- x$naive[["beta"]]; i0 <- mean(d$value) - nv*mean(d$zz)
  sub <- sprintf("beta %.2f (%.2f to %.2f) | naive %.2f | %s",
                 b[parameter == "beta", estimate], b[parameter == "beta", lci], b[parameter == "beta", uci], nv,
                 if(is.null(x$aic)) sprintf("P(beta > 0) %.2f", x$P.pos) else
                   sprintf("dAICc %.1f", x$aic[model == "no covariate", AICc] - x$aic[1, AICc]))
  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_ribbon(data = cv, ggplot2::aes(zz, ymin = lo, ymax = hi), fill = "steelblue", alpha = 0.25) +
    ggplot2::geom_linerange(data = d, ggplot2::aes(zz, ymin = lo, ymax = hi), colour = "grey60") +
    ggplot2::geom_point(data = d, ggplot2::aes(zz, value), size = 1.5) +
    (if(x$shrink) ggplot2::geom_point(data = d, ggplot2::aes(zz, value/lambda), shape = 1, size = 1.5, colour = "grey40")) +
    ggplot2::geom_abline(intercept = i0, slope = nv, linetype = 2) +
    ggplot2::geom_line(data = cv, ggplot2::aes(zz, fit), colour = "steelblue", linewidth = 1) +
    (if(!is.null(truth)) ggplot2::geom_abline(intercept = 0, slope = truth, colour = "red", linewidth = 0.7)) +
    ggplot2::labs(x = sprintf("%s (SD units), lag %d", x$var, x$lag), y = ylab, subtitle = sub) + theme_ss3()
  p
}
