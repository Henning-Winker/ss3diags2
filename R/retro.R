# retro.R - retrospective analysis: FLStocks by peel, Mohn's rho, plot

#' Retrospective runs as FLStocks
#'
#' Converts a list of SS3 retrospective runs (\code{r4ss::SSgetoutput()} of \code{r4ss::retro()} runs, reference run
#' first) to \code{FLStocks} of \code{\link{ss3stk}()} MLE stocks, one per peel, named by the peel end year (taken
#' from \code{Retro_year}). With \code{fwd = TRUE} (default) each stock includes the year after its end year, for the
#' one-year-ahead (forecast) Mohn's rho and the forecast segments of \code{\link{ss3plot_retro}()}. Each stock carries
#' its end year in \code{attr(x, "endyr")}.
#'
#' @param retro list of SS3 reports (reference run first, e.g. \code{r4ss::SSgetoutput()}), or their
#'   \code{r4ss::SSsummarize()} summary (indices only for the hindcast)
#' @param peels years peeled from each run (default \code{0:(n - 1)}); needed only when the reports do not give the
#'   peel end year (\code{Retro_year}), e.g. for a summary
#' @param fwd include the year after each peel's end year (default TRUE)
#' @param ... passed to \code{ss3stk()}
#' @return FLStocks (named by peel end year)
#' @examples
#' data(retro.sma)
#' rt <- ss3_retro(retro.sma)
#' ss3_mohn(rt)
#' ss3plot_retro(rt)
#' @export
ss3_retro <- function(retro, fwd = TRUE, peels = NULL, ...){
  if(!.is_summary(retro) && .is_ss3rep(retro))
    stop("retro must be a list of SS3 reports (reference run first)", call. = FALSE)
  retro <- .retro_reps(retro, peels)
  ey <- vapply(retro, .endyr, 0)
  stks <- lapply(seq_along(retro), function(i)
    suppressMessages(ss3stk(retro[[i]], output = "mle", fwd = fwd, name = as.character(ey[i]), ...)))
  out <- FLCore::FLStocks(stats::setNames(stks, as.character(ey)))
  out
}

#' Value of a quantity of a stock by year
#'
#' Value of quantity q of a stock (median over iterations) by year
#'
#' @param stk FLStockR (from \code{ss3stk()})
#' @param q quantity
#' @return named numeric (median over iterations)
#' @noRd
.qval <- function(stk, q){
  x <- ss3_flqs(stk, q)[[1]]
  stats::setNames(apply(x@.Data, 2, stats::median, na.rm = TRUE), dimnames(x)$year)
}

#' Mohn's rho
#'
#' Mohn's rho of retrospective peels against the reference run, \eqn{\rho_i = (x_i(T_i) - x_{ref}(T_i))/x_{ref}(T_i)}
#' at each peel's end year \eqn{T_i}, and the forecast (one-year-ahead) rho at \eqn{T_i + 1}, with their means
#' ("Combined"), as \code{ss3diags::SShcbias()}. Works for any FLStocks with the peels' end years (FLStocks from
#' \code{\link{ss3_retro}()}, or e.g. JABBA3 retrospective stocks), using \code{\link{ss3_flqs}()} quantities.
#'
#' @param x FLStocks, reference first (or a list of SS3 reports, passed to \code{ss3_retro()})
#' @param quants any quantities of \code{\link{ss3_flqs}()} (default "SSB", "F")
#' @param endyrs peel end years (default \code{attr(stk, "endyr")}, else the names of \code{x})
#' @return data.table: quant, peel, rho, fcrho (forecast rho; NA when the peel has no year after its end year)
#' @examples
#' data(retro.sma)
#' rt <- ss3_retro(retro.sma)
#' ss3_mohn(rt, c("SSB", "F/Ftgt"))
#' @export
ss3_mohn <- function(x, quants = c("SSB", "F"), endyrs = NULL){
  if(!is(x, "FLStocks")) x <- ss3_retro(x)
  ey <- endyrs %||% vapply(seq_along(x), function(i) attr(x[[i]], "endyr") %||% as.numeric(names(x)[i]), 0)
  rbindlist(lapply(quants, function(q){
    ref <- .qval(x[[1]], q)
    r <- rbindlist(lapply(seq_along(x)[-1], function(i){
      v <- .qval(x[[i]], q); t <- as.character(ey[i]); t1 <- as.character(ey[i] + 1)
      data.table(quant = q, peel = t, rho = (v[t] - ref[t])/ref[t],
                 fcrho = if(t1 %in% names(v) && t1 %in% names(ref)) (v[t1] - ref[t1])/ref[t1] else NA_real_)
    }))
    rbind(r, data.table(quant = q, peel = "Combined", rho = mean(r$rho), fcrho = mean(r$fcrho)))
  }))
}

#' Plot retrospective analysis
#'
#' Retrospective peels of SSB, F, recruitment or stock status against the reference run with its confidence interval
#' (log-scale SEs of the reference stock), each peel to its end year and, with \code{fcast = TRUE}, the one-year-ahead
#' forecast as a dashed segment ending in a point; Mohn's rho (forecast rho in brackets) in the panel titles, as
#' \code{ss3diags::SSplotRetro()} and \code{JABBA3::jbplot_retro()}.
#'
#' @param x FLStocks from \code{\link{ss3_retro}()} (reference first), or a list of SS3 reports
#' @param type quantities of \code{\link{ss3_flqs}()} (default "SSB", "F")
#' @param fcast show the one-year-ahead forecasts
#' @param ci confidence level of the reference interval (0 for none)
#' @param xmin first year shown (default: \code{max(10, 2 x number of runs)} years before the first peel end year);
#'   the y axes are scaled to the years shown
#' @param ylim y-axis limits: \code{c(lower, upper)} for all panels, or a named list by quantity, e.g.
#'   \code{list(SSB = c(0, 2e4), `B/Btgt` = c(0, 1))}; \code{NA} keeps the data range on that side. Bands are cut
#'   at the panel edge, lines outside the limits are left out
#' @param ncol facet columns
#' @param text show the title, subtitle and caption (\code{FALSE}: none; labels inside the plot and legends stay)
#' @return ggplot
#' @examples
#' data(retro.sma)
#' ss3plot_retro(ss3_retro(retro.sma), type = c("SSB", "F", "B/Btgt", "F/Ftgt"), xmin = 1990)
#' ss3plot_retro(ss3_retro(retro.sma), type = c("SSB", "B/Btgt"), xmin = 1990, ylim = list(`B/Btgt` = c(0, 3)))
#' @export
ss3plot_retro <- function(x, type = c("SSB", "F"), fcast = TRUE, ci = 0.95, xmin = NULL, ylim = NULL, ncol = NULL,
                          text = TRUE){
  .drop_text((function(){
  if(!is(x, "FLStocks")) x <- ss3_retro(x)
  ey <- vapply(seq_along(x), function(i) attr(x[[i]], "endyr") %||% as.numeric(names(x)[i]), 0)
  rho <- ss3_mohn(x, type, ey)[peel == "Combined"]
  lab <- stats::setNames(paste0(.ylab_quant(type, attr(x[[1]], "basis")), ": rho = ", sprintf("%.2f", rho$rho),
                                ifelse(fcast & is.finite(rho$fcrho), sprintf(" (%.2f)", rho$fcrho), "")), type)
  pl <- names(x)
  d <- rbindlist(lapply(seq_along(x), function(i) rbindlist(lapply(type, function(q){
    v <- .qval(x[[i]], q)
    data.table(peel = pl[i], quant = q, year = as.numeric(names(v)), est = v)
  }))))
  d[, endyr := ey[match(peel, pl)]]
  d[, peel := factor(peel, levels = pl)][, quant := factor(quant, levels = type)]
  ref <- d[peel == pl[1] & year <= ey[1]]
  # reference interval from the log-scale SEs (SSB, F, B/Btgt, F/Ftgt)
  se <- attr(x[[1]], "se.log"); z <- if(ci > 0) stats::qnorm(1 - (1 - ci)/2) else 0
  sel <- c(SSB = "SSB", F = "F", Rec = "Rec", `B/Btgt` = "stock", `F/Ftgt` = "harvest")
  ref[, c("lo", "hi") := NA_real_]
  if(!is.null(se) && z > 0) for(k in intersect(names(sel), type)){
    s <- as.numeric(se[[sel[[k]]]]); yy <- as.numeric(dimnames(se[[1]])$year)
    ref[quant == k, `:=`(lo = est*exp(-z*s[match(year, yy)]), hi = est*exp(z*s[match(year, yy)]))]
  }
  peels <- d[peel != pl[1] & year <= endyr]
  fc <- d[peel != pl[1] & (year == endyr | year == endyr + 1)][order(peel, quant, year)]   # each peel's own end year
  fc <- fc[, if(.N == 2) .SD, by = .(peel, quant)]
  xmin <- xmin %||% (min(ey) - max(10, 2*length(x)))
  # only the years shown, so the free y scales fit them (not early years of a once larger stock)
  ref <- ref[year >= xmin]; peels <- peels[year >= xmin]; fc <- fc[year >= xmin]
  lims <- .ylim_spec(ylim, type)
  ref <- .ylim_cut(.ylim_cut(ref, lims, c("lo", "hi"), "squish"), lims, "est", "na")
  peels <- .ylim_cut(peels, lims, "est", "na"); fc <- .ylim_cut(fc, lims, "est", "na")
  cols <- stats::setNames(c("black", ss3cols(length(x) - 1)), pl)
  p <- ggplot2::ggplot(mapping = ggplot2::aes(year, est, colour = peel))
  if(any(is.finite(ref$lo))) p <- p + ggplot2::geom_ribbon(data = ref[is.finite(lo)], ggplot2::aes(ymin = lo, ymax = hi),
                                                           fill = "grey70", colour = NA, alpha = 0.5)
  p <- p + ggplot2::geom_line(data = peels, linewidth = 0.6, na.rm = TRUE)   # peels first, reference run on top
  if(fcast && nrow(fc)) p <- p + ggplot2::geom_line(data = fc, linetype = 2, linewidth = 0.5, na.rm = TRUE) +
    ggplot2::geom_point(data = fc[year == endyr + 1], ggplot2::aes(fill = peel), shape = 21, colour = "black", size = 1.8,
                        show.legend = FALSE, na.rm = TRUE) + ggplot2::scale_fill_manual(values = cols, guide = "none")
  p + ggplot2::geom_line(data = ref, linewidth = 0.8, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = cols, breaks = pl, labels = c("Ref", pl[-1])) +
    ggplot2::facet_wrap(~ quant, scales = "free_y", ncol = ncol, labeller = ggplot2::as_labeller(lab)) +
    ggplot2::coord_cartesian(xlim = c(xmin, max(ey) + if(fcast) 1 else 0)) +
    (if(is.null(lims)) ggplot2::expand_limits(y = 0) else .ylim_blank(lims, type, xmin)) +
    ggplot2::labs(x = "Year", y = NULL) + scale_x_year() + theme_ss3()
  })(), text)
}

utils::globalVariables(c("peel", "endyr", "rho", "fcrho"))
