# plots_aux.R - theme, r4ss colours and helpers shared by the ss3plot_ functions

#' ggplot2 theme for ss3diags2
#'
#' The JABBA3 theme (\code{theme_bw()} with light strips, small legend keys, no minor grid), so plots from
#' ss3diags2, JABBA3 and FLicc can be combined.
#' @param base_size base font size
#' @param legend.position legend position (default "bottom")
#' @examples
#' library(ggplot2)
#' ggplot(data.frame(x = 1:10, y = (1:10)^2), aes(x, y)) + geom_line() + theme_ss3()
#' @export
theme_ss3 <- function(base_size = 11, legend.position = "bottom"){
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(legend.key.size = ggplot2::unit(0.3, "cm"), legend.key.height = ggplot2::unit(0.5, "cm"),
                   legend.key.width = ggplot2::unit(0.5, "cm"), legend.title = ggplot2::element_blank(),
                   legend.text = ggplot2::element_text(size = 8), legend.position = legend.position,
                   strip.background = ggplot2::element_rect(fill = "grey92"),
                   panel.spacing.x = ggplot2::unit(0.8, "lines"), panel.grid.minor = ggplot2::element_blank())
}

#' r4ss colours
#'
#' Colour conventions of \code{r4ss}, so ss3diags2 plots look like the familiar SS3 plots:
#' \itemize{
#'   \item \code{ss3cols(n)}: fleets and other categories, \code{r4ss::rich.colors.short()} (first colour dropped
#'     for n > 2, as \code{r4ss::SSplotCatch()})
#'   \item \code{ss3runcols(n)}: model runs, scenarios and ensemble members (\code{r4ss::SSplotComparisons()}:
#'     blue, red, green3 for three runs, otherwise as \code{ss3cols})
#'   \item \code{ss3seascols(n)}: seasons, black for one season, blue4, green3, orange2, red3 for four
#'     (\code{r4ss::SSplotIndices()})
#'   \item \code{ss3unitcols}: units (sexes) as r4ss composition fits: combined ("unique") green, F red, M blue
#'   \item \code{ss3bubblecols}: bubbles, positive red, negative blue, observations grey (\code{r4ss::SSplotComps()})
#' }
#' @param n number of colours
#' @param alpha transparency
#' @examples
#' ss3cols(5); ss3runcols(3); ss3seascols(4); ss3unitcols
#' scales::show_col(ss3cols(8))
#' @export
ss3cols <- function(n, alpha = 1){
  rich <- function(n){
    x <- seq(0, 1, length.out = n); r <- 1/(1 + exp(20 - 35*x)); g <- pmin(pmax(0, -0.8 + 6*x - 5*x^2), 1)
    b <- stats::dnorm(x, 0.25, 0.15)/max(stats::dnorm(x, 0.25, 0.15))
    grDevices::rgb(r, g, b, alpha = alpha)
  }
  # as r4ss::SSplotCatch(): first (near black) colour dropped for more than two fleets
  if(n > 2) rich(n + 1)[-1] else rich(n)
}

#' @rdname ss3cols
#' @export
ss3runcols <- function(n, alpha = 1){
  # as r4ss::SSplotComparisons(): blue, red, green3 for three runs, rich.colors.short(n + 1)[-1] for more
  if(n == 3) return(grDevices::adjustcolor(c("blue", "red", "green3"), alpha.f = alpha))
  ss3cols(n, alpha)
}

#' @rdname ss3cols
#' @export
ss3seascols <- function(n, alpha = 1){
  col <- if(n == 1) "black" else if(n == 4) c("blue4", "green3", "orange2", "red3") else ss3cols(n)
  if(alpha < 1) col <- grDevices::adjustcolor(col, alpha.f = alpha)
  col
}

# fill of observed composition bars
.obsfill <- "grey45"

#' @rdname ss3cols
#' @format \code{ss3unitcols}: named colours of the units (sexes): F red, M blue, combined ("unique") green
#' @export
ss3unitcols <- c(unique = "#008000", F = "#CC0000", M = "#0000CC")

#' @rdname ss3cols
#' @export
ss3bubblecols <- c(positive = "#FF0000B3", negative = "#0000FFB3", obs = "#1A1A1AB3")

#' Integer year axis
#' @param n approximate number of breaks
#' @param ... passed to \code{scale_x_continuous()}
#' @examples
#' library(ggplot2)
#' d <- data.frame(year = 1990:2020, y = cumsum(rnorm(31)))
#' ggplot(d, aes(year, y)) + geom_line() + scale_x_year(n = 4) + theme_ss3()
#' @export
scale_x_year <- function(n = 5, ...) ggplot2::scale_x_continuous(breaks = function(x) unique(round(pretty(x, n = n))), ...)

# --- FLR inputs -----------------------------------------------------------------------------------------------

#' FLQuant, FLQuants or list of FLQuant to a long data.table
#'
#' FLQuant / FLQuants / list of FLQuant -> long data.table with column 'name' (one iteration)
#'
#' @param x FLQuant, FLQuants or list
#' @param iter iteration to use
#' @param what value of a column 'what'
#' @return data.table with column 'name'
#' @noRd
.flq_long <- function(x, iter = 1, what = "x"){
  if(is(x, "FLQuant")) x <- FLCore::FLQuants(stats::setNames(list(x), what))
  if(is.list(x) && !is(x, "FLQuants")) x <- FLCore::FLQuants(x)
  if(!is(x, "FLQuants")) stop("expected FLQuant or FLQuants", call. = FALSE)
  if(is.null(names(x)) || any(names(x) == "")) names(x) <- paste0(what, seq_along(x))
  x <- FLCore::FLQuants(lapply(x, function(q) if(dim(q)[6] > 1) FLCore::iter(q, iter) else q))
  d <- flqs2long(x)
  setnames(d, names(d)[1], "quant")
  d[, name := factor(name, levels = names(x))]
  d[]
}

#' FLIndices to a long table
#'
#' FLIndices / FLIndex(Biomass) -> long table: index (obs), index.var (se), timing
#'
#' @param x FLIndices or FLIndex(Biomass)
#' @param iter iteration to use
#' @return data.table with index (observed), index.var (se) and timing
#' @noRd
.fli_long <- function(x, iter = 1){
  if(is(x, "FLIndex") || is(x, "FLIndexBiomass")) x <- FLCore::FLIndices(stats::setNames(list(x), FLCore::name(x)))
  if(!is(x, "FLIndices")) stop("expected FLIndices or FLIndexBiomass", call. = FALSE)
  nm <- names(x); if(is.null(nm) || any(nm == "")) nm <- vapply(x, FLCore::name, "")
  rbindlist(lapply(seq_along(x), function(k){
    i <- x[[k]]
    q <- FLCore::index(i); v <- FLCore::index.var(i)
    if(dim(q)[6] > 1) q <- FLCore::iter(q, iter)
    if(dim(v)[6] > 1) v <- FLCore::iter(v, iter)
    d <- as.data.table(methods::as(q, "data.frame")); setnames(d, names(d)[1], "quant")
    dv <- as.data.table(methods::as(v, "data.frame"))
    d[, se := dv$data[match(paste(d$quant, year, unit, season, area), paste(dv[[1]], dv$year, dv$unit, dv$season,
                                                                            dv$area))]]
    tf <- i@range[["startf"]]; if(!is.finite(tf)) tf <- 0.5
    d[, `:=`(name = nm[k], timef = tf, units = FLCore::units(q))]
    d
  }), use.names = TRUE)[!is.na(data)][, name := factor(name, levels = nm)][]
}

# --- grouping by unit / season / area -------------------------------------------------------------------------

#' Validate the 'by' dimensions
#'
#' @param by any of \code{"unit"}, \code{"season"}, \code{"area"}
#' @return character vector
#' @noRd
.bydims <- function(by){
  if(is.null(by) || !length(by)) return(character(0))
  bad <- setdiff(by, c("unit", "season", "area"))
  if(length(bad)) stop("'by' must be any of \"unit\", \"season\", \"area\"; got ", paste(bad, collapse = ", "),
                       call. = FALSE)
  unique(by)
}

#' Sum over the dimensions not kept
#'
#' Sum over the dimensions not in 'keep' (numbers, catch); 'value' columns are summed
#'
#' @param d long data.table
#' @param keep columns to keep
#' @param value columns to sum
#' @return data.table
#' @noRd
.collapse <- function(d, keep, value = "data"){
  drop <- setdiff(c("unit", "season", "area"), keep)
  by <- setdiff(names(d), c(value, drop, "iter"))
  d <- d[, lapply(.SD, function(v) if(all(is.na(v))) NA_real_ else sum(v, na.rm = TRUE)), by = by, .SDcols = value]
  for(k in drop) d[, (k) := switch(k, unit = "unique", season = "all", area = "unique")]
  d
}

#' Add a 'group' column combining the 'by' dimensions
#'
#' 'group' column combining the 'by' dimensions, with readable labels and an ordered factor
#'
#' @param d long data.table
#' @param dims the 'by' dimensions (\code{"unit"}, \code{"season"}, \code{"area"})
#' @return data.table with an ordered factor 'group'
#' @noRd
.add_group <- function(d, dims){
  if(!length(dims)){ d[, group := factor("all")]; return(d) }
  lab1 <- function(k, v) switch(k, unit = as.character(v),
                                season = ifelse(v == "all", "all", paste0("season ", v)),
                                area = ifelse(v == "unique", "unique", paste0("area ", v)))
  lab <- do.call(paste, c(lapply(dims, function(k) lab1(k, d[[k]])), sep = " | "))
  ord <- do.call(order, lapply(dims, function(k) match(as.character(d[[k]]), .lev(d[[k]]))))
  d[, group := factor(lab, levels = unique(lab[ord]))]
  # row / column labels for a two-way grid (e.g. season x area)
  if(length(dims) == 2) for(i in 1:2){
    v <- lab1(dims[i], d[[dims[i]]])
    d[, (c(".frow", ".fcol")[i]) := factor(v, levels = unique(v[ord]))]
  }
  d
}

#' Facets for the 'by' dimensions
#'
#' Facets for the 'by' dimensions: rows for one dimension, a grid (first ~ second) for two, 'group' for three
#'
#' @param dims the 'by' dimensions (\code{"unit"}, \code{"season"}, \code{"area"})
#' @param scales facet scales
#' @return ggplot2 facet: rows for one dimension, a grid for two, 'group' for three
#' @noRd
.facet_by <- function(dims, scales = "free_y"){
  if(!length(dims)) return(NULL)
  if(length(dims) == 2) return(ggplot2::facet_grid(.frow ~ .fcol, scales = scales))
  ggplot2::facet_grid(group ~ ., scales = scales)
}

#' r4ss colours for the groups
#'
#' @param d long data.table
#' @param dims the 'by' dimensions (\code{"unit"}, \code{"season"}, \code{"area"})
#' @return named colours
#' @noRd
.group_cols <- function(d, dims){
  lv <- levels(d$group)
  if(!length(dims)) return(stats::setNames("black", lv))
  if(identical(dims, "unit")) {
    u <- as.character(d$unit[match(lv, d$group)])
    return(stats::setNames(ifelse(u %in% names(ss3unitcols), ss3unitcols[u], ss3cols(length(lv))), lv))
  }
  if(identical(dims, "season")) return(stats::setNames(ss3seascols(length(lv)), lv))
  stats::setNames(ss3cols(length(lv)), lv)
}

#' Run id that breaks lines at gaps in the years
#'
#' Break lines at gaps in the years: run id within each group
#'
#' @param year years (sorted)
#' @return integer run id
#' @noRd
.gap_run <- function(year) cumsum(c(1, diff(year) > 1))

utils::globalVariables(c("seg", "group", "prop", "pexp", "mu", "mexp", "lo", "hi", "size", "dtype", "rel", "value",
                         "variable", "fit", "quant", "x", "timef", "t", "xval", "ntot", "bw", "yfac"))

#' Select fleets and units of FLQuants
#'
#' Select fleets (names or numbers) and units (sexes) of FLQuants; fleets without the units are dropped
#'
#' @param x FLQuants by fleet
#' @param fleets fleets (names or numbers); \code{NULL} for all
#' @param units units (sexes)
#' @return FLQuants; fleets without the units are dropped
#' @noRd
.subset_flqs <- function(x, fleets = NULL, units = NULL){
  if(is.null(fleets) && is.null(units)) return(x)
  one <- is(x, "FLQuant")
  if(one) x <- FLCore::FLQuants(x = x)
  if(!is.null(fleets)){
    nm <- names(x)
    sel <- if(is.numeric(fleets)) nm[fleets] else
      nm[nm %in% fleets | sub("\\.(all|discard|retained)$", "", nm) %in% fleets]
    if(!length(sel)) stop("no data for fleet(s): ", paste(fleets, collapse = ", "), call. = FALSE)
    x <- x[sel]
  }
  if(!is.null(units)){
    x <- FLCore::FLQuants(Filter(Negate(is.null), lapply(x, function(q){
      u <- intersect(as.character(units), dimnames(q)$unit)
      if(length(u)) q[, , u] else NULL })))
    if(!length(x)) stop("no data for unit(s): ", paste(units, collapse = ", "), call. = FALSE)
  }
  if(one && length(x) == 1) x[[1]] else x
}

#' Drop the title, subtitle and caption of a plot
#'
#' Used by the \code{text} argument of the ss3plot functions: labels inside the plot (annotations, reference point
#' labels) and the legends stay.
#'
#' @param p ggplot or patchwork
#' @param text keep the title, subtitle and caption
#' @return the plot
#' @noRd
.drop_text <- function(p, text = TRUE){
  if(isTRUE(text) || !inherits(p, "ggplot")) return(p)
  nl <- ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL)
  if(inherits(p, "patchwork")) p & nl else p + nl
}

# ---- y limits by panel (ylim = in ss3plot_trj, ss3plot_ensemble, ss3plot_retro) ----------------------------------
# ylim: NULL, c(lo, hi) for all panels, or a named list by quantity, e.g. list(SSB = c(0, 2e4), `B/Btgt` = c(0, 2));
# NA for one side keeps the data range on that side. Returns a named list of c(lo, hi) (NA -> -Inf/Inf) or NULL.
.ylim_spec <- function(ylim, type){
  if(is.null(ylim)) return(NULL)
  if(is.list(ylim)){
    bad <- setdiff(names(ylim), type)
    if(is.null(names(ylim)) || any(!nzchar(names(ylim))) || length(bad))
      stop("ylim: a list must be named by quantity (", paste(type, collapse = ", "), ")",
           if(length(bad)) paste0("; not plotted: ", paste(bad, collapse = ", ")), call. = FALSE)
  } else ylim <- stats::setNames(rep(list(ylim), length(type)), type)
  lapply(ylim, function(l){
    if(!is.numeric(l) && !all(is.na(l)) || length(l) != 2) stop("ylim: each limit must be c(lower, upper)", call. = FALSE)
    l <- as.numeric(l); l[1] <- if(is.na(l[1])) -Inf else l[1]; l[2] <- if(is.na(l[2])) Inf else l[2]
    if(l[1] >= l[2]) stop("ylim: lower limit must be below the upper limit", call. = FALSE)
    l
  })
}

# Cut the y columns of a layer's data to the panel limits: "squish" (bands end at the panel edge), "na" (lines and
# points outside are left out) or "drop" (rows outside, e.g. reference lines, removed).
.ylim_cut <- function(dt, lims, cols, mode = c("squish", "na", "drop")){
  mode <- match.arg(mode)
  if(is.null(lims) || is.null(dt) || !nrow(dt)) return(dt)
  dt <- data.table::copy(data.table::as.data.table(dt)); q <- as.character(dt$quant)
  out <- rep(FALSE, nrow(dt))
  for(k in names(lims)){
    lo <- lims[[k]][1]; hi <- lims[[k]][2]; i <- q == k
    for(cc in intersect(cols, names(dt))){
      v <- dt[[cc]]; o <- i & is.finite(v) & (v < lo | v > hi)
      if(mode == "squish") v[i] <- pmin(pmax(v[i], lo), hi) else if(mode == "na") v[o] <- NA
      out <- out | o
      data.table::set(dt, j = cc, value = v)
    }
  }
  if(mode == "drop") dt[!out] else dt
}

# Invisible points that set each panel's range: the finite limits, and 0 where no lower limit is given
.ylim_blank <- function(lims, type, year){
  d <- rbindlist(lapply(type, function(k){
    l <- lims[[k]] %||% c(-Inf, Inf)
    data.table(quant = k, y = c(if(is.finite(l[1])) l[1] else 0, if(is.finite(l[2])) l[2]))
  }))
  yr0 <- year[1]
  d[, quant := factor(quant, levels = type)][, year := yr0]
  ggplot2::geom_blank(data = d, ggplot2::aes(x = year, y = y), inherit.aes = FALSE)
}

utils::globalVariables("y")
