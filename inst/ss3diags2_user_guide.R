# ss3diags2 user guide: R code with comments
# Generated from inst/guide/chapters by inst/guide/updguide.R; edit the chapters, not this file.
# Rendered guide: https://henning-winker.github.io/ss3diags2/

library(ss3diags2)
library(ggplot2)

####################################################################################################
# SS3DIAGS2: STOCK SYNTHESIS DIAGNOSTICS IN FLR AND GGPLOT2
####################################################################################################

# ss3diags2 is the successor of ss3diags (Winker et al.; Carvalho et al. 2021). It reads the
# output of Stock Synthesis (SS3; Methot and Wetzel 2013) as returned by r4ss::SS_output() and
# provides:

# * Observations as FLR objects. Catch, discards and length and age compositions as FLQuants by
#   fleet, indices as FLIndices, life-history parameters as FLPar, all with the SS3 structure in
#   the FLQuant dimensions (sex as unit, season, area). The same objects are the inputs of JABBA3
#   and FLicc.

# * Residual diagnostics. One-step-ahead (OSA) residuals for compositions (Trijoulet et al.
#   2023), runs tests, joint residual plots, retrospective analysis (Mohn's rho) and hindcast
#   cross-validation (MASE), as in the diagnostics cookbook (Carvalho et al. 2021).

# * Stock status with uncertainty. FLStockR objects with reference points, maximum likelihood
#   estimates or draws from a multivariate lognormal (MVLN) approximation of the SS3 Hessian (Kell
#   et al. 2023; Walter and Winker 2020), trajectories, Kobe plots and the production function.

# * Fishing mortality and impacts. F-at-age by fleet, partial F by fleet, gear or area, F and
#   stock by area, and the partial impact of fleets on the spawning stock (Wang et al. 2009), from
#   the SS3 report without re-running SS3.

# * Time-varying processes and regimes. Recruitment deviations, time-varying M and empirical
#   weight-at-age as one table, surplus-production anomalies (process error relative to the
#   equilibrium curve) with MVLN uncertainty, and STARS regime shifts (Rodionov 2004) with the
#   probability of each shift across draws and an AR(1) null.

# * data.table and ggplot2. Long tables with FLQuant dimension columns (len/age, year, unit,
#   season, area, iter, data) that convert directly to FLR; no dplyr.

# How ss3diags functions map to ss3diags2:

# | ss3diags | ss3diags2 |
# | SSplotRunstest(), SSrunstest() | ss3_runs(), ss3plot_runs() (indices, mean length, mean age) |
# | SSplotJABBAres(), SSrmse() | ss3plot_jres() |
# | SSplotRetro(), SShcbias() | ss3_retro(), ss3_mohn(), ss3plot_retro() |
# | SSplotHCxval(), SSmase() | ss3_hindcast(), ss3plot_hcxval() |
# | SSdeltaMVLN(), SSplotKobe() | ss3mvln(), ss3stk(), ss3plot_trj(), ss3plot_kobe(), ss3plot() |
# | SSsettingsBratioF() | reference point basis in ss3stk() (same logic, benchmark labels) |
# | SScompsTA1.8(), r4ss::SSMethod.TA1.8() | ss3_francis(), ss3plot_francis() (len, age, con, size) |
# | SSplotEnsemble() | ss3_ensemble(), ss3plot_ensemble() |
# | SSplot_eqcurves() | ss3_eqcurve(), ss3_spm(), ss3plot_production() |
# | SSgetComps() | ss3_lencomp(), ss3_agecomp() |
# | (Pearson residuals in r4ss) | ss3_resid() (OSA), ss3plot_resid() |

# ---- About this guide ------------------------------------------------------------------------

# Part I (sections 3-10, with a worked example for a two-sex assessment with conditional
# age-at-length data) goes through the diagnostics of an assessment, from the data to the
# prediction skill, with checks at each step (what to look at, what is a red flag, what to do
# about it), following the diagnostics cookbook. Part II (sections 11-18) covers stock status and
# its uncertainty (including dynamic B0), the timing of F and SSB in Kobe plots, the production
# function, time-varying processes and regimes, forecasts and ensembles, season-, sex- and
# area-structured models (F by area, stock by area, partial impact of fleets) and the FLR
# outputs. Section 19 summarises the checks and the functions.

# The examples ship with the package:

# | Data | Model | Used for |
# | ss3simple | simulated two-sex model, one fishery and two surveys (r4ss "simple_small"; the example of the PIFSC ss3diags) | quick start, data, residuals |
# | ss3sma, retro.sma, aspm.sma | North Atlantic shortfin mako (cookbook) | runs tests, retrospective, status, Kobe |
# | ss3phk, retro.phk, aspm.phk | Pacific hake (cookbook) | Dirichlet-multinomial OSA residuals, hindcast |
# | hke.37.17-18.rds | European hake in the Adriatic Sea (GFCM benchmark 2024), two sexes, eight fleets, three surveys, conditional age-at-length | worked example: growth by sex, sex ratios, conditional age-at-length, impact by gear |
# | her.27.25-2932.rds | Central Baltic herring, three SS3 runs with alternative time-varying M, empirical weight-at-age | dynamic B0, time-varying processes and regimes, model ensembles |
# | hke.37.17-18_fwd.rds | Adriatic hake, SS3 forecast runs for three F scenarios (SSsummarize() summary) | short-term forecasts |
# | pra.27.3a4a.rds | northern shrimp, four seasons, hermaphrodite, two areas, six area-specific fleets | structured models, F by area, impact |

####################################################################################################
# INSTALLATION
####################################################################################################

# ---- Required --------------------------------------------------------------------------------

# ss3diags2 needs FLCore, data.table and ggplot2. Install from r-universe (the same repositories
# provide the FLR packages):

if(FALSE){
  repos <- c(
    hw   = "https://henning-winker.r-universe.dev",
    flr  = "https://flr.r-universe.dev",
    CRAN = "https://cloud.r-project.org"
  )
  install.packages("ss3diags2", repos = repos)
}

# Or the development version from GitHub:

if(FALSE){
  remotes::install_github("Henning-Winker/ss3diags2")
}

# ---- Optional --------------------------------------------------------------------------------

# | Package | Needed for | Install |
# | r4ss | reading SS3 output (SS_output(), SSgetoutput(), SSsummarize()) | install.packages("r4ss") |
# | mvtnorm, MASS | MVLN draws (ss3mvln(), output = "iters") and Kobe contours | install.packages(c("mvtnorm", "MASS")) |
# | patchwork | the summary page ss3plot() and side-by-side plots | install.packages("patchwork") |
# | ss3diags | comparing with the original functions | remotes::install_github("jabbamodel/ss3diags") |
# | JABBA3, FLicc, FLRef | the models fed by the extracted inputs | see the packages |

# ---- Check the installation ------------------------------------------------------------------

library(ss3diags2)
library(ggplot2)
packageVersion("ss3diags2")
opt <- c("r4ss", "mvtnorm", "MASS", "patchwork", "ss3diags")
data.frame(package = opt, installed = vapply(opt, requireNamespace, logical(1), quietly = TRUE), row.names = NULL)

####################################################################################################
# QUICK START
####################################################################################################

# An SS3 run is read with r4ss::SS_output(); the report list is the input of ss3diags2. The
# simulated ss3simple model ships with the package (its SS3 files are in system.file("extdata",
# "simple_small", package = "r4ss")):

if(FALSE){
  ss3rep <- r4ss::SS_output("path/to/run", verbose = FALSE, printstats = FALSE)
}

data(ss3simple)
ss3_fleets(ss3simple)

# ---- Quick output: `ss3plot()` ---------------------------------------------------------------

# ss3plot() is the one-page summary of an assessment, as the JABBA3 summary plot:

# * top row: SSB (with the observed indices scaled to SSB as points), F and catch, with the
#   reference points (unfished in blue, targets in green, Bpa orange, Blim red);

# * middle row: SSB and F relative to their targets, and the Kobe plot with the uncertainty of
#   the terminal year;

# * bottom row: the stock-recruitment curve, the recruitment deviations with 95% intervals and
#   the production phase plot (catch against SSB on the Kobe colours, with the equilibrium yield
#   curve).

ss3plot(ss3simple, iters = 500)

# Uncertainty comes from MVLN draws of the SS3 Hessian. The targets are named after the benchmark
# SS3 used (here B40: 40% of unfished SSB, with Fmsy; section [Stock status]).

# ---- Stock status as FLR ---------------------------------------------------------------------

stk <- ss3stk(ss3simple)                     # FLStockR at the MLE, reference points in @refpts
stk@refpts
ss3plot_trj(stk)

####################################################################################################
# DATA: OBSERVATIONS AS FLR OBJECTS
####################################################################################################

# The extraction functions return the observations of an SS3 run, and with what = "exp" the model
# fit, as FLR objects. Each fleet is one element of an FLQuants; the SS3 structure goes into the
# FLQuant dimensions:

# | SS3 | FLQuant dimension | note |
# | length or age bin | len / age | data bins; empty bins of sampled compositions are filled with 0 |
# | year | year | |
# | sex (data Sexes 1-3) | unit | F, M; combined-sex data stay unique |
# | season | season | seasons stay seasons |
# | area | area | the area of the fleet |
# | partition 0/1/2 | fleet name | fleet.all, fleet.discard, fleet.retained |

ct  <- ss3_catch(ss3simple)                  # FLQuants: catch by fleet
idx <- ss3_indices(ss3simple)                # FLIndices of FLIndexBiomass: index, index.var (input SE)
lfd <- ss3_lencomp(ss3simple)                # FLQuants: length compositions by fleet, sex as unit
afd <- ss3_agecomp(ss3simple)

ss3plot_comps(lfd,type="annual",year=2015:2022)

# Every extractor also returns the long data.table (long = TRUE), with the FLQuant dimension
# columns:

head(ss3_lencomp(ss3simple, long = TRUE), 3)

# ---- Data overview ---------------------------------------------------------------------------

ss3plot_data(catch = ct, indices = idx, lencomp = lfd, agecomp = afd)

# ---- Compositions ----------------------------------------------------------------------------

# ss3plot_comps() shows compositions pooled over years, by year, as bubbles (only the years with
# data) or as mean length or age over time, split by unit, season or area (by = ), for a subset
# of fleets and units:

ss3plot_comps(afd, type = "bubble", by = "unit")
ss3plot_comps(lfd, type = "mean", by = "unit")

# ---- Inputs for JABBA3 and FLicc -------------------------------------------------------------

# ss2jabba3() returns catch in weight by fleet and annual indices with input SEs, the inputs of
# JABBA3; ss2flicc() returns length compositions by gear on common bins, with ss3_lhpar(), the
# inputs of FLicc.

j <- ss2jabba3(ss3simple)
names(j)

# Check 1: data. Look for contrast in the indices (a one-way trip gives little information on
# productivity), conflicting trends between indices, and compositions with few samples or gaps.
# ss3plot_nsamp() shows the input and effective sample sizes.

####################################################################################################
# LIFE HISTORY AND GROWTH
####################################################################################################

# ss3_lhpar() returns an FLPar of growth, maturity, length-weight and natural mortality, with a
# unit dimension when the model has two sexes; this is the lhpar of FLicc. Growth other than von
# Bertalanffy is approximated by a von Bertalanffy curve fitted to the SS3 growth at the end
# year.

lh <- ss3_lhpar(ss3simple)
lh
ss3plot_growth(ss3simple, lfd = lfd)

# Ridge plots show the length compositions by year, observed (filled) and expected (lines), with
# the growth curves by sex tracking cohorts through the bins:

ss3plot_ridges(lfd, fit = ss3_lencomp(ss3simple, what = "exp"), type = "both", fleets = "SURVEY1", lhpar = lh)

####################################################################################################
# CHECK 2: MODEL FITS
####################################################################################################

ss3plot_indices(idx, fit = ss3_indices(ss3simple, what = "exp"))

ss3plot_comps(lfd, fit = ss3_lencomp(ss3simple, what = "exp"), by = "unit")

# Check 2: fits. The fitted index should follow the trend of each index; systematic misfits at
# the start or end of a series, or an index fitted only where it agrees with another, point to
# conflicts between data sources. Pooled compositions should be fitted without systematic misfit
# of the small or large bins.

####################################################################################################
# CHECK 3: RESIDUAL DIAGNOSTICS
####################################################################################################

# ---- One-step-ahead residuals for compositions -----------------------------------------------

# Pearson residuals of multinomial compositions are correlated across bins (they must add up), so
# their patterns can mislead. One-step-ahead (OSA) residuals (Trijoulet et al. 2023) condition
# each bin on the bins before it; under a correct model they are independent N(0, 1). ss3_resid()
# computes them for the SS3 likelihood: multinomial with the adjusted sample size, or
# Dirichlet-multinomial with the precision implied by the SS3 effective sample size. Growth
# curves by sex (lhpar) track cohorts.

rl <- ss3_resid(ss3simple)                   # length; ss3_resid(ss3simple, "age") for ages
ss3plot_resid(rl, lhpar = lh)
ss3plot_resid(rl, type = "qq")

# ---- Testing the OSA residuals ---------------------------------------------------------------

# ss3_osatest() tests, for each composition (fleet and sex, as the panels of the plots), whether
# the OSA residuals follow their theoretical N(0, 1) distribution:

# * the Anderson-Darling statistic against a fixed N(0, 1), with a Monte Carlo p-value: PASS when
#   p >= 0.05;

# * descriptive checks: the mean (near 0), the SD (near 1), the RMSE of the QQ plot from the 1:1
#   line, and the share of residuals outside +-1.96 (about 5% expected).

ss3_osatest(rl, nsim = 499)

# test = TRUE shades each panel of the residual plots light green (PASS) or light red (FAIL). The
# QQ plots have pointwise 95% envelopes of the order statistics of a standard normal sample
# (envelope = TRUE, the default):

ss3plot_resid(rl, lhpar = lh, test = TRUE, nsim = 199)
ss3plot_resid(rl, type = "qq", test = TRUE, nsim = 199)

# Reading the OSA tests. A FAIL means the residuals of that composition depart significantly from
# N(0, 1). A shifted mean points to a bias (e.g. selectivity), an SD above 1 to too little
# variance in the likelihood (data weighted too much), and an SD below 1 to too much. Treat the
# results as flags, not as verdicts on the model. The Monte Carlo p-value and the QQ envelopes
# assume independent residuals, so cohort or year effects make them too strict, and testing many
# fleets and models raises the chance of false failures. Points outside the envelope in the tails
# of a QQ plot show where the departures are.

# Pacific hake uses the Dirichlet-multinomial for its age compositions:

data(ss3phk)
ss3plot_resid(ss3_resid(ss3phk, "age"), cohorts = FALSE)

# ---- Conditional age-at-length ---------------------------------------------------------------

# Conditional age-at-length data are a multinomial over ages for each length bin, so
# ss3_resid(quant = "con") computes OSA residuals per length bin; long = TRUE keeps the bin for
# ss3plot_caal(). Runs tests, joint residuals, hindcasts (quant = "con") and Francis weights
# (ss3_francis(quant = "con"), as r4ss::SSMethod.Cond.TA1.8()) work on the mean age by length
# bin. Section [Conditional age-length key example: European hake in the Adriatic Sea] goes
# through these diagnostics for a two-sex assessment with conditional age-at-length data.

# Reading OSA residuals. Bins are conditioned on the smaller bins: too few small fish gives
# negative residuals at small sizes and positive residuals at larger sizes. Diagonal patterns
# that follow the growth curves are year classes the model does not fit.

# ---- Data weighting: Francis TA1.8 -----------------------------------------------------------

# The Francis (2011) TA1.8 weight compares the observed mean length (or age) of each composition
# with its expected value; with correct weighting the standardised residuals have variance 1.
# ss3_francis() gives the weight $w = 1/\mathrm{var}(\mathrm{std.res})$ by fleet with a bootstrap
# interval and the new SS3 variance adjustment (current adjustment times $w$), as
# r4ss::SSMethod.TA1.8():

fw <- ss3_francis(ss3simple)
fw
ss3plot_francis(fw)

# Check: data weighting. $w < 1$: the compositions are overweighted relative to the variation of
# their mean lengths; multiply the variance adjustment of the fleet by $w$ and rerun. Wide
# intervals (few compositions) mean the weight is poorly determined. Dirichlet-multinomial fleets
# estimate their weight and need no tuning.

# ---- Runs tests and joint residuals ----------------------------------------------------------

# The runs test checks the log residuals of each index (or the mean length or age) for
# randomness; the 3-sigma limits come from the average moving range (Carvalho et al. 2021). North
# Atlantic shortfin mako:

data(ss3sma)
ss3_runs(ss3sma)
ss3plot_runs(ss3sma)

ss3plot_jres(ss3sma)

# Check 3: residuals. Red flags: a failed runs test (p < 0.05), residuals outside the 3-sigma
# limits, trends in the joint residuals (lowess line), RMSE above 30%. Actions: look for
# conflicts between indices, changes in catchability, selectivity or growth; never drop data only
# to pass a test.

####################################################################################################
# CHECK 4: RETROSPECTIVE ANALYSIS
####################################################################################################

# Retrospective runs refit the model with the last years of data removed (peels; r4ss::retro()),
# read with r4ss::SSgetoutput() (and optionally r4ss::SSsummarize()). ss3_retro() turns them into
# FLStocks (one FLStockR per peel); ss3_mohn() gives Mohn's rho and the forecast rho (the
# one-year-ahead projection of each peel against the reference run), as ss3diags::SShcbias().

data(retro.sma)
rt <- ss3_retro(retro.sma)
ss3_mohn(rt, c("SSB", "F"))

ss3plot_retro(rt, type = c("SSB", "F"))

# xmin sets the first year shown, and the y axes are scaled to those years, so a stock that was
# much larger in earlier decades does not compress the recent peels. For depleted stocks ylim
# sets the limits, for all panels (c(lower, upper)) or by quantity (a named list; NA keeps the
# data range on that side):

ss3plot_retro(rt, type = c("SSB", "B/Btgt"), xmin = 2000, ylim = list(`B/Btgt` = c(0, 2)))

# Check 4: retrospective. Mohn's rho outside -0.15 to 0.20 (long-lived species; -0.22 to 0.30 for
# short-lived species; Hurtado-Ferro et al. 2015) is a red flag, as are forecasts outside the
# confidence interval of the reference run. Actions: look at recent data, time-varying
# catchability or selectivity.

####################################################################################################
# CHECK 5: HINDCAST CROSS-VALIDATION
####################################################################################################

# The hindcast compares the observations of the peeled years with their one-year-ahead
# predictions from the retrospective runs (Kell et al. 2016). The mean absolute scaled error
# (MASE) scales the prediction error by that of a naive random-walk forecast: MASE < 1 means the
# model predicts better than the naive forecast. ss3_hindcast() does indices, mean length and
# mean age, as ss3diags::SSmase().

data(retro.phk)
hc <- ss3_hindcast(retro.phk)
hc$mase

ss3plot_hcxval(hc)

ss3plot_hcxval(ss3_hindcast(retro.sma))

# Check 5: prediction skill. MASE > 1 for an index means the model has no prediction skill for
# it. With indices that vary little the naive error is small and MAE.base.adj (default 0.1)
# limits the scaling.

# ---- Hindcasts of mean length and mean age ---------------------------------------------------

# Compositions carry information on stock dynamics too, so the hindcast can also be applied to
# the mean length (quant = "len") or mean age (quant = "age") of each fleet, as in the Stock
# Synthesis diagnostics cookbook (Carvalho et al. 2021). The observed and predicted compositions
# are reduced to their annual means (sexes and partitions pooled) and the one-year-ahead
# predictions of the peels are scored with MASE as for the indices. Conditional age-at-length
# ("con") and generalised size compositions ("size") work the same way. Compositions need the
# full reports of the retrospective runs (r4ss::SSgetoutput()), not their SSsummarize() summary.

# The mako shark model has length compositions only:

hc.len <- ss3_hindcast(retro.sma, quant = "len")
hc.len$mase
ss3plot_hcxval(hc.len)

# The Pacific hake model has age compositions of the fishery and the acoustic survey:

hc.age <- ss3_hindcast(retro.phk, quant = "age")
hc.age$mase
ss3plot_hcxval(hc.age)

# Mean length and age. MASE < 1 means that the model predicts the mean length or age of the next
# year better than last year's observed mean does. Fleets with few hindcast years (n.eval) give
# unstable MASE: read them with the joint value. Mean lengths often vary little between years, so
# MASE.adj (naive error at least MAE.base.adj) is the more robust measure for them.

# ---- All checks at a glance: the model scorecard ---------------------------------------------

# ss3_scorecard() collects the checks of this guide into one pass/fail table for one or more
# models:

# * runs tests of the index residuals (p >= 0.05);

# * retrospective and forecast Mohn's rho of SSB, within [-0.15, 0.2] for long-lived species
#   (Hurtado-Ferro et al.  2015; rho = c(-0.22, 0.3) for short-lived species);

# * hindcast MASE of each index and of the mean length and mean age of each fleet (< 1);

# * the OSA tests of the length and age compositions.

# quant sets the composition data types (default c("len", "age")); types a model does not have
# are skipped, so mako is scored on its lengths and Pacific hake on its ages.

# Criteria a model cannot provide (e.g. without retrospective runs) are left grey. Here the mako
# shark and Pacific hake models are side by side, to show the layout:

sc <- ss3_scorecard(list(mako = ss3sma, `Pacific hake` = ss3phk), retro = list(mako = retro.sma, `Pacific hake` = retro.phk),
                    nsim = 199)
sc$table

ss3plot_scorecard(sc)

# Using the scorecard. The scorecard summarises; it does not decide. A model that fails one check
# is not necessarily worse than one that passes all, and the thresholds are conventions. For
# ensembles, the scorecard helps to justify which models enter and how they are weighted, but the
# weights should not be tuned to the advice.

####################################################################################################
# CONDITIONAL AGE-LENGTH KEY EXAMPLE: EUROPEAN HAKE IN THE ADRIATIC SEA
####################################################################################################

# European hake (*Merluccius merluccius*) in the Adriatic Sea (GFCM geographical subareas 17-18)
# was benchmarked in 2024 with a two-sex, multi-fleet Stock Synthesis model (FAO GFCM 2024). It
# is a good example for sex-structured data: length compositions by sex for most fleets,
# conditional age-at-length data for the Italian trawl (ITA_OTB_18) and longline (ITA_LLS_18)
# fleets in GSA 18, Richards growth by sex and a male natural mortality twice that of females.
# This section goes through the diagnostics specific to such data and explains how to read them.

hke <- readRDS(system.file("extdata", "hke.37.17-18", "hke.37.17-18.rds", package = "ss3diags2"))
ss3_fleets(hke)[, .(name, type, ncatch, nindex, nlen)]
lfh <- ss3_lencomp(hke)
lxh <- ss3_lencomp(hke, what = "exp")
ss3plot_data(catch = ss3_catch(hke), indices = ss3_indices(hke), lencomp = lfh)

# ---- Growth by sex ---------------------------------------------------------------------------

# ss3_lhpar() returns the growth parameters by sex (unit). The model uses Richards growth
# (Schnute parameterisation); the curves of the plots use it, while linf, k and t0 are a von
# Bertalanffy approximation for FLicc:

lhh <- ss3_lhpar(hke)
lhh[c("L1", "L2", "A1", "A2", "K", "richards", "CVmin", "CVmax", "M"), ]
ss3plot_growth(hke, lfd = lfh)

# Reading the growth plot. Lines are the SS3 mean length at age by sex with $\pm$ 2 SD bands from
# the CV of length at age; horizontal lines are the largest observed length of each fleet.
# Females grow to about 80 cm at age 12, males to about 62 cm, and the sexes separate from about
# age 3. The bands set how far a fish of a given age can be from the mean: they are the key to
# the conditional age-at-length fits below. The Linf lines belong to the von Bertalanffy
# approximation (the Richards curve has no Linf of its own) and are only a guide.

# ---- Length compositions and sex ratios ------------------------------------------------------

ss3plot_comps(lfh, fit = lxh, by = "unit", fleets = c("ITA_OTB_18", "ITA_LLS_18", "HRV_OTB_17", "MEDITS_ITA",
                                                      "MEDITS_HRV", "SOLEMON_17"))

# With two sexes, the length compositions also carry the sex ratio. ss3plot_sexratio() shows the
# observed and expected proportion of females by length (pooled over years) or by year (pooled
# over lengths). The bars are 95% binomial (Wilson) intervals with the numbers in each bin, i.e.
# the adjusted sample sizes, so they show how far an observed proportion can stray from the line
# by sampling alone. Bins with fewer than min.n = 5 effective fish (mostly the largest lengths)
# get no bar, since their interval would span most of 0-1; ci = FALSE removes the bars:

ss3plot_sexratio(lfh, fit = lxh)
ss3plot_sexratio(lfh, fit = lxh, type = "year")

# Reading sex ratios. Hake males grow more slowly and die faster (M 0.5 against 0.25), so the
# share of females rises with length to 100% above about 45 cm. The model follows this switch in
# all fleets, but in the Croatian trawl and surveys (HRV_OTB_17, MEDITS_HRV, and MEDITS_ITA above
# 25 cm) the observed switch is steeper: fewer females than expected at about 15-28 cm and more
# at about 30-40 cm. Males are more common among small fish and drop out of the intermediate
# lengths faster than modelled: male growth or male mortality differ from the model, selectivity
# differs between the sexes, or small hake are hard to sex. Where the bars of several
# neighbouring bins miss the line on the same side (HRV_OTB_17 at 15-28 cm), the pattern is more
# than sampling noise. A sex ratio that drifts over years, away from the expected line, points to
# a time-varying process or a change in sampling.

# ---- Conditional age-at-length ---------------------------------------------------------------

# The conditional age-at-length compositions are strongly down-weighted (SS3 variance adjustments
# 0.01 and 0.11), so with the adjusted sample size most length bins hold less than one fish and
# give no residual. With nsamp = "input" the residuals use the number of aged fish per length
# bin:

cl <- ss3_resid(hke, quant = "con", long = TRUE, nsamp = "input")
ss3plot_caal(cl, fleet = "ITA_LLS_18", years = 2018:2023, lhpar = lhh)
ss3plot_caal(cl, fleet = "ITA_OTB_18", years = 2018:2023, lhpar = lhh)

# Reading the conditional age-at-length plot. Each panel is a year; x is age (females as circles
# to the left, males as triangles to the right of each age), y is length. Each row of bubbles
# (one length bin) is one sample: the ages of the fish of that length. The OSA residual compares
# the observed with the expected share of each age within the bin, conditioned from the youngest
# age up (blue: more fish of that age than expected; red: fewer). The curves are the SS3 growth
# by sex at the sampling time (solid females, dashed males) with $\pm$ 2 SD of length at age
# (grey).  - Diamonds and bars are the observed and expected mean length at age of the aged fish.
# Both depend on how the fish were selected by length (here longline fish are large for their
# age), so they are compared with each other, not with the curve. A diamond away from its bar
# means the mean growth is off for that age and sex. - Bubbles at the edges of the band with one
# colour (blue above and red below the curve) mean length at age varies more than the model's CV
# allows. - A diagonal of one colour moving one age per year is a year class with different
# growth.  For Adriatic hake the observed means sit on the expected ones for both sexes and
# fleets, so the mean growth is consistent with the data: the males above the dashed curve on the
# longline are large-for-age fish caught by the gear, and the model expects them there. The
# residual pattern is in the spread: blue at the upper edges of ages 4-8 (longline) and ages 0-3
# (trawl), red below. Length at age varies more than the fixed CVs (0.20 young, 0.10 old) allow,
# in particular for young fish: a sensitivity run estimating the CVs is the natural next step.
# The residuals use the input sample sizes, which the model down-weights, so their size (SD
# 1.5-2.4) shows overdispersion; the patterns, not the bubble sizes, matter.

# The Francis weights of the conditional age-at-length data compare the mean age by length bin
# with its expected value, combined over the bins of each year:

fwc <- ss3_francis(hke, "con")
fwc
ss3plot_francis(fwc)

# Reading the Francis weights. The weight multiplies the current variance adjustment
# (var_adj.new). For ITA_OTB_18 it is r round(fwc$w[1], 2), so the current adjustment of 0.01 is
# about right; for ITA_LLS_18 r round(fwc$w[2], 2), suggesting r round(fwc$var_adj.new[2], 3)
# instead of 0.11. The wide intervals (r nrow(attr(fwc, "comps")) years in total) show that these
# weights are only roughly determined.

# ---- Runs tests and joint residuals ----------------------------------------------------------

ss3plot_runs(hke, quant = "con")
ss3_runs(hke, quant = "len")[, .(index, runs.p, test)]
ss3plot_jres(hke)

# Reading the runs tests. Both conditional age-at-length fleets fail the runs test of the mean
# age by length (p < 0.05): the mean ages at length run above or below the expected values for
# several years in a row. Together with the residual plots, this points to time-varying growth or
# variation in length at age that the model does not capture. The indices and the mean lengths of
# all fleets pass.

####################################################################################################
# STOCK STATUS: FLSTOCKR AND MVLN
####################################################################################################

# ss3stk() builds a simplified FLStockR (as FLRef::ss2FLStockR()): SSB, F, recruitment and catch,
# with the reference points in @refpts. output = "mle" gives the maximum likelihood estimates
# with their standard errors, output = "iters" draws from a multivariate lognormal (MVLN)
# approximation (ss3mvln()):

# * method = "joint" (default) draws SSB, recruitment and F of all years and the reference points
#   from one MVLN with the full correlation matrix of the SS3 derived quantities (Kell et al. 2023;
#   the ss3om::ssmvln() approach). Each draw is a coherent trajectory and the reference points have
#   draws.

# * method = "annual" is the delta-MVLN of ss3diags::SSdeltaMVLN() (Walter and Winker 2020;
#   Winker et al. 2019), drawn year by year from the B ratio, F and the F reference.

stk <- ss3stk(ss3sma, output = "iters", iters = 1000, fwd = TRUE)
ss3plot_trj(stk)

# SSdeltaMVLN understates the B-F correlation. For the example models the year-by-year delta-MVLN
# gives a correlation between B/Bmsy and F/Fmsy in the terminal year of -0.24 for shortfin mako
# (SS3 covariance: -0.86) and -0.26 for Pacific hake (-0.76), so its Kobe clouds are rounder than
# the estimated uncertainty. The joint method keeps the estimated correlation; use it for advice.

# ---- Which targets: the reference point basis ------------------------------------------------

# SS3 can report stock status relative to different benchmarks, set in starter.ss (the B ratio
# denominator and the F report basis) and forecast.ss (the benchmarks; the MSY option can be set
# to the F at a biomass target or at an SPR target). The SS3 labels of the derived quantities
# also changed between versions. ss3stk() works out the basis with the logic of
# ss3diags::SSdeltaMVLN() and SSsettingsBratioF():

# 1. B ratio: the SS3 Bratio of the end year is compared with SSB relative to SSB virgin, SSB_MSY
# and SSB_Btgt (or SSB at F0.1); the closest defines the B target.

# 2. F basis: from F_std_basis (SS 3.30) or F_report_basis (3.24): absolute F, F/Fmsy, F/F at the
# B target, or F/F at the SPR target.

# 3. F reference: MSY, unless the MSY benchmark is the B target benchmark (then the F at the B
# target) or the SPR benchmark (then the SPR F); Fref = overrides it.

# The status values agree with SSdeltaMVLN() for all example models and for the SS3 benchmark
# options. The labels name the benchmark behind each target rather than the SS3 label, because
# "MSY" in SS3 output may be a proxy:

# | Basis | B target | F target | Catch reference |
# | MSY benchmark | Bmsy | Fmsy | MSY |
# | B ratio relative to B0, target fraction 40% | B40 | (from the F basis) | |
# | biomass target 40% (or MSY set to F(B40)) | B40 | F40 | Y40 (yield at B40) when MSY is the proxy |
# | SPR target 40% (or MSY set to F(SPR40)) | Bspr40 | Fspr40 | Yspr40 when MSY is the proxy |
# | F0.1 | BF0.1 | F0.1 | |

# The catch reference stays MSY when SS3 estimated MSY. The basis is stored in attr(stk,
# "basis"):

str(attr(ss3stk(ss3sma), "basis")[c("B", "F", "C", "bbasis", "fbasis")])
str(attr(ss3stk(ss3simple), "basis")[c("B", "F", "C", "bbasis", "fbasis")])

# ---- Dynamic B0: stocks with changing productivity -------------------------------------------

# For stocks with large changes in productivity a fixed (static) B0 can be a poor reference: the
# stock may never return to its virgin level even without fishing. SS3 reports the *dynamic B0*,
# the SSB projected with the estimated recruitment deviations and no fishing
# (Dynamic_Bzero$SSB_nofishing in the report). ss3stk(dynB0 = ) uses it in place of the static
# B0, with two choices:

# * dynB0 = "annual": the denominator changes by year, B/Btgt = SSB(y)/(btgt × B0dyn(y)) and B/B0
#   = SSB(y)/B0dyn(y).  The reference points in @refpts are those of the end year.

# * dynB0 = 1990 or dynB0 = 1985:1990: B0 is the dynamic B0 of a reference year (or the mean over
#   a period), a static reference used by all functions.

# The target fraction btgt defaults to the SS3 btarg, else to the static Btgt/B0 (e.g.
# SSBmsy/B0); F reference points are unchanged, and Blim and Bpa given as fractions follow the
# same B0. The dynamic B0 is a deterministic SS3 output without SE, so the uncertainty of the
# ratios is that of SSB. The labels show the choice (dB40 for the annual denominator,
# B40[1985-1990] for a reference period).

# ss3plot_dynb0() shows the two SSB series behind the ratio, as r4ss::SSplotDynamicB0(): SSB with
# fishing (and its CI) and without fishing (the dynamic B0), with the static B0 and optionally a
# reference period and target:

ss3plot_dynb0(ss3phk, ref = 1966:1975, btgt = 0.4)

dyn <- FLCore::FLStocks(static = ss3stk(ss3phk), dynamic = ss3stk(ss3phk, dynB0 = "annual"),
                        `B0 1966-1975` = ss3stk(ss3phk, dynB0 = 1966:1975))
sapply(dyn, function(s) round(c(FLCore::refpts(s)[c("B0", "Btgt")])))
ss3plot_trj(dyn, type = c("SSB", "B/B0", "B/Btgt"), refpts = FALSE)

# The Central Baltic herring (see Model ensembles and Time-varying processes) shows why the
# choice matters. The three runs differ in natural mortality, and in all three the dynamic B0
# fell from the virgin level (about 3.6 Mt) before 1970 to between 2 and 3.5 Mt since the 1990s.
# A 1990-1999 reference period and the SS3 target of 30% of B0:

her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))
patchwork::wrap_plots(lapply(names(her), function(k)
  ss3plot_dynb0(her[[k]], ref = 1990:1999, btgt = 0.3) + ggplot2::ggtitle(k)), ncol = 1, guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

knitr::kable(t(sapply(her, function(r){
  b0 <- r$Dynamic_Bzero; b0 <- b0[b0$Yr != "VIRG", ]
  b0$Yr <- as.numeric(b0$Yr); b0 <- tapply(b0$SSB_nofishing, b0$Yr, sum)
  dq <- r$derived_quants
  round(c(`static B0` = dq["SSB_unfished", "Value"], virgin = dq["SSB_Virgin", "Value"],
          `dynamic B0 2023` = b0[["2023"]], `dynamic B0 2024` = b0[["2024"]],
          `B0 1990-1999` = mean(b0[as.character(1990:1999)])) / 1e6, 2)
})), caption = "Herring: static, virgin and dynamic B0 (Mt).")

# Two points stand out. First, the static B0 (the SS3 SSB_unfished, from the biology of the
# benchmark years) differs from the virgin SSB that the dynamic B0 starts from: 20% and 40% above
# it in Run1 and Run3, 15% below it in Run2. With time-varying M and weight-at-age the static B0
# is not the unfished level of any year in the series. Second, the dynamic B0 of Run1 jumps in
# the end year. That value comes straight from the SS3 Dynamic_Bzero table and is worth checking
# in the model (end-year biology or forecast recruitment) before an annual denominator is used
# for advice.

# Dynamic B0. The annual ratio separates the effect of fishing from that of recruitment: B/B0dyn
# falls only where fishing removed biomass. A reference period fixes B0 at the productivity of
# that period. State which denominator was used, as the status (and the Kobe quadrant) can change
# with it.

# ---- Key quantities as FLQuants --------------------------------------------------------------

q <- ss3_flqs(stk, c("SSB", "F", "B/Btgt", "F/Ftgt"))
names(q)

####################################################################################################
# KOBE PLOTS AND THE TIMING OF F AND SSB
####################################################################################################

# Critical for advice. SS3 reports SSB at spawning (typically at the start of the year), and F of
# year *y* acts during year *y*. The SSB that results from the fishing in year *y* is therefore
# SSB in year *y + 1*. The usual Kobe plot pairs F(*y*) with SSB(*y*): it shows the biomass the
# fishery in *y* started from, not the biomass it led to. When F is well above Fmsy, the stock
# status that follows from the current exploitation can be markedly worse than the plot of F(*y*)
# against SSB(*y*) suggests. Advice should state which convention is used and, when the two
# differ, show both.

# ss3plot_kobe(lag = 1) plots F(*y*) against B/Btgt(*y + 1*). The uncertainty cloud then pairs
# F(*Y*) with B(*Y + 1*) within each draw, which needs draws linked across years: use method =
# "joint". Build the stock with fwd = TRUE so that SSB at the start of the year after the last
# assessment year (an SS3 forecast quantity) is available; F is used up to the end year only.

k0 <- ss3plot_kobe(stk) + ggtitle("lag = 0: F(y) against B(y)")
k1 <- ss3plot_kobe(stk, lag = 1) + ggtitle("lag = 1: F(y) against B(y + 1)")
patchwork::wrap_plots(k0, k1)

# For North Atlantic shortfin mako the probability of being in the red quadrant (overfished and
# subject to overfishing) in 2015 is about 78% with F(2015) against SSB(2015) and about 93% with
# F(2015) against SSB(2016).

# Before using the lagged plot for advice. SSB(*y + 1*) for the last assessment year is a
# one-year forecast: it depends on the SS3 forecast settings (forecast.ss) and, where recruits
# mature within a year, on the forecast recruitment. Kell et al. (2023) pair F and SSB both ways
# in their figures; the convention is not standardised, which is why it must be stated with the
# advice.

####################################################################################################
# PRODUCTION FUNCTION AND EQUILIBRIUM
####################################################################################################

# ss3_eqcurve() extracts the SS3 equilibrium yield curve and ss3_spm() fits a Pella-Tomlinson
# production function to it, as a surplus production model equivalent of the age-structured model
# (the "production function" of JABBA3), and checks it against the SS3 benchmarks.

sp <- ss3_spm(ss3sma)
sp
ss3plot_production(ss3stk(ss3sma))
ss3plot_production(ss3stk(ss3sma), type = "dyn")

# Which unfished state? SS3 holds several: SSB_Virgin (start-year biology), SSB_unfished
# (benchmark years) and the dynamic B0 of each year. With time-varying weight-at-age or M
# (empirical wtatage, as for Pacific hake) these differ, and the equilibrium table can rest on
# yet another biology. ss3_spm() warns when its fit and the SS3 benchmarks differ by more than
# 5%.

####################################################################################################
# MODEL ENSEMBLES
####################################################################################################

# Advice is increasingly based on an ensemble of assessment models that span structural
# uncertainty (natural mortality, steepness, growth, data weighting). ss3_ensemble() combines the
# MVLN draws of several SS3 runs, as ss3diags::SSdeltaMVLN(weight = ) with SSplotEnsemble(joint =
# TRUE): each model contributes draws in proportion to its weight, and the joint ensemble pools
# them. Ratios to the targets are computed within each model, with its own reference points,
# before pooling. ss3plot_ensemble() shows the models in colour and the joint ensemble in black,
# with ss3plot_trj().

# The example is the ICES Central Baltic herring (her.27.25-2932, SS3 3.30.22, 1903-2024): three
# runs that differ in the time series of natural mortality by age (Run2 the highest M, Run3 the
# lowest), with B30 and F30 as the model-internal benchmarks. The three reports ship in extdata
# (with the covariance reduced to the derived quantities):

her <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))
names(her)

# With equal weights each model contributes the same number of draws:

ens <- ss3_ensemble(her, weights = c(1, 1, 1), iters = 1000)
attr(ens, "weights")
ss3plot_ensemble(ens, start = 1960)

# For a depleted stock B0 and the early years can squeeze the recent trajectories into the bottom
# of the panel. start drops the early years, and ylim (as in ss3plot_trj() and ss3plot_retro())
# sets the y limits, for all panels or by quantity; bands are cut at the panel edge, and
# reference lines outside the limits are left out:

ss3plot_ensemble(ens, models = FALSE, start = 1990, type = c("SSB", "B/Btgt"),
                 ylim = list(SSB = c(0, 1.5e6), `B/Btgt` = c(0, 2.5)))

# With hypothetical weights 1.5, 1 and 0.5 (normalised to 0.5, 0.33 and 0.17) the joint ensemble
# moves towards Run1 and away from the low-M run:

ensw <- ss3_ensemble(her, weights = c(1.5, 1, 0.5), iters = 1000)
attr(ensw, "weights")
ss3plot_ensemble(ensw, start = 1960)

# The two joint ensembles on their own, and the Kobe plot of the equally weighted one:

ss3plot_trj(FLCore::FLStocks(equal = ens$Joint, weighted = ensw$Joint), type = c("B/Btgt", "F/Ftgt"))

ss3plot_kobe(ens$Joint)

# Weights and years. Weights are normalised to sum to one; model $i$ contributes round(iters * n
# * w_i) draws. The joint ensemble covers the years common to all models. Models built from
# FLStockR with iterations (ss3stk(output = "iters")) are resampled to their number of draws.

# Reading the ensemble. The models agree on the trends but differ in scale: with higher M (Run2)
# the stock is more productive, so biomass is larger relative to B30 and F lower relative to F30;
# the low-M run (Run3) is the most pessimistic. The joint bands are wider than any single model's
# because they include the spread between models (structural uncertainty) as well as the
# estimation uncertainty within each. Down-weighting Run3 shifts the joint status towards the
# more optimistic runs, so weights should be justified (diagnostics, plausibility of M), not
# tuned to the outcome.

####################################################################################################
# SHORT-TERM FORECASTS
####################################################################################################

# Catch advice is based on short-term forecasts: the stock is projected from the assessment
# through intermediate years (status quo F or a known catch) into the advice year under
# alternative F (or catch) scenarios. With SS3 the scenarios are run as forecasts in forecast.ss
# (fixed F by fleet and season, scaled from the F basis of the advice to apical F; see the FLRef
# workflow and ss3diags::SSnewrun()), and the runs are read with r4ss::SSgetoutput(). ss3diags2
# takes it from there: ss3_fwd() converts the runs into FLStockR objects, ss3plot_fwd() plots the
# scenarios with or without uncertainty, and ss3_fwdtable() summarises the fishing opportunities.

# The example is the Adriatic hake (GSAs 17-18, reference year 2024) with three F scenarios run
# in SS3: the advice F (Fadv), status quo F (Fsq) and no fishing (F0), after two intermediate
# years (2025-2026) at the recent catch. The assessment report used throughout this guide
# (hke.37.17-18.rds) is the Fadv run, so it serves as the reference model, and the scenarios are
# kept as their r4ss::SSsummarize() summary, which holds the derived quantities with their
# standard errors in a fraction of the size:

fw <- readRDS(system.file("extdata", "hke.37.17-18", "hke.37.17-18_fwd.rds", package = "ss3diags2"))
fw$modelnames

# Not formal advice. The reference points below are the model's own estimates (Btgt = SSB at
# B35%, Ftgt = the corresponding F, Bpa and Blim at 50% and 25% of Btgt); the forecasts
# illustrate the functions and are not the GFCM advice for this stock.

fs  <- ss3_fwd(fw, Fref = "Btgt", bpa = 0.5, blim = 0.25)            # MLE and SE of each scenario
stk <- ss3stk(hke, Fref = "Btgt", bpa = 0.5, blim = 0.25)             # assessment (reference model)
fs[[1]]@refpts

ss3plot_fwd(fs, stk = stk, ci = FALSE)

# With uncertainty: the assessment from MVLN draws of the reference model, the scenarios from
# their standard errors:

stki <- ss3stk(hke, output = "iters", iters = 1000, Fref = "Btgt", bpa = 0.5, blim = 0.25)
ss3plot_fwd(fs, stk = stki)

# The fishing opportunities table gives catch and F in the advice year (the first year in which
# the scenarios differ, 2027), SSB at the start of the next year, its change from the advice
# year, and the probability of SSB below Blim (lognormal with the SS3 standard error; from the
# draws when the full reports are used with ss3_fwd(output = "iters")):

ss3_fwdtable(fs)

# Reading the forecast plot. The black line and bands are the assessment, the coloured lines the
# scenarios from the end year (2024, first dashed line) on. The second dashed line is the
# implementation (advice) year (2027); between the lines are the intermediate years (2025-2026),
# in which all scenarios take the same catch, so they overlap; they separate in the advice year.
# SSB responds one year later (SSB at the start of 2028 reflects the catch of 2027), which is why
# the table reports SSB of the year after the advice year. The horizontal lines are the
# benchmarks (Btgt green, Bpa orange, Blim red; Ftgt green).

####################################################################################################
# TIME-VARYING PROCESSES AND REGIMES
####################################################################################################

# Many SS3 assessments let productivity change over time: recruitment deviations, time-varying
# natural mortality and empirical weight-at-age. Before such changes are carried into projections
# or explained by the environment, it helps to look at them together and ask whether they are
# trends, regimes or noise. Three functions do this from the SS3 report, without re-running SS3:

# * ss3_tvdevs() collects the time-varying components in one long table: recruitment deviations
#   (with SE and the SS3 period: early, main, late, forecast), the log anomaly of M (mean over
#   ages), other time-varying biology parameters and, for models with empirical weight-at-age, the
#   year and cohort effects of a two-way decomposition of log weight-at-age.

# * ss3_procdev() computes surplus-production anomalies, the process error relative to the SS3
#   equilibrium curve: $d(t) = \log B(t+1) - \log\left(B(t) + SP_{eq}(B(t)) - C(t)\right)$, with
#   $B$ the SSB, $C$ the catch and $SP_{eq}$ the equilibrium surplus production of ss3_eqcurve().
#   With a stock of MVLN draws (ss3stk(output = "iters")) it returns $d(t)$ per draw. d(t) sums all
#   departures from equilibrium (recruitment, M, growth, selectivity); a strong year class shows at
#   the age of maturity minus one.

# * ss3_stars() finds regime shifts with the sequential t-test of Rodionov (2004), as in JARA2:
#   the cut-off length L and significance p set how long and how distinct a regime must be. It adds
#   the probability of each shift across draws (MVLN draws, or normal draws from the SEs of the
#   recruitment deviations) and an AR(1) null: the probability that an autocorrelated series
#   without regimes, with the same lag-1 autocorrelation and SD, shows at least as many shifts.

# The example is Run1 of the Central Baltic herring (see Model ensembles), with time-varying M by
# age, empirical weight-at-age and recruitment deviations from 1974.

her1 <- readRDS(system.file("extdata", "her.27.25-2932", "her.27.25-2932.rds", package = "ss3diags2"))$Run1
tv <- ss3_tvdevs(her1)
tv[, .(n = .N, from = min(year), to = max(year)), by = component]

# ---- Plotting the time-varying components ----------------------------------------------------

# ss3plot_tvdevs() shows the components in panels: recruitment deviations first (±1.96 SE,
# coloured by SS3 period), then M and weight-at-age. The defaults show all components and years:

ss3plot_tvdevs(tv)

# components, years and ncol select and arrange the panels:

ss3plot_tvdevs(tv, components = c("Recruitment deviation", "Natural mortality"), years = 1960:2024, ncol = 2)

# stars = TRUE adds the STARS regimes of each component as bands (mean ± SD of each regime), with
# L and p passed to ss3_stars(). For the recruitment deviations the regimes are computed over the
# main period:

ss3plot_tvdevs(tv, years = 1974:2024, stars = TRUE)

# The recruitment deviations were high to the mid-1980s, near average to the early 2010s and low
# since. The M anomaly peaked around 1980, was low in the 1990s, near average in the 2000s and
# low again since the mid-2010s. Weight-at-age fell from the mid-1980s to the mid-1990s and has
# stayed low. M and weight-at-age are smooth series, so STARS cuts a trend into steps; whether
# those steps are regimes is the question of the AR(1) null below.

# ---- Surplus-production anomalies ------------------------------------------------------------

stk <- ss3stk(her1, output = "iters", iters = 500)
pd <- ss3_procdev(her1, stk = stk)
ss3plot_procdev(pd, her1)

# The left panel shows the realised surplus production, SSB(t+1) - SSB(t) + C(t), against SSB
# with the equilibrium curve; the right panel the anomaly d(t) (median and 95% interval over the
# draws). Until the late 1960s the model is deterministic and d(t) is an almost constant offset:
# the equilibrium curve uses the end-year biology, so the offset is the difference between early
# and recent biology, not process error. Only from 1974 are recruitment deviations estimated. The
# last year is dropped by default, as its SSB(t+1) is forecast-year biology (endyr = TRUE keeps
# it). The regime analysis below therefore uses 1974-2023.

# ---- Regime shifts ---------------------------------------------------------------------------

# ss3plot_stars() plots one series with its regimes (mean ± SD) and, with draws, the probability
# of a shift in each year. For d(t), from the 500 MVLN draws:

st_d <- ss3_stars(pd, years = 1974:2023, L = 10, ndraws = 500, nsim = 1000)
ss3plot_stars(st_d, ylab = "d(t)")

# and for the recruitment deviations, from normal draws with their SS3 SEs:

st_r <- ss3_stars(tv, component = "Recruitment deviation", years = 1974:2023, L = 10, ndraws = 500, nsim = 1000)
ss3plot_stars(st_r, ylab = "Recruitment deviation")

# ss3_starstab() summarises several series: the shift years, the probability of a shift within ±1
# year across draws, the lag-1 autocorrelation and the AR(1) null. M and weight-at-age are inputs
# or derived without SE, so they have no draws:

st_m <- ss3_stars(tv, component = "Natural mortality", years = 1974:2023, L = 10, nsim = 1000)
st_w <- ss3_stars(tv, component = "Weight-at-age (year effect)", years = 1974:2023, L = 10, nsim = 1000)
tab <- ss3_starstab(`d(t)` = st_d, `Recruitment deviation` = st_r, `Natural mortality` = st_m,
                    `Weight-at-age (year effect)` = st_w)
tab[is.na(P.shift.pm1), P.shift.pm1 := "no draws"]
knitr::kable(tab, col.names = c("series", "years", "shifts", "P(shift ±1) across draws",
                                "lag-1 autocorrelation", "P(AR(1) null >= shifts)"))

# The shift in recruitment in the mid-1980s is found in almost all draws, but in each series an
# AR(1) process without regimes gives as many shifts in most simulations (P > 0.7). Herring
# recruitment, M and weight-at-age are thus consistent with persistent, autocorrelated change
# rather than with distinct regimes. A shift in the last year or two (here d(t) in 2023) is the
# end effect of STARS: the test has few years to judge it, and it often disappears when another
# year is added.

# Regimes. Read the STARS shifts with the two probabilities: P(shift ±1) says whether the shift
# is robust to estimation error; P(AR(1) null >= shifts) says whether an autocorrelated series
# without regimes would give as many. A shift with a high P(shift) but a high P(null) shows
# persistence, not a regime; base projections on recent productivity (e.g. a recent period of
# recruitment) only if the shift is also plausible biologically. Smooth series (lag-1
# autocorrelation near 1, as M and weight-at-age here) are trends: STARS cuts them into steps.
# Shifts in the last years are end effects. Restrict the years to the period with estimated
# deviations.

####################################################################################################
# SEASON-, SEX- AND AREA-STRUCTURED MODELS
####################################################################################################

# The Stock Synthesis assessment of northern shrimp (*Pandalus borealis*) in Skagerrak and the
# Norwegian Deep (pra.27.3a4a, SS 3.30.22, 1970-2024) uses most of the structure SS3 offers: four
# seasons (spawning in season 1), two sexes with protandric hermaphroditism (born male, change to
# female), two areas (1: Skagerrak 3.a, 2: Norwegian Deep 4.a) with time-varying recruitment
# distribution, six area-specific fleets (Denmark, Norway, Sweden in each area) with retention
# and discards, and two surveys with sex-specific length compositions. F is reported as Fbar over
# ages 1-3 (Z - M) and the MSY benchmark is set to the F at B30%. The report and the SS3 input
# files ship with the package.

dir <- system.file("extdata", "pra.27.3a4a", package = "ss3diags2")
pra <- readRDS(file.path(dir, "pra.27.3a4a.rds"))
ss3_fleets(pra)

# ---- Observations by season, sex and area ----------------------------------------------------

# Because each fleet fishes in one area, the observations need no area split: the area is a
# property of the fleet.

ss3plot_catch(ss3_catch(pra), by = c("season", "area"))

lfp <- ss3_lencomp(pra)
ss3plot_comps(lfp, fit = ss3_lencomp(pra, what = "exp"), fleets = c("NORSURVEY3a", "NORSURVEY4a"), by = "unit")
ss3plot_resid(ss3_resid(pra, fleets = c("NORSURVEY3a", "NORSURVEY4a")), lhpar = ss3_lhpar(pra))

# ---- Selectivity, retention and the stock by area --------------------------------------------

ss3plot_sel(ss3_sel(pra), ret = ss3_sel(pra, "ret"))

ss3plot_byarea(ss3_byarea(pra))

# ---- Summary and status ----------------------------------------------------------------------

# The MSY benchmark is set to the F at B30%, so the targets are B30 and F30 and the catch
# reference is the yield at B30 (Y30):

ss3plot(pra, iters = 500, lag = 1)

# ---- F-at-age, partial F and F by area -------------------------------------------------------

# ss3_fa() returns F-at-age by fleet with the full structure (age, year, unit, season, area);
# F-at-age is on an annual scale within each season, and annual = TRUE sums the seasons weighted
# by their duration.

fa <- ss3_fa(pra)
ss3plot_fa(fa)

# Partial F splits the reported F (Fbar 1-3) among fleets, gears or countries by their catch in
# numbers over the F ages, so it adds up to F:

countries <- list(Denmark = c("DK3a", "DK4a"), Norway = c("NOR3a", "NOR4a"), Sweden = c("SWE3a", "SWE4a"))
ss3plot_partialF(ss3_partialF(pra, groups = countries))
ss3plot_partialF(ss3_partialF(pra), type = "line")

# Two notions of F by area. The partial F by area (groups = "area", method = "catch") is each
# area's share of the stock F and adds up to it. The F experienced by the fish in an area (method
# = "fbar", the Fbar of the fleets of that area) is the F of a stock by area; F's of different
# areas do not add up to the stock F when the stock is spread over the areas.

ss3plot_partialF(ss3_partialF(pra, groups = "area", method = "fbar"))

# ---- Stock by area ---------------------------------------------------------------------------

# ss3stk(area = TRUE) returns FLStocks with the stock and one FLStockR per area: SSB, recruitment
# and catch by area, and the F experienced in each area. Area reference points are
# approximations: B0 and R0 are the unfished values of the area, the B target is scaled by the
# area's share of B0 and the F target is that of the stock.

sa <- ss3stk(pra, area = TRUE)
ss3plot_trj(sa)

# ---- Partial impact of fleets ----------------------------------------------------------------

# ss3_impact() follows Wang et al. (2009): SSB is projected without fishing and with the fleet
# groups added one by one, so the impact of a group is the SSB it removes, and all impacts add up
# to the dynamic B0 minus SSB. It runs on the SS3 report without re-running SS3: annual total
# mortality from the SS3 numbers at age (seasons, areas and sexes pooled), fishing mortality $Z -
# M$ split among fleets by their catch at age, the SS3 spawning output at age and recruitment
# deviations, and each scenario starting from the initial equilibrium under the initial F of its
# fleets. The run with all fleets reproduces the SS3 SSB and the run without fishing the SS3
# dynamic B0:

imp <- ss3_impact(pra, groups = countries)
imp
ss3plot_impact(imp)
ss3plot_impact(imp, type = "prop")

# Approximations. When fleets are removed, movement, sex change and the timing within the year
# stay at their fitted values. The order in which the groups are added matters for the share of
# each group when the stock-recruit relationship is not flat; type = "remove" gives the loss of
# SSB caused by each group with all others fishing.

####################################################################################################
# FLR OUTPUTS
####################################################################################################

# | Output | Function | Class |
# | catch, discards by fleet | ss3_catch(), ss3_discards() | FLQuants |
# | indices | ss3_indices() | FLIndices (FLIndexBiomass) |
# | length, age compositions | ss3_lencomp(), ss3_agecomp() | FLQuants |
# | OSA / Pearson residuals | ss3_resid() | FLQuants |
# | life history | ss3_lhpar() | FLPar (unit by sex) |
# | selectivity, retention | ss3_sel() | FLQuants |
# | F-at-age by fleet | ss3_fa() | FLQuants (age, year, unit, season, area) |
# | partial F | ss3_partialF() | FLQuants (total F as attribute) |
# | stock by area | ss3_byarea(); ss3stk(area = TRUE) | FLQuants; FLStocks |
# | stock status | ss3stk() | FLStockR (@refpts) |
# | retrospective peels | ss3_retro() | FLStocks |
# | key quantities | ss3_flqs() | FLQuants |
# | MVLN draws | ss3mvln()$flqs, ss3_flqs(mvln) | FLQuants with iterations |

# long2flq(), long2flqs() and flqs2long() convert between the long tables and FLR objects. The
# stock objects work with FLRef and ggplotFL:

library(ggplotFL)
plot(ss3_flqs(ss3stk(ss3sma), c("SSB", "F", "Catch")))

# ---- MVLN draws as FLQuants with iterations --------------------------------------------------

# ss3mvln() returns the draws as FLQuants with one iteration per draw ($flqs): SSB, F,
# recruitment, catch, B/Btgt and F/Ftgt, and B/B0 and Catch/MSY where the reference points are
# reported. ss3_flqs() selects quantities from it, and ss3plot_flqs() plots the median with 50%
# and 90% bands, with the ratio panels named after the benchmark and a few single draws ("worms")
# if wanted:

mv <- ss3mvln(ss3sma, mc = 1000)              # joint MVLN draws
names(mv$flqs)
dim(mv$flqs$SSB)                              # 1000 iterations
ss3plot_flqs(ss3_flqs(mv, c("SSB", "F", "B/Btgt", "F/Ftgt")), worms = 5)   # 50% and 90% bands, 5 draws

# The year-by-year delta-MVLN draws (method = "annual") as FLQuants, for Pandalus with the B30
# and F30 targets, as single draws only (ci = FALSE), each in its own colour (worm.col = "grey"
# for grey) with transparency alpha (default 0.5):

mp <- ss3mvln(pra, mc = 1000, method = "annual")
ss3plot_flqs(ss3_flqs(mp, c("SSB", "Rec", "B/Btgt", "F/Ftgt")), worms = 100, ci = FALSE)

# The same FLQuants come from the stock with iterations, ss3_flqs(ss3stk(ss3sma, output =
# "iters")), and work with ggplotFL (plot(mv$flqs)).

####################################################################################################
# SUMMARY OF CHECKS AND FUNCTIONS
####################################################################################################

# | # | Check | Red flag | Action |
# | 1 | data (ss3plot_data, ss3plot_nsamp) | no contrast; conflicting indices; few samples | sensitivity runs; data weighting |
# | 2 | fits (ss3plot_indices, ss3plot_comps) | systematic misfit | conflicts between data; selectivity, catchability |
# | 2b | data weighting (ss3_francis, ss3plot_francis) | Francis weight far from 1 | adjust the variance adjustment; Dirichlet-multinomial |
# | 2c | sex ratios (ss3plot_sexratio) | observed share of females away from expected | sex-specific growth, M or selectivity |
# | 3 | residuals (ss3plot_resid, ss3plot_runs, ss3plot_jres) | failed runs test; residuals outside 3 sigma; RMSE > 30% | time-varying q, selectivity or growth |
# | 4 | retrospective (ss3_mohn, ss3plot_retro) | Mohn's rho outside -0.15 to 0.20 (short-lived: -0.22 to 0.30) | recent data; time-varying processes |
# | 5 | hindcast (ss3_hindcast, ss3plot_hcxval) | MASE > 1 | index without prediction skill |
# | 6 | status (ss3stk, ss3plot_kobe) | Kobe lag changes the quadrant | state the convention; show both |
# | 6b | dynamic B0 (ss3plot_dynb0) | dynamic B0 far from static B0; jumps in the end year | state the denominator; check end-year biology |
# | 7 | time-varying processes (ss3plot_tvdevs, ss3_stars, ss3_starstab) | shifts with high P(AR(1) null); shifts in the last years | treat as persistence, not regimes; restrict to years with estimated deviations |

# ---- Function reference ----------------------------------------------------------------------

# | Area | Functions |
# | Example data | ss3simple, ss3sma, retro.sma, aspm.sma, ss3phk, retro.phk, aspm.phk, extdata/pra.27.3a4a |
# | Observations | ss3_fleets(), ss3_catch(), ss3_discards(), ss3_indices(), ss3_lencomp(), ss3_agecomp() |
# | Model inputs | ss2jabba3(), ss2flicc(), ss3_lhpar() |
# | Observation plots | ss3plot_sexratio(), ss3plot_data(), ss3plot_catch(), ss3plot_indices(), ss3plot_comps(), ss3plot_nsamp(), ss3plot_growth(), ss3plot_ridges() |
# | Residuals | ss3_resid() (len, age, conditional age-at-length, size), ss3plot_resid(), ss3plot_caal(), ss3_runs(), ss3plot_runs(), ss3plot_jres(), ss3_iresid() |
# | Retro and hindcast | ss3_retro(), ss3_mohn(), ss3plot_retro(), ss3_hindcast(), ss3plot_hcxval() |
# | Data weighting | ss3_francis(), ss3plot_francis() |
# | Forecasts | ss3_fwd(), ss3plot_fwd(), ss3_fwdtable() |
# | Ensembles | ss3_ensemble(), ss3plot_ensemble() (ylim = for depleted stocks, also in ss3plot_trj(), ss3plot_retro()) |
# | OSA residual tests | ss3_osatest(), ss3plot_resid(test = TRUE) |
# | Model scorecard | ss3_scorecard(), ss3plot_scorecard() |
# | Ensemble forecasts and advice | ss3_fwdensemble(), ss3_fwdrisk(), ss3_catchopts(), ss3_k2sm() |
# | Status | ss3stk() (also with dynamic B0, dynB0 =; ss3plot_dynb0()), ss3mvln(), ss3_flqs(), ss3plot_flqs(), ss3plot(), ss3plot_trj(), ss3plot_kobe() |
# | Production | ss3_eqcurve(), ss3_spm(), ss3plot_production() |
# | Time-varying processes and regimes | ss3_tvdevs(), ss3plot_tvdevs() (stars = TRUE), ss3_procdev(), ss3plot_procdev(), ss3_stars(), ss3plot_stars(), ss3_starstab() |
# | Structure | ss3_sel(), ss3plot_sel(), ss3_byarea(), ss3plot_byarea(), ss3plot_sr() |
# | F and impact | ss3_fa(), ss3plot_fa(), ss3_partialF(), ss3plot_partialF(), ss3_impact(), ss3plot_impact() |
# | Utilities | long2flq(), long2flqs(), flqs2long(), theme_ss3(), ss3cols() |

