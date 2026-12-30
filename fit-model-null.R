#############################################################################
# Integrated blood lead (BLL) + mortality + reproduction model, HMC-ready, with a shared individual factor
#
# Self-contained: the full model is written below. Besides the data, the
# only file it sources is Reproduction-functions.R (data prep and the
# reproduction matrix functions) and MCMCvis.R.
#
# Files (all in /bsuscratch/brianrolek/caco-ipm/ unless noted):
#   data.rdata                 datl, constl (mortality + BLL data)
#   reproduction-data.csv      female-season data (Reproduction-data-manip.R)
#   Reproduction-functions.R   helper functions
#   MCMCvis.R
#   outputs/mortality-only-2026-11-30.rdata, outputs/blood-lead-2026-11-30.rdata
#                              preliminary runs, used ONLY for starting values
# Output: outputs/integrated-mort-repro-factor<0|1>-nexp-<date>.rdata (0/1 = est.factor)
#
# Reproduction uses the same latent blood lead as mortality: current BLL
# bl.mort.sc[r.i, r.t] and cumulative BLL cum.bl.sc[r.i, r.t], where r.i and
# r.t index the bird (row) and year (column) of datl$y.
#
# Shared individual factor: each bird's z.frail[i] loads on attempt
# probability (lambda.r > 0), nest survival (lambda.s), and the other-cause,
# lead and HPAI mortality hazards (one shared loading, lambda.m; including
# HPAI improved convergence of lambda.m). Switch off with est.factor <- 0.
#
# >>> NEXP: repeated lead exposure enters the other-cause and lead hazards
# (kappas[6], kappas[12]) as n.exp.sc, the scaled number of past years above
# the 27 ug/dL exposure threshold (sum of past p.exp), in place of
# prev.chel.sc (number of past chelations). Nearly every above-threshold year
# was chelated, so the data cannot separate the two; the exposure count does
# not depend on treatment decisions, so projections of treatment scenarios
# keep the cost of repeated poisoning.
#
# >>> BLOH: current-year blood lead is not used in the other-cause and HPAI
# hazards (the kappas[4] and kappas[8] terms are commented out; kappas[4]
# and kappas[8] are sampled from their priors only and should be ignored).
# The latent BLL is the annual peak: birds that die of
# non-lead causes partway through the year are often not tested at their
# peak, and the most poisoned birds are treated and held, so current-year
# BLL was spuriously protective (data check: the gradient in other-cause
# deaths disappeared when birds were binned on the previous year's BLL).
# Current-year BLL still drives lead exposure and lead mortality; chronic
# lead effects on other-cause mortality enter through cumulative BLL
# (kappas[7]) and past exposure years (kappas[6]), both through t - 1.
#
# >>> ANCHOR: the attempt loading lambda.r has an informative prior,
# log.lambda.r ~ N(log(0.5), sd = 0.5) (95% prior mass 0.19-1.33). With
# lambda.s near zero, lambda.r alone fixes the factor's sign; under the old
# N(0, 1) prior it could collapse toward 0, letting the factor, lambda.m and
# lambda.s flip sign together (two of six chains spent long stretches with
# lambda.m < 0; Rhat 1.23).
#
# >>> CHREF: in the lead hazard, chelated birds are the reference level and
# kappas[10] (main effect), kappas[14] (x current BLL) and kappas[15] (x
# cumulative BLL) apply to UNTREATED exposed birds, via untreated = 1 - chel
# (was a -1/+1 contrast). Exposed birds were nearly all chelated, so the old
# intercept and chelation contrast traded off (posterior correlation -0.66);
# now the intercept and kappas[11] describe treated exposed birds, which the
# data inform well, and the weakly informed untreated differences are isolated
# in kappas[10], [14] and [15]. chel.lhr[g] is the log hazard ratio of lead
# mortality, chelated vs. untreated, at each grid BLL with cumulative BLL at
# its centre. Signs differ from earlier fits: kappas[10] > 0 means untreated
# birds have the higher lead hazard.
#
# >>> RCENT: reproduction covariates are centred so the intercepts describe a
# typical breeding female: bred-before (bb) and hatch origin (wc) use the
# -1/+1 contrast centered.cat (intercept = midpoint of the two levels; the
# difference between levels is 2 x the coefficient), and current and
# cumulative BLL are centred at their mean over the female-seasons in the
# reproduction data (r.bl.ref, r.cum.ref; from observed BLLs). Previously the
# intercepts described first-time breeders with wc = 0 at the mortality model's
# BLL centre (median BLL of chelated bird-years), a rare combination, so they
# were weakly identified and traded off with the covariates (e.g. dE vs
# r.b.d.bb, r = -0.81). Fit and predictions are unchanged. Applies to attempt,
# egg and nestling survival, and nest detection.
#
# >>> RHOI: live HPAI diagnosis (rho.i) has a separate informative Beta prior
# for each outbreak year, read from data/rho-i-priors.csv (hpai-testing-rate.R):
# testing rates among survivors differed between years (27% vs 11%).
#
# >>> SPLIT7: deaths are classified by cause, and lead exposure of dead birds
# comes from the blood tests only (as for live birds). A bird exposed to both
# HPAI and lead that dies is assigned to its cause (HPAI -> state 5, lead ->
# state 6); state 7 is unused. Codes 7, 10 and 11 in y (deaths flagged as
# lead exposed) are recoded to 5, 8 and 9, and calc_po records other-cause
# deaths by HPAI status only. Before, the model's lead exposure (annual peak
# BLL > 27, ~70-85% of birds) had to match the lead flag at death; HPAI deaths
# without the flag (code 5) were nearly impossible for birds with high
# tests, and the PPC put ~9 of the 22 HPAI deaths in the lead group.
#
# >>> DFAIL: nests that fail at the egg stage have their own detection
# probability, r.dF (logit r.a.dE + r.b.dF + bred-before). Failed nests are
# recorded by the stage at which they failed, often from evidence found after
# failure (egg fragments), so they are "found at the egg stage" far more
# often than live egg-stage detection (r.dE) implies. With one shared
# detection the PPC underpredicted failed nests found (80 vs 56) and
# overpredicted undetected attempts (behaviour only: 17 vs 44).
# >>> RNOCUM: cumulative BLL is dropped from attempt (r.b.psi.cum) and nest
# survival (r.b.s.cum); both are sampled from their priors only and should be
# ignored. Current and cumulative BLL traded off (posterior correlations -0.64
# attempt, -0.51 nest survival) and gave opposite signs on attempt (current
# negative, cumulative positive). Cumulative BLL also tracks breeding history
# (birds feeding young forage more), so a positive effect would not be causal.
# Current BLL is kept. Cumulative BLL stays in the mortality hazards.
#
# >>> LREF: in the LEAD hazard, past exposure years and cumulative BLL are
# centred at their mean over exposed bird-years (observed BLL > 27 ug/dL):
# nexp.ref.L and cum.ref.L, on the scale of n.exp.sc and cum.bl.sc. The lead
# intercept then describes a typical exposed bird (was correlated r = 0.72
# with kappas[12]). Fit and predictions unchanged. The other-cause hazard
# keeps the all-bird-year centring.
# >>> LNOINT: the untreated x current BLL (kappas[14]) and untreated x
# cumulative BLL (kappas[15]) interactions are dropped from the lead hazard
# (prior only; ignore). kappas[15] traded off with kappas[13] (r = -0.74);
# kappas[14] rested on few untreated high-BLL birds, and lead deaths are not
# tied to the measured BLL of the death year (deaths-by-bll.R). Chelation is
# now one proportional effect, kappas[10]; chel.lhr is the same at every BLL.
#
# >>> PEXPLAG: last year's lead exposure enters the expected latent BLL as
# deltas[11] * p.exp[i, t - 1] (smoothed probability that last year's latent
# BLL was above 27 ug/dL). Treatment-independent lag replacing last year's
# chelation (deltas[10], now prior only; ignore). In a bird's first year the
# lag is 0: the first year is its release or hatch year, so it had no wild
# exposure the year before. Check its posterior correlation with phi.
#
# >>> VARPAR: the latent BLL variance is parameterised by what the data
# determine. sd.tot (total SD of a bird's deviation from its expected BLL)
# and p.ind (share of that variance that is permanent between birds) get
# priors; sd.ind = sd.tot * sqrt(p.ind) and the stationary AR(1) SD
# sd.marg = sd.tot * sqrt(1 - p.ind) are derived, and sd.pred =
# sd.marg * sqrt(1 - phi^2). phi ~ Beta(2, 2) on (0, 1): carry-over is
# positive, and the prior gently discourages both extremes. Before, phi,
# sd.pred and sd.ind traded off along a ridge with two modes (phi ~ 0.3 with
# a large individual effect; phi ~ 0.9 with sd.ind near 0). Within-bird
# correlations of observed BLL (0.20 at lag 1, falling to ~0 by lag 5)
# point between the two: moderate carry-over, small permanent part.
#
# >>> LINCAL: the field-test calibration is a straight line on the log
# scale, log field = log(27) - log.bias + beta.f * (log lab - log(27)), in
# place of the saturating curve. The data prep now pairs each year's field
# reading with the lab peak (within 14 days; PAIRFIELD in prepare-data.R).
# Lab and field tests that close in time follow a straight line
# (check-field-lab-pairs.R); the old curve levelled off near 30 ug/dL only
# because field and lab maxima often came from different events in the year.
# gamma.f is kept as the constant 0 so the check scripts still run.
#
# Changes to the mortality/BLL model are marked # >>> REPRO, # >>> FACTOR,
# # >>> NEXP, # >>> BLOH, # >>> ANCHOR, # >>> CHREF, # >>> RCENT, # >>> RHOI,
# # >>> SPLIT7, # >>> DFAIL, # >>> LREF, # >>> LNOINT, # >>> PEXPLAG and
# # >>> VARPAR and # >>> LINCAL.
#############################################################################

library('parallel')
library('nimble')
library('nimbleHMC')
#library('MCMCvis')
source("MCMCvis.R")
get.post <- function(x){ return(x$samples) }
print("global + reproduction")
#############################################################################
# Settings
#############################################################################
hmc.delta <- 0.9   # NUTS target acceptance rate; raise toward 0.95 if divergent
cpus <- 6

# Frailty on lead mortality: est.frail = 1 estimates its SD; 0 fixes it at
# sd.frail.fixed (0 = no frailty; 0.5 or 1 for sensitivity runs)
est.frail      <- 0
sd.frail.fixed <- 0

# Preferential sampling: 1 = estimate BLL effect on sampling, 0 = fix at 0
est.b.samp <- 1

# >>> FACTOR: shared individual factor linking reproduction and mortality.
# Each bird's z.frail[i] ~ N(0, 1) loads on attempt probability (lambda.r > 0,
# which fixes the sign: higher = breeds more), nest survival (lambda.s), and
# other-cause, lead and HPAI mortality hazards (lambda.m). lambda.m < 0:
# good breeders survive better; > 0: breeding costs survival.
# 1 = estimate the loadings; 0 = loadings fixed at 0 (no shared factor).
# Replaces the lead-only frailty, so keep est.frail = 0.
est.factor <- 1

# >>> t degrees of freedom for the FIELD-TEST measurement errors:
# Field readings are mostly precise but include occasional discrepant (mostly
# low) values, so their errors are t-distributed. est.nu.f = 1 estimates
# nu.f above nu.f.min; est.nu.f = 0 fixes it at nu.f.fixed. A floor above 2
# keeps the error variance finite. Latent BLL deviations are normal.
est.nu.f   <- 1
nu.f.fixed <- 4
nu.f.min   <- 2.5

# >>> REPRO: reproduction data and helper functions (same folder)
repro.data.file <- "/bsuscratch/brianrolek/caco-ipm/reproduction-data.csv"
source("/bsuscratch/brianrolek/caco-ipm/Reproduction-functions.R")   # prep_repro_hmm, buildObs, buildTrans,
# singleProb, repro_inits, repro_monitors

#############################################################################
# Data
#############################################################################
load("/bsuscratch/brianrolek/caco-ipm/data.rdata")

# Reassign y data so that blood lead and y data don't both contribute to 
# likelihood and result in over-precision
# Lead exposure in live birds is informed only by blood tests (BLL submodel),
# so live lead diagnoses are removed from y to avoid counting each test twice:
# 3 (alive, lead diagnosed) -> 1, 4 (alive, lead + HPAI diagnosed) -> 2.
# rho.i now applies to HPAI diagnosis only. Dead-bird diagnoses are unchanged.
datl$y[!is.na(datl$y) & datl$y == 3] <- 1
datl$y[!is.na(datl$y) & datl$y == 4] <- 2
constl$y.first[constl$y.first == 3] <- 1
constl$y.first[constl$y.first == 4] <- 2
# >>> SPLIT7: dead birds are classified by cause and HPAI status only. Lead
# exposure of dead birds, like live birds, comes from the blood tests (the
# "lead exposed" flag at death and the model's exposure, annual peak BLL
# above 27, are not the same thing). So:
#   7  (HPAI death, lead exposed)          -> 5 (HPAI death)
#   10 (other-cause death, lead exposed)   -> 8 (other-cause death)
#   11 (other-cause death, HPAI + lead)    -> 9 (other-cause death, HPAI exposed)
# calc_po maps the model's states 10 and 11 to codes 8 and 9 to match.
print(table(datl$y[datl$y %in% 5:11]))   # check: dead codes before recoding
datl$y[!is.na(datl$y) & datl$y == 7]  <- 5
datl$y[!is.na(datl$y) & datl$y == 10] <- 8
datl$y[!is.na(datl$y) & datl$y == 11] <- 9

# preliminary mortality run, used ONLY for starting values
m.env <- new.env()
load("/bsuscratch/brianrolek/caco-ipm/outputs/mortality-only-2026-11-30.rdata", envir = m.env)
post.mort <- lapply(m.env$post, get.post)
mort.post <- MCMCpstr(post.mort, type = "chains")
rm(m.env)

m.env2 <- new.env()
load("/bsuscratch/brianrolek/caco-ipm/outputs/blood-lead-2026-11-30.rdata", envir = m.env2)
post.bl <- lapply(m.env2$post, get.post)
bl.post <- MCMCpstr(post.bl, type = "chains")
rm(m.env2)

nind <- constl$nind; nyr <- constl$nyr; first <- constl$first
constl$nD <- 11   # deltas (BLL submodel); >>> PEXPLAG: deltas[11] = last year's exposure
constl$nK <- 16   # kappas (mortality)
constl$nP <- 4    # temporal REs: mO, mL, recovery r, dead diagnosis rho.m
constl$est.b.samp <- est.b.samp
constl$N.avail    <- length(datl$samp)

# ---- HMC: censoring zero-data; ceiling and dinterval indicators unused ----
datl$ceiling.constraint <- NULL
datl$censored.high <- NULL
datl$censored.low  <- NULL
datl$zero.high <- rep(0, constl$N.high)
datl$jac.high  <- rep(0, constl$N.high)
datl$zero.low  <- rep(0, constl$N.low)
datl$jac.low   <- rep(0, constl$N.low)

# ---- Mortality constants ----
constl$log.thresh <- log(27)  # 27 ug/dL lab scale = 15 ug/dL field test x 1.8
constl$s.exp      <- 0.1      # smoothing of the exposure threshold
# HPAI switched on from the y data: an HPAI code (2 alive diagnosed; 5, 7, 9,
# 11 HPAI-related deaths) in column t comes from the transition out of
# column t - 1, so HPAI is on in the column before each one. Uses the
# recoded y (no 4s).
hp.cols <- which(colSums(matrix(datl$y %in% c(2, 5, 7, 9, 11), nrow = nrow(datl$y))) > 0)
constl$hpai.on <- as.numeric(1:nyr %in% (hp.cols - 1))
print(colnames(datl$y)[constl$hpai.on == 1])   # check: the outbreak years

# >>> RHOI: year-specific informative priors on rho.i (probability an
# HPAI-exposed survivor is diagnosed alive) from hpai-testing-rate.R:
# testing rate among survivors x targeting x serology sensitivity.
# Rows are matched to the outbreak years by year, not by order.
rho.prior.file <- "/bsuscratch/brianrolek/caco-ipm/rho-i-priors.csv"   # >>> CHECK: path
rho.pr <- read.csv(rho.prior.file)
hp.on  <- which(constl$hpai.on == 1)                       # outbreak transitions t -> t + 1
hp.yr  <- as.integer(gsub("[^0-9]", "", colnames(datl$y)[hp.on + 1]))   # outbreak years
if (!all(hp.yr %in% rho.pr$year))
  stop("no rho.i prior for outbreak year(s): ", paste(setdiff(hp.yr, rho.pr$year), collapse = ", "))
rho.pr <- rho.pr[match(hp.yr, rho.pr$year), ]
constl$nRho    <- length(hp.on)
constl$rho.k   <- rep(1, nyr - 1)                          # prior index for each transition;
constl$rho.k[hp.on] <- seq_along(hp.on)                    #   irrelevant outside outbreaks
constl$a.rho.i <- rho.pr$a
constl$b.rho.i <- rho.pr$b
print(rho.pr[, c("year", "a", "b", "mean", "lo95", "hi95")])   # check
constl$hmm.len    <- as.integer(nyr - first)   # years in each bird's HMM
constl$est.frail      <- est.frail
constl$sd.frail.fixed <- sd.frail.fixed
constl$est.nu.f   <- est.nu.f
constl$nu.f.fixed <- nu.f.fixed
constl$nu.f.min   <- nu.f.min
constl$est.factor <- est.factor            # >>> FACTOR

# >>> Centering/scaling constants from the OBSERVED BLLs
# (lab scale, log). Lab values are used where available, otherwise field
# values x 1.8; censored tests are set at their limit. These constants only
# define the reference point and units of the mortality kappas.
obs.lbl <- matrix(NA, nind, nyr)
obs.lbl[cbind(constl$indiv.ind.l, constl$time.ind.l)] <- log(constl$T.low  * 1.8)
obs.lbl[cbind(constl$indiv.ind.h, constl$time.ind.h)] <- log(constl$T.high * 1.8)
obs.lbl[cbind(constl$f.indiv.ind, constl$f.time.ind)] <- log(datl$field.blood.lead.long * 1.8)
obs.lbl[cbind(constl$l.indiv.ind, constl$l.time.ind)] <- log(datl$lab.blood.lead.long)

# >>> Field values enter the model on the log scale (t-distributed errors).
# The raw values are no longer data in the model; the check scripts recover
# them as exp(log.field).
datl$log.field <- log(datl$field.blood.lead.long)
datl$field.blood.lead.long <- NULL

# current BLL: centered at the median observed BLL of chelated bird-years
constl$bl.center <- median(obs.lbl[constl$chel == 1], na.rm = TRUE) # >>> CHECK: or log(chelation cutoff)
constl$bl.scale  <- sd(obs.lbl, na.rm = TRUE)

# cumulative BLL through the previous year: unmonitored years filled with
# the overall median, for centering purposes only
fill.lbl <- obs.lbl
fill.lbl[is.na(fill.lbl)] <- median(obs.lbl, na.rm = TRUE)
cum.mn <- matrix(NA, nind, nyr)
for (i in 1:nind) {
  cum.mn[i, first[i]] <- 0
  for (t in (first[i] + 1):nyr) cum.mn[i, t] <- cum.mn[i, t - 1] + exp(fill.lbl[i, t - 1])
}
constl$cum.center <- mean(log(1 + cum.mn), na.rm = TRUE)
constl$cum.scale  <- sd(log(1 + cum.mn), na.rm = TRUE)

# >>> NEXP: past exposure years through the previous year (same filled
# matrix), for centering/scaling n.exp only. Replaces prev.chel.sc.
n.exp.mn <- matrix(NA, nind, nyr)
for (i in 1:nind) {
  n.exp.mn[i, first[i]] <- 0
  for (t in (first[i] + 1):nyr)
    n.exp.mn[i, t] <- n.exp.mn[i, t - 1] + (fill.lbl[i, t - 1] > constl$log.thresh)
}
constl$nexp.center <- mean(n.exp.mn, na.rm = TRUE)
constl$nexp.scale  <- sd(n.exp.mn, na.rm = TRUE)
constl$prev.chel.sc <- NULL                # no longer used

# >>> LREF: centring points for the lead hazard: mean scaled past exposure
# years and cumulative BLL over exposed bird-years (observed BLL > 27)
expo <- !is.na(obs.lbl) & obs.lbl > constl$log.thresh
constl$nexp.ref.L <- mean(((n.exp.mn - constl$nexp.center) / constl$nexp.scale)[expo], na.rm = TRUE)
constl$cum.ref.L  <- mean(((log(1 + cum.mn) - constl$cum.center) / constl$cum.scale)[expo], na.rm = TRUE)
print(c(nexp.ref.L = constl$nexp.ref.L, cum.ref.L = constl$cum.ref.L))   # check

# number of blood tests per year (lab, field, and censored)
n.tests <- tabulate(c(constl$l.time.ind, constl$f.time.ind,
                      constl$time.ind.h, constl$time.ind.l), nbins = constl$nyr)
t0 <- min(which(n.tests >= 10))          # first well-sampled year; >>> CHECK the threshold
if (t0 > 1) {
  constl$year[1:(t0 - 1)]  <- constl$year[t0]    # hold the year effect constant before testing
  constl$year2[1:(t0 - 1)] <- constl$year2[t0]
}

# BLL values (ug/dL, lab scale) at which to report the chelation effect
bl.grid <- c(27, 50, 100, 200, 400, 600, 800, 1000, 1500) 
constl$nG <- length(bl.grid)
constl$bl.grid.sc <- (log(bl.grid) - constl$bl.center) / constl$bl.scale

# >>> SPEED: latent BLL deviations only for bird-years when the bird was alive.
# After death a bird is known to be dead (detection is perfect), so a
# deviation there has no data and would only be sampled from its prior.
# Alive-year deviations are kept in one vector (z.vec); zid[i, t] gives each
# bird-year's position in it. Post-death (and pre-first) bird-years point to
# an extra element fixed at 0, so their deviation just decays as
# phi * previous deviation.
last.alive <- sapply(1:nind, function(i) max(first[i], which(datl$y[i, ] %in% 1:2)))
alive.bl <- outer(1:nind, 1:nyr, function(i, t) t >= first[i] & t <= last.alive[i])
constl$Nz <- sum(alive.bl)
zid <- matrix(constl$Nz + 1, nind, nyr)          # default: the fixed-zero element
zid[alive.bl] <- seq_len(constl$Nz)              # alive bird-years, column-major order
constl$zid <- zid

#############################################################################
# >>> REPRO: reproduction data, indexed into the mortality matrices
# One row per female-season (built by Reproduction-data-manip.R from the
# same datl/constl). r.i and r.t are each row's bird (row of datl$y) and
# year (column of datl$y), so reproduction can use bl.mort.sc[r.i, r.t].
#############################################################################
stopifnot(!is.null(rownames(datl$y)), !is.null(colnames(datl$y)))
repro.dat <- read.csv(repro.data.file)
h <- prep_repro_hmm(repro.dat,
                    bird_levels = rownames(datl$y),
                    year_levels = as.numeric(substr(colnames(datl$y), 2, 5)),
                    plugin_bll = FALSE)   # latent BLL used instead of bl_sc / cum_sc
# every reproduction row must be a known female, in or after her first year
if (any(is.na(datl$sex[h$constants$r.i]) | datl$sex[h$constants$r.i] != 0))
  stop("reproduction birds that are not known females in datl$sex: ",
       paste(unique(h$table$bird_id[is.na(datl$sex[h$constants$r.i]) |
                                      datl$sex[h$constants$r.i] != 0]), collapse = ", "))
if (any(h$constants$r.t < first[h$constants$r.i]))
  stop("reproduction rows before the bird's first year in the mortality model")
# names must not clash with the mortality model's
stopifnot(!any(names(h$constants) %in% names(constl)),
          !any(names(h$data) %in% names(datl)))
h$constants$r.bl <- NULL                 # plug-in BLL not used: latent BLL instead
h$constants$r.cum <- NULL                # same for cumulative BLL
constl <- c(constl, h$constants)
datl   <- c(datl, h$data)
repro.meta <- h$table                    # reproduction data as used

# >>> RCENT: centring points for BLL in the reproduction submodel: mean scaled
# current and cumulative BLL over the female-seasons, from observed BLLs
# (unmonitored years filled with the overall median, as for cum.center)
r.bl.obs  <- (fill.lbl[cbind(constl$r.i, constl$r.t)] - constl$bl.center) / constl$bl.scale
r.cum.obs <- (log(1 + cum.mn[cbind(constl$r.i, constl$r.t)]) - constl$cum.center) / constl$cum.scale
constl$r.bl.ref  <- mean(r.bl.obs, na.rm = TRUE)
constl$r.cum.ref <- mean(r.cum.obs, na.rm = TRUE)
stopifnot(all(constl$r.bb %in% 0:1), all(constl$r.wc %in% 0:1))


#############################################################################
# Functions that build the transition (px) and observation (po) matrices
# in one step (identical to the original element-by-element formulas).
# Loop indices are excluded from AD so they stay integers.
#############################################################################
calc_px <- nimbleFunction(
  run = function(hH = double(0), hL = double(0),
                 mO = double(0), mH = double(0), mL = double(0)) {
    returnType(double(2))
    P <- matrix(0, nrow = 12, ncol = 12)
    aH <- exp(-hH); eH <- 1 - aH        # avoid / experience severe HPAI exposure
    aL <- exp(-hL); eL <- 1 - aL        # avoid / experience lead exposure
    sO   <- exp(-mO)                    # survive other causes
    sHO  <- exp(-(mH + mO))             # survive HPAI + other
    sLO  <- exp(-(mL + mO))             # survive lead + other
    sHLO <- exp(-(mH + mL + mO))        # survive all three
    v <- numeric(12)
    v[1]  <- aH * aL * sO
    v[2]  <- eH * aL * sHO
    v[3]  <- aH * eL * sLO
    v[4]  <- eH * eL * sHLO
    dHLO <- eH * eL * (1 - sHLO) / (mO + mL + mH)   # >>> SPLIT7: exposed to both, per unit hazard
    v[5]  <- eH * aL * (1 - sHO)  * (mH / (mO + mH)) + dHLO * mH   # HPAI death
    v[6]  <- aH * eL * (1 - sLO)  * (mL / (mO + mL)) + dHLO * mL   # lead death
    v[7]  <- 0                                                     # >>> SPLIT7: unused
    v[8]  <- aH * aL * (1 - sO)
    v[9]  <- eH * aL * (1 - sHO)  * (mO / (mO + mH))
    v[10] <- aH * eL * (1 - sLO)  * (mO / (mO + mL))
    v[11] <- dHLO * mO
    v[12] <- 0
    for (r in 1:4) {                    # alive states share the same row
      for (c in 1:12) { P[r, c] <- v[c] }
    }
    for (r in 5:12) { P[r, 12] <- 1 }   # dead states move to state 12
    return(P)
  }, buildDerivs = list(run = list(ignore = c("r", "c"))))

calc_po <- nimbleFunction(
  run = function(p = double(0), rho.i = double(0),
                 r1 = double(0), r2 = double(0), rho.m = double(0)) {
    returnType(double(2))
    O <- matrix(0, nrow = 12, ncol = 13)
    # Alive states. Live lead exposure is never "diagnosed" in y (it enters
    # through the blood tests), so lead-exposed birds are observed as
    # undiagnosed, or as HPAI-diagnosed if also HPAI exposed.
    O[1, 1] <- p                        # unexposed
    O[2, 1] <- p * (1 - rho.i)          # HPAI exposed
    O[2, 2] <- p * rho.i
    O[3, 1] <- p                        # lead exposed
    O[4, 1] <- p * (1 - rho.i)          # lead + HPAI exposed
    O[4, 2] <- p * rho.i
    for (s in 1:4) { O[s, 13] <- 1 - p }
    for (s in 5:7) {                    # dead, recovery type 1
      O[s, s]  <- r1 * rho.m
      O[s, 12] <- r1 * (1 - rho.m)
      O[s, 13] <- 1 - r1
    }
    for (s in 8:11) {                   # dead, recovery type 2
      O[s, 12] <- r2 * (1 - rho.m)
      O[s, 13] <- 1 - r2
    }
    # >>> SPLIT7: other-cause deaths are recorded by HPAI status only
    O[8, 8]  <- r2 * rho.m              # other cause, no HPAI
    O[9, 9]  <- r2 * rho.m              # other cause, HPAI exposed
    O[10, 8] <- r2 * rho.m              # other cause, lead exposed -> code 8
    O[11, 9] <- r2 * rho.m              # other cause, HPAI + lead  -> code 9
    O[12, 13] <- 1
    return(O)
  }, buildDerivs = list(run = list(ignore = c("s"))))

#############################################################################
# Model inputs: see the mortality script for the full list of datl/constl
# objects. >>> REPRO adds the r.* constants and data from prep_repro_hmm()
# (documented in Reproduction-functions.R).
#############################################################################
# x from MCMCpstr(..., type = "chains"): scalar -> vector of draws,
# vector -> [p, iter] matrix, matrix -> [r, c, iter] array
k <- 1500
draw <- function(x, k) {
  d <- dim(x)
  if (is.null(d)) x[k] else if (length(d) == 2) x[, k] else x[, , k]
}
zb <- array(runif(nind * nyr, -0.1, 0.1), dim = c(nind, nyr))
#zb <- draw(bl.post$z.bl, k)

inits.func <- function(bl.post, mort.post, k) {
  c(list(
    # ---- BLL submodel ----
    mu.blood.lead = draw(bl.post$mu.blood.lead, k),
    sd.l.lead = draw(bl.post$sd.l.lead, k),
    sd.f.lead = 0.3,              # >>> t scale for field errors; well below the old normal SD (~0.8)
    # >>> VARPAR: sd.tot, p.ind and phi replace sd.pred, sd.ind and phi
    sd.tot = 0.8, p.ind = 0.2, phi = 0.6,
    log.bias = log(1.6),          # >>> LINCAL: lab/field ratio at 27 ug/dL (close pairs)
    log.beta.f  = log(0.9),       # >>> LINCAL: slope on the log scale (close pairs: near 1)
    nu.raw = 4,                   # >>> field-error df: nu.f = nu.f.min + 4 = 6.5 when estimated
    d.one = draw(bl.post$d.one, k),
    z.ind = rnorm(nind, 0, 0.1),
    deltas = c(draw(bl.post$deltas, k), 0)[1:constl$nD],   # >>> PEXPLAG: deltas[11] starts at 0
    z.vec = zb[alive.bl],         # >>> SPEED: alive bird-years only (was z.bl)
    u.high = rep(log(0.5), constl$N.high),
    u.low  = rep(log(0.5), constl$N.low),
    p.a.samp = plogis(draw(bl.post$a.samp, k)),
    b.samp.raw = draw(bl.post$b.samp, k),
    sd.yr.samp = draw(bl.post$sd.yr.samp, k),
    z.yr.samp = rnorm(nyr, 0, 0.1),
    # ---- shared ----
    psi.sex = draw(bl.post$psi.sex, k),
    sex = ifelse(is.na(datl$sex),
                 rbinom(n = length(datl$sex), size = 1, prob = 0.5), NA),
    # ---- mortality ----
    mus = draw(mort.post$mus, k),
    mu.rho.i = rep(draw(mort.post$mu.rho.i, k), constl$nRho),   # >>> RHOI: one per outbreak year
    mu.rho.m = draw(mort.post$mu.rho.m, k),
    mu.r = draw(mort.post$mu.r, k),
    kappas = rep(0, constl$nK),
    sds.time = draw(mort.post$sds.time, k),
    Ustar = draw(mort.post$Ustar, k),
    z.score = draw(mort.post$z.score, k),
    sd.frail.est = runif(1, 0.2, 1),   # not from the prelim run: its sd.frail was fixed at 0, and a 0 start stalls HMC
    z.frail = rnorm(nind, 0, 0.1),
    # >>> FACTOR loadings
    log.lambda.r = log(0.5), lambda.s.raw = 0, lambda.m.raw = 0
  ),
  # >>> REPRO: reproduction starting values (r.* nodes)
  repro_start(constl$r.nyr))
}

# >>> REPRO: optional starting values from a standalone reproduction run
# (Reproduction-model.R output). NULL = generic values from repro_inits().
# Each chain starts from a different random posterior draw; parameters that
# are missing from that run or differ in size keep the generic values (the
# year effects r.z.yr are not monitored, so they always do).
repro.init.file <- NULL   # e.g. "outputs/reproduction-hmm-2026-12-10.rdata"
repro.draws <- NULL
if (!is.null(repro.init.file)) {
  r.env <- new.env()
  load(repro.init.file, envir = r.env)
  repro.draws <- do.call(rbind, lapply(r.env$post, function(p) as.matrix(p$samples)))
  rm(r.env)
}
repro_start <- function(nyr) {
  v <- repro_inits(nyr)
  if (is.null(repro.draws)) return(v)
  row <- repro.draws[sample(nrow(repro.draws), 1), ]
  for (nm in names(v)) {
    cols <- grep(paste0("^", gsub(".", "\\.", nm, fixed = TRUE), "(\\[|$)"), names(row))
    if (length(cols) == length(v[[nm]])) v[[nm]][] <- row[cols]
  }
  v
}

set.seed(1)
seeds <- sample(1:1000000, size = cpus, replace = FALSE)
par_info <- list()
for (i in 1:cpus) {
  par_info[[i]] <- list(seed = seeds[i], 
                        inits = inits.func(bl.post, mort.post, k))
}

#############################################################################
# Model: mortality/BLL (unchanged) + reproduction
#############################################################################
mycode <- nimbleCode({
  ###################################################
  # Priors: shared
  ###################################################
  centered.cat[1:2] <- c(-1, 1) # sum-to-zero contrasts (constant indices only)
  psi.sex ~ dbeta(1, 1)          
  for (i in 1:nind) { sex[i] ~ dbern(psi.sex) }
  
  ###################################################
  # Priors: BLL submodel
  ###################################################
  sd.f.lead ~ dexp(1)                  # >>> field measurement error scale (t-distributed)
  sd.l.lead ~ dexp(1)                  # measurement noise, lab BL
  # >>> VARPAR: sd.pred is derived below (was sd.pred ~ dexp(1))
  mu.blood.lead ~ dunif(-4, 8)       # mean log BLL
  log.bias ~ dnorm(log(1.8), sd = 0.5) # field-test bias (log lab/field ratio at 27 ug/dL)
  # >>> Field calibration curve (see mortality script for details)
  log.beta.f  ~ dnorm(0, sd = 0.5)     # beta.f = 1 at the prior center
  beta.f      <- exp(log.beta.f)       # slope at threshold, always > 0
  gamma.f     <- 0                     # >>> LINCAL: no curvature (straight line)
  for (dd in 1:nD) { deltas[dd] ~ dnorm(0, sd = 3) }
  
  # >>> VARPAR: variance of the latent BLL deviations, parameterised by what
  # the data determine (total SD) and how it splits (permanent share, phi)
  sd.tot ~ dexp(1)                     # total SD of deviations from expected BLL
  p.ind  ~ dbeta(1, 1)                 # share of that variance permanent between birds
  sd.ind  <- sd.tot * sqrt(p.ind)      # individual effect SD
  sd.marg <- sd.tot * sqrt(1 - p.ind)  # stationary AR(1) SD
  phi ~ dbeta(2, 2)                    # AR(1) carry-over, 0-1 (was dunif(-1, 1))
  sd.pred <- sd.marg * sqrt(1 - phi^2) # AR innovation SD (derived)
  
  # >>> Field-test measurement errors are t-distributed
  nu.raw ~ dgamma(2, 0.1)              # only informs nu.f when est.nu.f = 1
  nu.f <- est.nu.f * (nu.f.min + nu.raw) + (1 - est.nu.f) * nu.f.fixed
  
  # SPEED: deviations for alive bird-years only; element Nz + 1 is fixed at 0
  for (kz in 1:Nz) {
    z.vec[kz] ~ dnorm(0, sd = 1)
    zfull[kz] <- z.vec[kz]
  }
  zfull[Nz + 1] <- 0
  
  # >>> VARPAR: sd.ind is derived above (was sd.ind ~ dexp(1))
  for (i in 1:nind) {
    z.ind[i] ~ dnorm(0, sd = 1)
    ind.eff[i] <- sd.ind * z.ind[i]
  }
  # >>> VARPAR: sd.tot is a parameter above (was sqrt(sd.ind^2 + sd.marg^2))
  
  d.one ~ dnorm(0, sd = 1)             # single-occasion blood sampling offset
  
  ###################################################
  # Priors: mortality
  ###################################################
  p <- 1 # detection is perfect, y matrix confirms no gaps
  for (par in 1:4) {
    mus[par] ~ dgamma(1, 1)
    l.mus[par] <- log(mus[par])
  }
  for (kr in 1:nRho) {                 # >>> RHOI: live HPAI diagnosis probability,
    mu.rho.i[kr] ~ dbeta(a.rho.i[kr], b.rho.i[kr])   # one per outbreak year (informative)
  }
  mu.rho.m ~ dbeta(1, 1)
  l.mu.rho.m <- logit(mu.rho.m)
  for (cause in 1:2) {
    mu.r[cause] ~ dbeta(1, 1)
    l.mu.r[cause] <- logit(mu.r[cause])
  }
  for (kk in 1:nK) { kappas[kk] ~ dnorm(0, sd = 3) }
  
  
  # individual frailty on lead mortality (non-centered)
  sd.frail.est ~ dexp(1)                        # frailty SD (when estimated)
  sd.frail <- est.frail * sd.frail.est + (1 - est.frail) * sd.frail.fixed
  for (i in 1:nind) {
    z.frail[i] ~ dnorm(0, sd = 1)
    frail[i] <- sd.frail * z.frail[i]
  }
  
  # >>> FACTOR: loadings of the shared individual factor z.frail[i]
  log.lambda.r ~ dnorm(log(0.5), sd = 0.5)     # >>> ANCHOR (see header)
  lambda.r <- est.factor * exp(log.lambda.r)   # attempt loading (> 0)
  lambda.s.raw ~ dnorm(0, sd = 1)
  lambda.s <- est.factor * lambda.s.raw        # nest-survival loading
  lambda.m.raw ~ dnorm(0, sd = 1)
  lambda.m <- est.factor * lambda.m.raw        # other-cause and lead mortality loading
  
  # temporal REs: eps[1,] mO, eps[2,] mL, eps[3,] recovery r, eps[4,] rho.m
  for (jj in 1:nP) { sds.time[jj] ~ dexp(1) }
  R[1:nP, 1:nP] <- t(Ustar[1:nP, 1:nP]) %*% Ustar[1:nP, 1:nP]
  Ustar[1:nP, 1:nP] ~ dlkj_corr_cholesky(eta = 1.1, p = nP)
  for (t in 1:(nyr - 1)) {
    eps[1:nP, t] <- diag(sds.time[1:nP]) %*% t(Ustar[1:nP, 1:nP]) %*% z.score[1:nP, t]
    for (jj in 1:nP) { z.score[jj, t] ~ dnorm(0, sd = 1) }
  }
  
  ###########################
  # Latent BLL (annual pre-treatment peak, log lab scale)
  ###########################
  for (i in 1:nind) {
    # ---- First time interval ----
    mu.pred[i, first[i]] <- mu.blood.lead +
      # deltas[1] * (2 * sex[i] - 1) +                 # sex
      # deltas[2] * age.sc[i, first[i]] +                  # age (shared curve)
      # deltas[3] * (2 * sex[i] - 1) * age.sc[i, first[i]] + # sex x linear age
      # deltas[4] * age.sc2[i, first[i]] +                 # age^2 (shared)
      # deltas[5] * age.sc3[i, first[i]] +                 # age^3 (shared)
      # deltas[6] * year[first[i]] +
      # deltas[7] * year2[first[i]] +
      deltas[8] * ffd[i, first[i]] +
      # deltas[9] * centered.cat[wc[i] + 1] +
      #deltas[10] * centered.cat[pchel[i, first[i]] + 1] +
      # >>> PEXPLAG: deltas[11] * 0 in the first year (no wild exposure the year before)
      ind.eff[i]
    
    e.bl[i, first[i]] <- sd.marg * zfull[zid[i, first[i]]]   # stationary first year
    mu.bl[i, first[i]] <- mu.pred[i, first[i]] + e.bl[i, first[i]]
    mu.obs[i, first[i]] <- mu.bl[i, first[i]] + d.one * one.occ[i, first[i]]
    
    # ---- Later time points ----
    for (t in (first[i] + 1):nyr) {
      mu.pred[i, t] <- mu.blood.lead +
        # deltas[1] * (2 * sex[i] - 1) +                 # sex
        # deltas[2] * age.sc[i, t] +                  # age (shared curve)
        # deltas[3] * (2 * sex[i] - 1) * age.sc[i, t] + # sex x linear age
        # deltas[4] * age.sc2[i, t] +                 # age^2 (shared)
        # deltas[5] * age.sc3[i, t] +                 # age^3 (shared)
        # deltas[6] * year[t] +
        # deltas[7] * year2[t] +
        deltas[8] * ffd[i, t] +
        # deltas[9] * centered.cat[wc[i] + 1] +
        #deltas[10] * centered.cat[pchel[i, t] + 1] +
        #deltas[11] * p.exp[i, t - 1] +              # >>> PEXPLAG: last year's exposure
        ind.eff[i]
      
      # AR(1) residual; after death zfull[zid] = 0, so it just decays
      e.bl[i, t] <- phi * e.bl[i, t - 1] + sd.pred * zfull[zid[i, t]]
      mu.bl[i, t] <- mu.pred[i, t] + e.bl[i, t]
      mu.obs[i, t] <- mu.bl[i, t] + d.one * one.occ[i, t]
    } # t
    
    # ---- Derived BLL quantities, used by both submodels ----
    for (t in first[i]:nyr) {
      mu.cap[i, t]        <- 0.5 * (mu.bl[i, t] + log(2000) -
                                      sqrt((mu.bl[i, t] - log(2000))^2 + 0.01))
      blood.lead[i, t]    <- exp(mu.cap[i, t])
      blood.lead.sc[i, t] <- (mu.bl[i, t] - mu.blood.lead) / sd.tot  # linear, can't overflow
      bl.mort.sc[i, t]    <- (mu.cap[i, t] - bl.center) / bl.scale
    }
    # cumulative BLL through the PREVIOUS year (mortality)
    cum.bl[i, first[i]] <- 0
    for (t in (first[i] + 1):nyr) {
      cum.bl[i, t] <- cum.bl[i, t - 1] + blood.lead[i, t - 1]
    }
    for (t in first[i]:nyr) {
      cum.bl.sc[i, t] <- (log(1 + cum.bl[i, t]) - cum.center) / cum.scale # add one to prevent log(0)
    }
    # >>> NEXP: past exposure years through the PREVIOUS year, from the
    # smoothed exposure probability (differentiable for HMC; p.exp is
    # defined in the mortality loop for t = first[i]:(nyr - 1))
    n.exp[i, first[i]] <- 0
    for (t in (first[i] + 1):nyr) {
      n.exp[i, t] <- n.exp[i, t - 1] + p.exp[i, t - 1]
    }
    for (t in first[i]:nyr) {
      n.exp.sc[i, t] <- (n.exp[i, t] - nexp.center) / nexp.scale
    }
  } # i
  
  ###########################
  # BLL observation models
  ###########################
  # ---- Preferential sampling ----
  p.a.samp ~ dbeta(1, 1)
  a.samp <- logit(p.a.samp)
  b.samp.raw ~ dnorm(0, sd = 1)
  b.samp <- est.b.samp * b.samp.raw
  sd.yr.samp ~ dexp(1)
  for (t in 1:nyr) {
    z.yr.samp[t] ~ dnorm(0, sd = 1)
    yr.samp[t] <- sd.yr.samp * z.yr.samp[t]
  }
  for (k in 1:N.avail) {
    logit(p.samp[k]) <- a.samp + b.samp * blood.lead.sc[av.i[k], av.t[k]] + yr.samp[av.t[k]]
    samp[k] ~ dbern(p.samp[k])
  }
  
  # ---- BLL Measurements (max pre-treatment occasion) ----
  for (ll in 1:Nl) {
    lab.blood.lead.long[ll] ~ dlnorm(mu.obs[l.indiv.ind[ll], l.time.ind[ll]],
                                     sdlog = sd.l.lead)
  }
  for (mm in 1:Nf) {
    mu.f[mm] <- log.thresh - log.bias + beta.f *              # >>> LINCAL
      (mu.obs[f.indiv.ind[mm], f.time.ind[mm]] - log.thresh)
    log.field[mm] ~ dt(mu = mu.f[mm], sigma = sd.f.lead, df = nu.f)
  }
  # ---- Censored field tests (exact reparameterization to enable HMC) ----
  for (jj in 1:N.high) {
    u.high[jj] ~ dflat()
    v.high[jj] <- log(T.high) + exp(u.high[jj])
    mu.fh[jj] <- log.thresh - log.bias + beta.f *             # >>> LINCAL
      (mu.obs[indiv.ind.h[jj], time.ind.h[jj]] - log.thresh)
    zero.high[jj] ~ dt(mu = v.high[jj] - mu.fh[jj], sigma = sd.f.lead, df = nu.f)
    jac.high[jj] ~ dexp(rate = exp(u.high[jj]))
    t.high[jj] <- exp(v.high[jj])
  }
  for (nn in 1:N.low) {
    u.low[nn] ~ dflat()
    v.low[nn] <- log(T.low) - exp(u.low[nn])
    mu.fl[nn] <- log.thresh - log.bias + beta.f *             # >>> LINCAL
      (mu.obs[indiv.ind.l[nn], time.ind.l[nn]] - log.thresh)
    zero.low[nn] ~ dt(mu = v.low[nn] - mu.fl[nn], sigma = sd.f.lead, df = nu.f)
    jac.low[nn] ~ dexp(rate = exp(u.low[nn]))
    t.low[nn] <- exp(v.low[nn])
  }
  
  ###########################
  # Mortality: derived chelation effect
  ###########################
  # >>> CHREF: log hazard ratio of lead mortality, chelated vs. untreated,
  # at each grid BLL, cumulative BLL at its centre (untreated = 1 - chel)
  for (g in 1:nG) {
    chel.lhr[g] <- -kappas[10]          # >>> LNOINT: same at every BLL
  }
  
  ################################
  # Mortality likelihood: known-fate multistate HMM
  ################################
  for (t in 1:(nyr - 1)) {
    for (cause in 1:2) {
      logit(r[cause, t]) <- l.mu.r[cause] + eps[3, t]
    }
    rho.i[t] <- mu.rho.i[rho.k[t]]     # >>> RHOI
    logit(rho.m[t]) <- l.mu.rho.m + eps[4, t]
    po[1:nS, 1:nC, t] <- calc_po(p, rho.i[t], r[1, t], r[2, t], rho.m[t])
  }
  
  for (i in 1:nind) {
    for (t in first[i]:(nyr - 1)) {
      mO[i, t] <- exp(l.mus[1] +
                        kappas[1] * ffd[i, t] +
                        # kappas[2] * (2 * sex[i] - 1) +
                        # kappas[3] * age.sc[i, t] +
                        # # kappas[4] * bl.mort.sc[i, t] +       # >>> BLOH: dropped (see header)
                        # #kappas[5] * centered.cat[chel[i, t] + 1] +
                        # #kappas[6] * n.exp.sc[i, t] +           # >>> NEXP past exposure years
                        # kappas[7] * cum.bl.sc[i, t] +
                        lambda.m * z.frail[i] +                # >>> FACTOR
                        eps[1, t])
      
      mH[i, t] <- exp(l.mus[2] + lambda.m * z.frail[i])                # >>> FACTOR (see header)
      # + kappas[8] * bl.mort.sc[i, t]       # >>> BLOH: dropped (see header)
      
      mL[i, t] <- exp(l.mus[3] +
                        # kappas[9] * (2 * sex[i] - 1) +
                        # kappas[10] * (1 - chel[i, t]) +          # >>> CHREF untreated
                        # kappas[11] * bl.mort.sc[i, t] +         
                        # kappas[12] * (n.exp.sc[i, t] - nexp.ref.L) +   # >>> NEXP, LREF: centred on exposed birds
                        # kappas[13] * (cum.bl.sc[i, t] - cum.ref.L) +   # >>> LREF
                        # kappas[14] * (1 - chel[i, t]) * bl.mort.sc[i, t] + # >>> LNOINT: dropped
                        # kappas[15] * (1 - chel[i, t]) * cum.bl.sc[i, t] +  # >>> LNOINT: dropped
                        # frail[i] +
                        lambda.m * z.frail[i] +                # >>> FACTOR
                        eps[2, t])
      
      hH[i, t] <- exp(l.mus[4] + 
                        kappas[16] * ffd[i, t] ) * hpai.on[t]
      
      # Lead exposure hazard from the latent BLL (smoothed step at 27 ug/dL)
      p.exp[i, t] <- 1e-4 + (1 - 2e-4) * ilogit(1.702 * (mu.bl[i, t] - log.thresh) / s.exp)
      hL[i, t] <- -log(1 - p.exp[i, t])
      px[i, 1:nS, 1:nS, t] <- calc_px(hH[i, t], hL[i, t], mO[i, t], mH[i, t], mL[i, t])
    }} # i,t
  
  for (i in 1:nind) {
    px[i, 1:nS, 1:nS, nyr] <- matrix(0, nS, nS)
    
    y[i, (first[i] + 1):nyr] ~
      dDHMMo(init = px[i, y.first[i], 1:nS, first[i]],
             probObs = po[1:nS, 1:nC, first[i]:(nyr - 1)],
             probTrans = px[i, 1:nS, 1:nS, (first[i] + 1):(nyr - 1)],
             len = hmm.len[i],
             checkRowSums = 0)
  } # i
  
  ###################################################
  # >>> REPRO: reproduction submodel (female-season HMM)
  # Same as Reproduction-model.R, except blood lead uses the latent
  # quantities above: bl.mort.sc[r.i[j], r.t[j]] (current BLL) and
  # cum.bl.sc[r.i[j], r.t[j]] (cumulative BLL through the previous year).
  # >>> FACTOR: lambda.r and lambda.s terms load on the shared score z.frail.
  ###################################################
  ## priors: intercepts get dbeta(1, 1) priors on the probability scale and
  ## are used on the logit scale (a.* <- logit(p.*))
  for (k in 1:5) {
    r.p.psi[k] ~ dbeta(1, 1)
    r.a.psi[k] <- logit(r.p.psi[k])
  }
  r.b.psi.age ~ dnorm(0, sd = 2)
  r.b.psi.bl ~ dnorm(0, sd = 2)           # blood lead effect on attempt
  r.b.s.bl ~ dnorm(0, sd = 2)             # blood lead effect on nest survival
  r.b.psi.age2 ~ dnorm(0, sd = 2)         # age^2 on attempt (rise, then senescence)
  r.b.psi.cum ~ dnorm(0, sd = 2)          # >>> RNOCUM: not used (prior only)
  r.b.psi.bb ~ dnorm(0, sd = 2)           # bred before (experience) on attempt
  r.b.psi.wc ~ dnorm(0, sd = 2)           # hatch origin (wc = 1) on attempt
  r.b.s.cum ~ dnorm(0, sd = 2)            # >>> RNOCUM: not used (prior only)
  r.b.s.bb ~ dnorm(0, sd = 2)             # experience on nest survival
  r.b.s.wc ~ dnorm(0, sd = 2)             # hatch origin on nest survival
  r.p.sE ~ dbeta(1, 1)                      # egg survival to hatch
  r.a.sE <- logit(r.p.sE)
  r.p.sN ~ dbeta(1, 1)                      # nestling survival to fledge
  r.a.sN <- logit(r.p.sN)
  r.b.chel.E ~ dnorm(0, sd = 2)
  r.b.chel.N ~ dnorm(0, sd = 2)
  r.b.par ~ dnorm(0, sd = 2)              # a parent died during the attempt
  # (shared by egg and nestling stages)
  r.p.dE ~ dbeta(1, 1)                      # egg-stage detection
  r.a.dE <- logit(r.p.dE)
  r.p.dN ~ dbeta(1, 1)                      # nestling-stage detection
  r.a.dN <- logit(r.p.dN)
  r.b.d.bb ~ dnorm(0, sd = 2)
  r.b.dF ~ dnorm(0, sd = 2)               # >>> DFAIL: extra detection of nests failing at egg stage
  r.p.dep ~ dbeta(1, 1)                     # young alive at next season
  r.a.dep <- logit(r.p.dep)
  r.bA ~ dbeta(1, 1)                        # behavior recorded | laid
  r.bN ~ dbeta(1, 1)                        # behavior recorded | nonbreeder
  r.bR ~ dbeta(1, 1)                        # behavior recorded | rearing
  r.a.bA <- logit(r.bA)
  r.a.bN <- logit(r.bN)
  r.a.bR <- logit(r.bR)
  r.sd.yr ~ dexp(2)
  for (t in 1:r.nyr) {
    r.z.yr[t] ~ dnorm(0, 1)
    r.eps[t] <- r.sd.yr * r.z.yr[t]
  }
  
  ## season-level quantities (one row per female-season)
  for (j in 1:r.nobs) {
    r.lp[j] <- lambda.r * z.frail[r.i[j]] #+ #r.b.psi.age * r.age.sc[j] + r.b.psi.age2 * r.age.sc2[j] +
    # r.b.psi.bl * (bl.mort.sc[r.i[j], r.t[j]] - r.bl.ref) +              # >>> RCENT
    # r.b.psi.cum * (cum.bl.sc[r.i[j], r.t[j]] - r.cum.ref) +      # >>> RNOCUM: dropped
    # r.b.psi.bb * centered.cat[r.bb[j] + 1] + r.b.psi.wc * centered.cat[r.wc[j] + 1]
    logit(r.sE[j]) <- r.a.sE + lambda.s * z.frail[r.i[j]] + # r.b.chel.E * r.chel[j] + r.b.par * r.parnest[j] +
      # r.b.s.bl * (bl.mort.sc[r.i[j], r.t[j]] - r.bl.ref) +            # >>> RCENT
      # r.b.s.cum * (cum.bl.sc[r.i[j], r.t[j]] - r.cum.ref) +        # >>> RNOCUM: dropped
      # r.b.s.bb * centered.cat[r.bb[j] + 1] + r.b.s.wc * centered.cat[r.wc[j] + 1] +
      r.eps[r.t[j]]
    logit(r.sN[j]) <- r.a.sN + lambda.s * z.frail[r.i[j]] + # r.b.chel.N * r.chel[j] + r.b.par * r.parnest[j] +
      # r.b.s.bl * (bl.mort.sc[r.i[j], r.t[j]] - r.bl.ref) +            # >>> RCENT
      # r.b.s.cum * (cum.bl.sc[r.i[j], r.t[j]] - r.cum.ref) +        # >>> RNOCUM: dropped
      # r.b.s.bb * centered.cat[r.bb[j] + 1] + r.b.s.wc * centered.cat[r.wc[j] + 1] +
      r.eps[r.t[j]]
    logit(r.dE[j]) <- r.a.dE # + r.b.d.bb * centered.cat[r.bb[j] + 1]   # >>> RCENT
    logit(r.dN[j]) <- r.a.dN # + r.b.d.bb * centered.cat[r.bb[j] + 1]
    logit(r.dF[j]) <- r.a.dE # + r.b.dF + r.b.d.bb * centered.cat[r.bb[j] + 1]   # >>> DFAIL
    logit(r.phidep[j]) <- r.a.dep        # parent-death effect not identifiable
    r.kn[j] <- r.known[j]                 # young's status known (1) or not (0)
    r.fkn[j] <- r.fk[j]                   # failure stage known (1) or not (0)
  }
  
  ## state distribution in each female's first season, given the known
  ## previous state (rear1 = 1 if she enters it with dependent young)
  for (i in 1:r.nbird) {
    logit(r.psi1[i]) <- r.a.psi[r.prev1[i]] + r.lp[r.st[i]]
    r.init[i, 1] <- (1 - r.psi1[i]) * (1 - r.rear1[i])
    r.init[i, 6] <- (1 - r.psi1[i]) * r.rear1[i]
    r.init[i, 2] <- r.psi1[i] * (1 - r.sE[r.st[i]])
    r.init[i, 3] <- r.psi1[i] * r.sE[r.st[i]] * (1 - r.sN[r.st[i]])
    r.init[i, 4] <- r.psi1[i] * r.sE[r.st[i]] * r.sN[r.st[i]] * (1 - r.phidep[r.st[i]])
    r.init[i, 5] <- r.psi1[i] * r.sE[r.st[i]] * r.sN[r.st[i]] * r.phidep[r.st[i]]
  }
  
  ## females with two or more seasons: forward algorithm
  for (m in 1:r.nmulti) {
    r.obsP[1:6, 1:15, r.st[r.multi[m]]:r.en[r.multi[m]]] <-
      buildObs(r.dE[r.st[r.multi[m]]:r.en[r.multi[m]]], r.dN[r.st[r.multi[m]]:r.en[r.multi[m]]],
               r.dF[r.st[r.multi[m]]:r.en[r.multi[m]]],                         # >>> DFAIL
               r.bA, r.bN, r.bR, r.kn[r.st[r.multi[m]]:r.en[r.multi[m]]],
               r.fkn[r.st[r.multi[m]]:r.en[r.multi[m]]])
    r.trP[1:6, 1:6, r.st[r.multi[m]]:r.en[r.multi[m]]] <-
      buildTrans(r.a.psi[1:5], r.lp[r.st[r.multi[m]]:r.en[r.multi[m]]],
                 r.sE[r.st[r.multi[m]]:r.en[r.multi[m]]], r.sN[r.st[r.multi[m]]:r.en[r.multi[m]]],
                 r.phidep[r.st[r.multi[m]]:r.en[r.multi[m]]])
    r.y10[r.st[r.multi[m]]:r.en[r.multi[m]]] ~ dDHMMo(
      init = r.init[r.multi[m], 1:6],
      probObs = r.obsP[1:6, 1:15, r.st[r.multi[m]]:r.en[r.multi[m]]],
      probTrans = r.trP[1:6, 1:6, r.st[r.multi[m]]:r.en[r.multi[m]]],
      len = r.len[r.multi[m]], checkRowSums = 0)
  }
  
  ## females with a single season (block skipped if there are none)
  if (r.nsingle > 0) {
    for (s in 1:r.nsingle) {
      r.prS[s, 1:15] <- singleProb(r.init[r.single[s], 1:6], r.dE[r.st[r.single[s]]],
                                   r.dN[r.st[r.single[s]]], r.dF[r.st[r.single[s]]],   # >>> DFAIL
                                   r.bA, r.bN, r.bR,
                                   r.kn[r.st[r.single[s]]], r.fkn[r.st[r.single[s]]])
      r.y10[r.st[r.single[s]]] ~ dcat(r.prS[s, 1:15])
    }
  }
  
  ## behavior in seasons where the nest was found (she laid)
  for (f in 1:r.nfd) {
    r.behf[f] ~ dbern(r.bA)
  }
}) # model end


#############################################################################
# Function to run model in NIMBLE
#############################################################################
run_mod <- function(info, datl, constl, code, nc, nt, ni, nb,
                    hmc.delta, calc_px, calc_po,
                    buildObs, buildTrans, singleProb, repro.pars) {   # >>> REPRO
  library('nimble')
  library('nimbleEcology')
  library('nimbleHMC')
  assign("calc_px", calc_px, envir = .GlobalEnv)
  assign("calc_po", calc_po, envir = .GlobalEnv)
  assign("buildObs", buildObs, envir = .GlobalEnv)       # >>> REPRO
  assign("buildTrans", buildTrans, envir = .GlobalEnv)   # >>> REPRO
  assign("singleProb", singleProb, envir = .GlobalEnv)   # >>> REPRO
  
  mod <- nimbleModel(code,
                     constants = constl,
                     data = datl,
                     inits = info$inits,
                     buildDerivs = TRUE,   # derivatives for NUTS
                     calculate = TRUE)
  cmod <- compileNimble(mod, showCompilerOutput = FALSE)
  
  # NUTS on all continuous nodes; binary sampler for unknown sex
  confmc <- configureHMC(mod, enableWAIC = TRUE,
                         control = list(delta = hmc.delta))
  pars <- c(
    # BLL submodel
    "mu.blood.lead", "deltas",
    "sd.f.lead", "sd.l.lead", "sd.pred",
    "phi", "sd.marg", "d.one", "nu.f",                   # >>> nu.f: field-error df
    "sd.ind", "sd.tot", "p.ind", "ind.eff", "z.vec", "z.ind",   # >>> VARPAR: p.ind
    "p.a.samp", "a.samp", "b.samp", "sd.yr.samp", "yr.samp", "z.yr.samp",
    "log.bias", "beta.f", "gamma.f", "t.low", "t.high",
    # shared
    "psi.sex", "sex",
    "mu.bl", "blood.lead", "cum.bl", "n.exp",            # >>> NEXP
    # mortality
    "l.mus", "mus",
    "mu.r", "mu.rho.i", "mu.rho.m",
    "kappas", "chel.lhr",
    "sds.time", "Ustar", "R", "eps", "z.score",
    "p.exp",
    "sd.frail", "frail", "z.frail",
    "lambda.r", "lambda.s", "lambda.m",                  # >>> FACTOR
    "logProb_y",
    # >>> REPRO
    repro.pars, "logProb_r.y10"
  )
  confmc$setMonitors(pars)
  
  mc  <- buildMCMC(confmc)
  cmc <- compileNimble(mc, project = mod, resetFunctions = TRUE,
                       showCompilerOutput = FALSE)
  post <- runMCMC(cmc,
                  niter   = ni,
                  nburnin = nb,
                  nchains = nc,
                  thin    = nt,
                  samplesAsCodaMCMC = TRUE,
                  setSeed  = info$seed,
                  WAIC     = TRUE)
  post$WAICdetails <- cmc$getWAICdetails(returnElements = TRUE)
  post$dataNodes   <- mod$getNodeNames(dataOnly = TRUE)
  return(post)
}

#############################################################################
# Run chains in parallel
#############################################################################
(start <- Sys.time())
# NUTS: nb doubles as warmup. Check Rhat/ESS and increase if needed.
#nc <- 1; nt <- 2; ni <- 10000; nb <- 9000
#nc <- 1; nt <- 1; ni <- 1000; nb <- 500   # quick test
# saved per chain = (ni - nb) / nt = 500
nc <- 1; nt <- 4; ni <- 7000; nb <- 5000

this_cluster <- makeCluster(cpus)
post <- parLapply(cl = this_cluster,
                  X = par_info[1:cpus],
                  fun = run_mod,
                  datl = datl,
                  constl = constl,
                  code = mycode,
                  nc = nc, nt = nt, ni = ni, nb = nb,
                  hmc.delta = hmc.delta,
                  calc_px = calc_px, calc_po = calc_po,
                  buildObs = buildObs, buildTrans = buildTrans,       # >>> REPRO
                  singleProb = singleProb, repro.pars = repro_monitors)
stopCluster(this_cluster)

runtime <- (end <- Sys.time() - start)
run.deets <- list(cpus = cpus,
                  runtime = runtime,
                  chains = cpus, thin = nt, iterations = ni, burnin = nb,
                  hmc.delta = hmc.delta,
                  est.frail = est.frail, sd.frail.fixed = sd.frail.fixed,
                  est.b.samp = est.b.samp,
                  est.nu.f = est.nu.f, nu.f.fixed = nu.f.fixed, nu.f.min = nu.f.min,
                  est.factor = est.factor,                            # >>> FACTOR
                  rho.priors = rho.pr,                                # >>> RHOI
                  repro.data.file = repro.data.file,                  # >>> REPRO
                  model.code = mycode,
                  inits = par_info)

flnm <- paste0("/bsuscratch/brianrolek/caco-ipm/outputs/integrated-mort-repro-factor", est.factor, "-nexp-NOpexplag-varpar-lincal-null-",
               substr(Sys.time(), 1, 10), ".rdata")
constl$bl.oh.dropped <- 1   # >>> BLOH: tells the PVA kappas[4], [8] are unused
constl$lead.chel.ref <- 1   # >>> CHREF: tells the PVA the lead-hazard chelation coding
constl$lead.int.dropped <- 1   # >>> LNOINT: kappas[14], [15] not used
constl$r.cum.dropped <- 1   # >>> RNOCUM: cumulative BLL not in attempt or nest survival
constl$field.cal.linear <- 1   # >>> LINCAL: straight-line field calibration
constl$bll.pexp.lag <- 1    # >>> PEXPLAG: deltas[11] = last year's exposure; deltas[10] unused
save(post, run.deets,
     datl, constl, meta.dat, repro.meta,                            # >>> REPRO
     file = flnm)