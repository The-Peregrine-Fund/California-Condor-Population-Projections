#############################################################################
# Integrated model: blood lead (BLL) + cause-specific mortality + reproduction
# Sensitivity model: dose-response lead hazard
#
# Runs on the HPC. Loads the prepared inputs and fits the model with NUTS.
#   data/model-inputs.rdata   datl, constl, repro.meta, rho.pr (prepare-data.R)
#   R/model-functions.R       calc_px, calc_px_curve, calc_po, reproduction HMM functions
# Output: outputs/fits/integrated-lcurve-<date>.rdata
#         (post, run.deets, datl, constl, repro.meta)
#
# Structure
# - Latent annual peak BLL (log lab scale): covariates + individual effect +
#   AR(1) deviation; lab tests lognormal, field tests through a calibration
#   curve with t errors, censored field tests, preferential sampling.
# - Mortality: known-fate multistate HMM on the hazard scale with competing
#   risks (other causes, HPAI, lead; Ergon et al. 2018).
#   Lead hazard (dose-response curve; sensitivity model): no lead exposure
#   state. Every bird has a lead hazard
#     mL = h.max x logistic(slope x (log BLL - log bl50)) x exp(covariates),
#   so it rises with current BLL and levels off at h.max (mus[3]). The
#   curve's shape rests largely on its priors (see the decision logs).
#   Chelated birds are the reference level for the lead hazard (kappas[10]:
#   untreated). Past exposure years (n.exp) and cumulative BLL (through
#   last year) enter the other-cause and lead hazards; in the lead hazard
#   they are centred on exposed bird-years.
#   Current-year BLL is not used in the other-cause or HPAI hazards (timing
#   bias: birds dying of other causes are rarely tested at their annual peak).
# - Live HPAI diagnosis rho.i: informative Beta prior per outbreak year.
#   Dead birds' lead flags are not used (lead exposure comes from the blood
#   tests); deaths are recorded by cause and HPAI status.
# - Reproduction: female-season HMM (attempt, egg and nestling survival,
#   detection incl. separate detection of nests failing at the egg stage,
#   behaviour records, dependent young), current latent BLL as a covariate.
# - Shared individual factor z.frail: breeding propensity, loading on attempt
#   (lambda.r > 0, informative prior fixes the sign) and nest survival
#   (lambda.s). Not on mortality: its posterior matched the prior.
# Decisions and their justification: project decision logs.
#############################################################################
library(parallel)
library(nimble)
library(nimbleHMC)

#############################################################################
# Settings
#############################################################################
setwd("/bsuscratch/brianrolek/caco-ipm")      # project folder on the HPC
inputs_file <- "data/model-inputs.rdata"
# Starting values: each chain starts from a random posterior draw of
# previous fits. The integrated model stalls from generic starting values,
# so these files are required (the script stops if none is found).
# How the first fit was started: we fitted the submodels separately (a
# blood-lead-only model, a mortality-only model and a standalone
# reproduction model) and listed all three files here; draws are matched
# by parameter name and size. Later runs start from the previous integrated
# fit. For a new species or data set, do the same: fit the submodels, list
# their output files (later files override earlier ones), and check the
# printed list of parameters that still got generic values.
# init_fit_file <- c("outputs/fits/bll-only.rdata", "outputs/fits/mortality-only.rdata",
#                    "outputs/fits/reproduction-only.rdata")
init_fit_file <- "outputs/integrated-mort-repro-factor1-lcurve-2026-12-03.rdata"
out_name <- "integrated-lcurve"

cpus <- 6                       # chains, one per core
hmc.delta <- 0.9                # NUTS target acceptance; raise toward 0.95 if divergent
nc <- 1; nt <- 4; ni <- 10000; nb <- 8000   # per chain: saved = (ni - nb) / nt = 500
# quick test: nc <- 1; nt <- 1; ni <- 1000; nb <- 500

source("R/model-functions.R")
load(inputs_file)                              # datl, constl, repro.meta, rho.pr
nind <- constl$nind; nyr <- constl$nyr

#############################################################################
# Starting values
# generic_inits(): placeholders with the right size for every stochastic
# node. Each is replaced by a draw from the starting fits when available;
# only nodes missing from all of them start here.
#############################################################################
generic_inits <- function() {
  c(list(
    # BLL submodel
    mu.blood.lead = log(20), sd.l.lead = 0.3, sd.f.lead = 0.3, sd.pred = 0.8,
    log.bias = log(1.4), log.beta.f = log(0.6), log.gamma.f = log(0.38),
    phi = 0.3, nu.raw = 4, d.one = 0, sd.ind = 0.5,
    z.ind = rnorm(nind, 0, 0.1), deltas = rep(0, constl$nD),
    z.vec = runif(constl$Nz, -0.1, 0.1),
    u.high = rep(log(0.5), constl$N.high), u.low = rep(log(0.5), constl$N.low),
    p.a.samp = 0.3, b.samp = 0, sd.yr.samp = 0.5, z.yr.samp = rnorm(nyr, 0, 0.1),
    # shared
    psi.sex = 0.5,
    sex = ifelse(is.na(datl$sex), rbinom(length(datl$sex), 1, 0.5), NA),
    # mortality
    mus = c(0.05, 1, 1, 0.2), mu.rho.i = rep(0.3, constl$nRho), mu.rho.m = 0.5, mu.r = c(0.5, 0.5),
    kappas = rep(0, constl$nK), sds.time = rep(0.3, constl$nP),
    Ustar = diag(constl$nP), z.score = matrix(rnorm(constl$nP * (nyr - 1), 0, 0.1), constl$nP),
    z.frail = rnorm(nind, 0, 0.1), log.lambda.r = log(0.5), lambda.s = 0,
    log.bl50 = log(100), log.lead.slope = log(2)),
    repro_inits(constl$r.nyr))
}
draws <- fit_draws(init_fit_file)
cat("Starting values from:", paste(init_fit_file, collapse = ", "), "\n")

set.seed(1)
seeds <- sample(1:1000000, size = cpus)
par_info <- lapply(seq_len(cpus), function(k) {
  ini <- start_from_draws(draws, generic_inits(), constl)
  if (k == 1) cat("Generic starting values (not in the starting fits):",
                  paste(attr(ini, "generic"), collapse = ", "), "\n")
  attr(ini, "generic") <- NULL
  ini$sex[!is.na(datl$sex)] <- NA              # known sexes are data
  list(seed = seeds[k], inits = ini)
})
rm(draws)

#############################################################################
# Model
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
  sd.f.lead ~ dexp(1)                  # field measurement error scale (t-distributed)
  sd.l.lead ~ dexp(1)                  # measurement noise, lab BL
  sd.pred   ~ dexp(1)                  # AR innovation SD
  mu.blood.lead ~ dunif(-4, 8)       # mean log BLL
  log.bias ~ dnorm(log(1.8), sd = 0.5) # field-test bias (log lab/field ratio at 27 ug/dL)
  # Field calibration curve
  log.beta.f  ~ dnorm(0, sd = 0.5)     # beta.f = 1 at the prior center
  beta.f      <- exp(log.beta.f)       # slope at threshold, always > 0
  log.gamma.f ~ dnorm(-1, sd = 1)
  gamma.f     <- exp(log.gamma.f)      # curvature, always > 0 (near 0 = power law)
  for (dd in 1:nD) { deltas[dd] ~ dnorm(0, sd = 3) }
  
  phi ~ dunif(-1, 1)                   # AR(1) coefficient
  sd.marg <- sd.pred / sqrt(1 - phi^2) # stationary AR SD
  
  # Field-test measurement errors are t-distributed (mostly precise, with
  # occasional discrepant low readings); df > 2.5 keeps the variance finite
  nu.raw ~ dgamma(2, 0.1)
  nu.f <- 2.5 + nu.raw
  
  # Deviations for alive bird-years only; element Nz + 1 is fixed at 0
  for (kz in 1:Nz) {
    z.vec[kz] ~ dnorm(0, sd = 1)
    zfull[kz] <- z.vec[kz]
  }
  zfull[Nz + 1] <- 0
  
  sd.ind ~ dexp(1)                     # individual effect SD
  for (i in 1:nind) {
    z.ind[i] ~ dnorm(0, sd = 1)
    ind.eff[i] <- sd.ind * z.ind[i]
  }
  sd.tot <- sqrt(sd.ind^2 + sd.marg^2) # total between-bird SD of latent BLL
  
  d.one ~ dnorm(0, sd = 1)             # single-occasion blood sampling offset
  
  ###################################################
  # Priors: mortality
  ###################################################
  p <- 1 # detection is perfect, y matrix confirms no gaps
  mus[1] ~ dgamma(1, 1)                # other-cause baseline hazard
  mus[2] ~ dgamma(1, 1)                # HPAI death hazard
  mus[3] ~ dlnorm(0, sdlog = 1)        # lead hazard ceiling h.max (chelated, covariate
                                       #   centre); 95% prior: annual death at extreme
                                       #   BLL 1 - exp(-h.max) = 0.13 to 0.999
  mus[4] ~ dgamma(1, 1)                # HPAI exposure hazard
  for (par in 1:4) { l.mus[par] <- log(mus[par]) }
  # Dose-response curve, wide priors. bl50: 95% prior 14 to 710 ug/dL
  log.bl50 ~ dnorm(log(100), sd = 1)
  bl50 <- exp(log.bl50)
  log.lead.slope ~ dnorm(log(2), sd = 0.75)   # 95% prior 0.46 to 8.7 per unit log BLL
  lead.slope <- exp(log.lead.slope)
  for (kr in 1:nRho) {                 # live HPAI diagnosis probability, one per
    mu.rho.i[kr] ~ dbeta(a.rho.i[kr], b.rho.i[kr])   # outbreak year (informative priors)
  }
  mu.rho.m ~ dbeta(1, 1)
  l.mu.rho.m <- logit(mu.rho.m)
  for (cause in 1:2) {
    mu.r[cause] ~ dbeta(1, 1)
    l.mu.r[cause] <- logit(mu.r[cause])
  }
  # kappas 4, 8, 11, 14 and 15 are not used (kept so numbering matches earlier
  # fits; sampled from the prior only)
  for (kk in 1:nK) { kappas[kk] ~ dnorm(0, sd = 3) }
  
  # Shared individual factor z.frail[i] (breeding propensity): loads on
  # attempt (lambda.r > 0, informative prior fixes its sign) and nest
  # survival (lambda.s). Not on mortality (see header).
  for (i in 1:nind) { z.frail[i] ~ dnorm(0, sd = 1) }
  log.lambda.r ~ dnorm(log(0.5), sd = 0.5)
  lambda.r <- exp(log.lambda.r)
  lambda.s ~ dnorm(0, sd = 1)
  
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
      deltas[1] * (2 * sex[i] - 1) +                 # sex
      deltas[2] * age.sc[i, first[i]] +                  # age (shared curve)
      deltas[3] * (2 * sex[i] - 1) * age.sc[i, first[i]] + # sex x linear age
      deltas[4] * age.sc2[i, first[i]] +                 # age^2 (shared)
      deltas[5] * age.sc3[i, first[i]] +                 # age^3 (shared)
      deltas[6] * year[first[i]] +
      deltas[7] * year2[first[i]] +
      deltas[8] * ffd[i, first[i]] +
      deltas[9] * centered.cat[wc[i] + 1] +
      deltas[10] * centered.cat[pchel[i, first[i]] + 1] +
      ind.eff[i]
    
    e.bl[i, first[i]] <- sd.marg * zfull[zid[i, first[i]]]   # stationary first year
    mu.bl[i, first[i]] <- mu.pred[i, first[i]] + e.bl[i, first[i]]
    mu.obs[i, first[i]] <- mu.bl[i, first[i]] + d.one * one.occ[i, first[i]]
    
    # ---- Later time points ----
    for (t in (first[i] + 1):nyr) {
      mu.pred[i, t] <- mu.blood.lead +
        deltas[1] * (2 * sex[i] - 1) +                 # sex
        deltas[2] * age.sc[i, t] +                  # age (shared curve)
        deltas[3] * (2 * sex[i] - 1) * age.sc[i, t] + # sex x linear age
        deltas[4] * age.sc2[i, t] +                 # age^2 (shared)
        deltas[5] * age.sc3[i, t] +                 # age^3 (shared)
        deltas[6] * year[t] +
        deltas[7] * year2[t] +
        deltas[8] * ffd[i, t] +
        deltas[9] * centered.cat[wc[i] + 1] +
        deltas[10] * centered.cat[pchel[i, t] + 1] +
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
    # past exposure years through the PREVIOUS year, from the smoothed
    # exposure probability (p.exp is defined in the mortality loop)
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
  b.samp ~ dnorm(0, sd = 1)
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
    mu.f[mm] <- log.thresh - log.bias + beta.f *
      (1 - exp(-gamma.f * (mu.obs[f.indiv.ind[mm], f.time.ind[mm]] - log.thresh))) / gamma.f
    log.field[mm] ~ dt(mu = mu.f[mm], sigma = sd.f.lead, df = nu.f)
  }
  # ---- Censored field tests (exact reparameterization to enable HMC) ----
  for (jj in 1:N.high) {
    u.high[jj] ~ dflat()
    v.high[jj] <- log(T.high) + exp(u.high[jj])
    mu.fh[jj] <- log.thresh - log.bias + beta.f *
      (1 - exp(-gamma.f * (mu.obs[indiv.ind.h[jj], time.ind.h[jj]] - log.thresh))) / gamma.f
    zero.high[jj] ~ dt(mu = v.high[jj] - mu.fh[jj], sigma = sd.f.lead, df = nu.f)
    jac.high[jj] ~ dexp(rate = exp(u.high[jj]))
    t.high[jj] <- exp(v.high[jj])
  }
  for (nn in 1:N.low) {
    u.low[nn] ~ dflat()
    v.low[nn] <- log(T.low) - exp(u.low[nn])
    mu.fl[nn] <- log.thresh - log.bias + beta.f *
      (1 - exp(-gamma.f * (mu.obs[indiv.ind.l[nn], time.ind.l[nn]] - log.thresh))) / gamma.f
    zero.low[nn] ~ dt(mu = v.low[nn] - mu.fl[nn], sigma = sd.f.lead, df = nu.f)
    jac.low[nn] ~ dexp(rate = exp(u.low[nn]))
    t.low[nn] <- exp(v.low[nn])
  }
  
  # log hazard ratio of lead mortality, chelated vs. untreated (same at
  # every BLL), and the lead hazard at grid BLLs for a chelated
  # (lead.h.grid) and untreated (lead.h.grid.u) bird at the covariate centre
  chel.lhr <- -kappas[10]
  for (g in 1:nG) {
    lead.h.grid[g] <- exp(l.mus[3] - log(1 + exp(-lead.slope * (log.bl.grid[g] - log.bl50))))
    lead.h.grid.u[g] <- lead.h.grid[g] * exp(kappas[10])
  }
  
  ################################
  # Mortality likelihood: known-fate multistate HMM
  ################################
  for (t in 1:(nyr - 1)) {
    for (cause in 1:2) {
      logit(r[cause, t]) <- l.mu.r[cause] + eps[3, t]
    }
    rho.i[t] <- mu.rho.i[rho.k[t]]
    logit(rho.m[t]) <- l.mu.rho.m + eps[4, t]
    po[1:nS, 1:nC, t] <- calc_po(p, rho.i[t], r[1, t], r[2, t], rho.m[t])
  }
  
  for (i in 1:nind) {
    for (t in first[i]:(nyr - 1)) {
      mO[i, t] <- exp(l.mus[1] +
                        kappas[1] * ffd[i, t] +
                        kappas[2] * (2 * sex[i] - 1) +
                        kappas[3] * age.sc[i, t] +
                        kappas[5] * centered.cat[chel[i, t] + 1] +
                        kappas[6] * n.exp.sc[i, t] +           # past exposure years
                        kappas[7] * cum.bl.sc[i, t] +
                        eps[1, t])
      
      mH[i, t] <- exp(l.mus[2])
      
      # logistic dose-response in the capped latent peak BLL
      z.lead[i, t] <- lead.slope * (mu.cap[i, t] - log.bl50)
      mL[i, t] <- exp(l.mus[3] - log(1 + exp(-z.lead[i, t])) +  # log of the curve
                        kappas[9] * (2 * sex[i] - 1) +
                        kappas[10] * (1 - chel[i, t]) +          # untreated (chelated = reference)
                        kappas[12] * (n.exp.sc[i, t] - nexp.ref.L) +   # centred on exposed birds
                        kappas[13] * (cum.bl.sc[i, t] - cum.ref.L) +
                        eps[2, t])
      
      hH[i, t] <- exp(l.mus[4] + 
                        kappas[16] * ffd[i, t] ) * hpai.on[t]
      
      # Smoothed indicator of BLL above 27 ug/dL: only counts past exposure
      # years (n.exp); no exposure state
      p.exp[i, t] <- 1e-4 + (1 - 2e-4) * ilogit(1.702 * (mu.bl[i, t] - log.thresh) / s.exp)
      px[i, 1:nS, 1:nS, t] <- calc_px_curve(hH[i, t], mO[i, t], mH[i, t], mL[i, t])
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
  # Reproduction submodel (female-season HMM). Blood lead is the latent
  # current BLL above, bl.mort.sc[r.i[j], r.t[j]]; lambda.r and lambda.s
  # load on the shared factor z.frail.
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
  r.b.psi.bb ~ dnorm(0, sd = 2)           # bred before (experience) on attempt
  r.b.psi.wc ~ dnorm(0, sd = 2)           # hatch origin (wc = 1) on attempt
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
  r.b.dF ~ dnorm(0, sd = 2)               # extra detection of nests failing at the egg stage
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
    r.lp[j] <- lambda.r * z.frail[r.i[j]] + r.b.psi.age * r.age.sc[j] + r.b.psi.age2 * r.age.sc2[j] +
      r.b.psi.bl * (bl.mort.sc[r.i[j], r.t[j]] - r.bl.ref) +
      r.b.psi.bb * centered.cat[r.bb[j] + 1] + r.b.psi.wc * centered.cat[r.wc[j] + 1]
    logit(r.sE[j]) <- r.a.sE + lambda.s * z.frail[r.i[j]] + r.b.chel.E * r.chel[j] + r.b.par * r.parnest[j] +
      r.b.s.bl * (bl.mort.sc[r.i[j], r.t[j]] - r.bl.ref) +
      r.b.s.bb * centered.cat[r.bb[j] + 1] + r.b.s.wc * centered.cat[r.wc[j] + 1] +
      r.eps[r.t[j]]
    logit(r.sN[j]) <- r.a.sN + lambda.s * z.frail[r.i[j]] + r.b.chel.N * r.chel[j] + r.b.par * r.parnest[j] +
      r.b.s.bl * (bl.mort.sc[r.i[j], r.t[j]] - r.bl.ref) +
      r.b.s.bb * centered.cat[r.bb[j] + 1] + r.b.s.wc * centered.cat[r.wc[j] + 1] +
      r.eps[r.t[j]]
    logit(r.dE[j]) <- r.a.dE + r.b.d.bb * centered.cat[r.bb[j] + 1]
    logit(r.dN[j]) <- r.a.dN + r.b.d.bb * centered.cat[r.bb[j] + 1]
    logit(r.dF[j]) <- r.a.dE + r.b.dF + r.b.d.bb * centered.cat[r.bb[j] + 1]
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
               r.dF[r.st[r.multi[m]]:r.en[r.multi[m]]],                      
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
                                   r.dN[r.st[r.single[s]]], r.dF[r.st[r.single[s]]],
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
# Run
#############################################################################
monitors <- c(
  # BLL submodel
  "mu.blood.lead", "deltas", "sd.f.lead", "sd.l.lead", "sd.pred",
  "phi", "sd.marg", "d.one", "nu.f", "sd.ind", "sd.tot", "ind.eff", "z.vec", "z.ind",
  "p.a.samp", "a.samp", "b.samp", "sd.yr.samp", "yr.samp", "z.yr.samp",
  "log.bias", "beta.f", "gamma.f", "t.low", "t.high",
  # shared
  "psi.sex", "sex", "mu.bl", "blood.lead", "cum.bl", "n.exp",
  # mortality
  "l.mus", "mus", "mu.r", "mu.rho.i", "mu.rho.m", "kappas", "chel.lhr",
  "sds.time", "Ustar", "R", "eps", "z.score", "p.exp",
  "log.bl50", "bl50", "log.lead.slope", "lead.slope", "lead.h.grid", "lead.h.grid.u",
  "z.frail", "lambda.r", "lambda.s", "logProb_y",
  # reproduction
  repro_monitors, "r.z.yr", "logProb_r.y10")   # r.z.yr: year effects, for latent-fates.R

run_mod <- function(info, datl, constl, code, monitors, nc, nt, ni, nb, hmc.delta) {
  library(nimble); library(nimbleEcology); library(nimbleHMC)
  source("R/model-functions.R")                 # nimbleFunctions in this worker
  mod <- nimbleModel(code, constants = constl, data = datl, inits = info$inits,
                     buildDerivs = TRUE, calculate = TRUE)
  cmod <- compileNimble(mod, showCompilerOutput = FALSE)
  # NUTS on all continuous nodes; binary sampler for unknown sex
  confmc <- configureHMC(mod, enableWAIC = TRUE, control = list(delta = hmc.delta))
  confmc$setMonitors(monitors)
  mc  <- buildMCMC(confmc)
  cmc <- compileNimble(mc, project = mod, resetFunctions = TRUE, showCompilerOutput = FALSE)
  post <- runMCMC(cmc, niter = ni, nburnin = nb, nchains = nc, thin = nt,
                  samplesAsCodaMCMC = TRUE, setSeed = info$seed, WAIC = TRUE)
  post$WAICdetails <- cmc$getWAICdetails(returnElements = TRUE)
  post$dataNodes   <- mod$getNodeNames(dataOnly = TRUE)
  post
}

(start <- Sys.time())
cl <- makeCluster(cpus)
clusterCall(cl, setwd, getwd())
post <- parLapply(cl, par_info, run_mod, datl = datl, constl = constl, code = mycode,
                  monitors = monitors, nc = nc, nt = nt, ni = ni, nb = nb,
                  hmc.delta = hmc.delta)
stopCluster(cl)

run.deets <- list(runtime = Sys.time() - start, chains = cpus, thin = nt,
                  iterations = ni, burnin = nb, hmc.delta = hmc.delta,
                  init_fit_file = init_fit_file, rho.priors = rho.pr,
                  model.code = mycode, inits = par_info)
constl$lead.curve <- 1          # tells postprocess.R / pva.R which lead hazard
dir.create("outputs/fits", showWarnings = FALSE, recursive = TRUE)
flnm <- file.path("outputs/fits", paste0(out_name, "-", format(Sys.Date()), ".rdata"))
save(post, run.deets, datl, constl, repro.meta, file = flnm)
cat("Saved", flnm, "\n")
