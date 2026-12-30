#############################################################################
# Model checks for one fit (runs on a laptop; NIMBLE compiles the PPC)
#   1. Convergence: Rhat and effective sample size of the main parameters
#      1b. Parameter estimates table (median, 80/95% CrI, Rhat, n.eff),
#          parameters in the fitted model only, grouped by submodel
#   2. Posterior correlations among the lead-hazard and reproduction
#      parameters (|r| > 0.5 suggests terms the data can't separate)
#   3. Posterior predictive checks (PPC): the whole simulation loop runs in
#      C++ inside a nimbleFunction (copy a posterior draw into the model,
#      recalculate, simulate replicate data, tally statistics); draws are
#      split across cores. Uses the model code and starting values saved
#      with the fit, so it always matches the fitted model.
#
# Run from the project folder. Needs nimble and nimbleEcology (and, on
# Windows, Rtools for compiling). Outputs: outputs/checks/
#
# Reproduction: each replicate also simulates the female-season records
# (r.y10, 15 categories) and behaviour records of found nests (r.behf) for the
# same female-seasons as the data. Year effects on nest survival (r.z.yr, not
# monitored) are redrawn for each replicate.
#############################################################################
library(nimble); library(parallel); library(coda)

#############################################################################
# Settings
#############################################################################
fit_file <- "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-2026-12-10.rdata"
label    <- "main"     # used in output file names
n.draws  <- 1000       # posterior draws for the PPC (one replicate each)
mixed    <- TRUE       # TRUE: re-simulate latent BLL deviations (z.vec) for each replicate
# Lab tests were taken selectively (high-BLL and treated birds), which the
# mixed check doesn't reproduce (it assigns lab tests at random among sampled
# birds): interpret the lab.* statistics only when mixed = FALSE.
old.age  <- 30         # age cutoff for older-bird statistics
# Each worker builds and compiles the full model, which needs several GB of
# memory; too many workers can run out of memory, and a worker that dies
# shows up as "Error in unserialize(node$con)". Lower this if that happens.
cpus     <- min(4, max(1, detectCores() - 1))
out_dir  <- "outputs/checks"
set.seed(123)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
tag <- paste0(label, "-mixed", if (mixed) "T" else "F")
load(fit_file)                                   # post, run.deets, datl, constl, repro.meta
mycode    <- run.deets$model.code
ppc.inits <- run.deets$inits[[1]]$inits
# older lead-curve fits call calc_px() for the curve (now calc_px_curve)
px_alias <- isTRUE(constl$lead.curve == 1) &&
  !any(grepl("calc_px_curve", deparse(mycode), fixed = TRUE))
samps <- do.call(rbind, lapply(post, function(p) as.matrix(p$samples)))
nind <- constl$nind; nyr <- constl$nyr; first <- constl$first

#############################################################################
# 1. Convergence
#############################################################################
main_pars <- c("mu.blood.lead", "deltas", "sd.f.lead", "sd.l.lead", "sd.pred", "phi",
               "sd.ind", "sd.tot", "p.ind", "d.one", "nu.f", "log.bias", "beta.f", "gamma.f", "a.samp",
               "b.samp", "sd.yr.samp", "psi.sex", "mus", "kappas", "mu.r", "mu.rho.i",
               "mu.rho.m", "sds.time", "lambda.r", "lambda.s", "lambda.m", "bl50", "lead.slope",
               "r.p.psi", "r.p.sE", "r.p.sN", "r.p.dE", "r.p.dN", "r.p.dep", "r.bA",
               "r.bN", "r.bR", "r.sd.yr", grep("^r\\.b\\.", colnames(samps), value = TRUE))
cols <- colnames(samps)[sub("\\[.*", "", colnames(samps)) %in% main_pars]
cols <- cols[apply(samps[, cols, drop = FALSE], 2, sd) > 0]   # constants (e.g. gamma.f = 0) have no Rhat
ml <- coda::as.mcmc.list(lapply(post, function(p) coda::mcmc(as.matrix(p$samples)[, cols, drop = FALSE])))
conv <- data.frame(parameter = cols,
                   mean = colMeans(samps[, cols]), sd = apply(samps[, cols], 2, sd),
                   lo95 = apply(samps[, cols], 2, quantile, 0.025),
                   hi95 = apply(samps[, cols], 2, quantile, 0.975),
                   Rhat = if (length(post) > 1) coda::gelman.diag(ml, multivariate = FALSE,
                                                                  autoburnin = FALSE)$psrf[, 1] else NA,
                   n.eff = coda::effectiveSize(ml), row.names = NULL)
conv[-1] <- lapply(conv[-1], round, 3)
cat("\nParameters with Rhat > 1.1 or n.eff < 100:\n")
print(conv[conv$Rhat > 1.1 | conv$n.eff < 100, ], row.names = FALSE)
write.csv(conv, file.path(out_dir, paste0("convergence-", label, ".csv")), row.names = FALSE)

#############################################################################
# 1b. Parameter estimates table (for the paper / supplement)
#   One row per parameter in the fitted model, grouped by submodel, with a
#   description, posterior median, 95% and 80% equal-tailed credible
#   intervals, probability of direction (pd: share of draws with the sign of
#   the median; effects only), Rhat and effective sample size. Terms not in the fitted model
#   (commented out, so prior-only draws) and constants are left out.
#   Saved as parameter-estimates-<label>.csv
#############################################################################
code_txt <- deparse(mycode)                    # comments are not kept
used_in <- function(term) {
  e <- gsub("([.\\[\\]])", "\\\\\\1", term, perl = TRUE)
  any(grepl(paste0(e, "\\s*\\*|\\*\\s*", e), code_txt, perl = TRUE))
}
par_desc <- c(
  # blood lead
  "mu.blood.lead" = "BLL: intercept (log lab-scale peak BLL)",
  "deltas[1]"  = "BLL: sex (male vs female)",
  "deltas[2]"  = "BLL: age (linear)",
  "deltas[3]"  = "BLL: sex x age",
  "deltas[4]"  = "BLL: age^2",
  "deltas[5]"  = "BLL: age^3",
  "deltas[6]"  = "BLL: year (linear)",
  "deltas[7]"  = "BLL: year^2",
  "deltas[8]"  = "BLL: proportion of year free-flying",
  "deltas[9]"  = "BLL: hatch origin (captive- vs wild-hatched)",
  "deltas[10]" = "BLL: chelated last year",
  "deltas[11]" = "BLL: exposed (above 27 ug/dL) last year",
  "sd.tot"   = "BLL: total SD of individual + residual variation",
  "p.ind"    = "BLL: share of variance between individuals",
  "sd.ind"   = "BLL: SD among individuals",
  "sd.marg"  = "BLL: residual SD (stationary)",
  "sd.pred"  = "BLL: residual innovation SD (AR1)",
  "phi"      = "BLL: residual autocorrelation between years (AR1)",
  "d.one"    = "BLL: offset for bird-years sampled once",
  "sd.l.lead" = "BLL: lab measurement error SD",
  "sd.f.lead" = "Field test: measurement error scale (t)",
  "nu.f"     = "Field test: error degrees of freedom (t)",
  "log.bias" = "Field test: calibration bias at 27 ug/dL (log)",
  "beta.f"   = "Field test: calibration slope (log scale)",
  "a.samp"   = "Blood sampling: intercept (logit)",
  "b.samp"   = "Blood sampling: BLL effect",
  "sd.yr.samp" = "Blood sampling: SD among years",
  "psi.sex"  = "Sex: probability male (birds of unknown sex)",
  # mortality
  "mus[1]" = "Mortality: other-cause baseline hazard",
  "mus[2]" = "Mortality: HPAI baseline hazard (given exposure)",
  "mus[3]" = "Mortality: lead baseline hazard (given exposure, chelated)",
  "mus[4]" = "HPAI exposure: baseline hazard in outbreak years",
  "kappas[1]"  = "Other-cause: proportion of year free-flying",
  "kappas[2]"  = "Other-cause: sex (male vs female)",
  "kappas[3]"  = "Other-cause: age",
  "kappas[4]"  = "Other-cause: current BLL",
  "kappas[5]"  = "Other-cause: chelated",
  "kappas[6]"  = "Other-cause: years exposed",
  "kappas[7]"  = "Other-cause: cumulative BLL",
  "kappas[8]"  = "HPAI mortality: current BLL",
  "kappas[9]"  = "Lead: sex (male vs female)",
  "kappas[10]" = "Lead: untreated vs chelated",
  "kappas[11]" = "Lead: current BLL",
  "kappas[12]" = "Lead: years exposed",
  "kappas[13]" = "Lead: cumulative BLL",
  "kappas[14]" = "Lead: untreated x current BLL",
  "kappas[15]" = "Lead: untreated x cumulative BLL",
  "kappas[16]" = "HPAI exposure: proportion of year free-flying",
  "lambda.m" = "Factor loading: other-cause, HPAI and lead mortality",
  "lambda.r" = "Factor loading: breeding attempt",
  "lambda.s" = "Factor loading: nest survival",
  "sd.frail" = "Frailty SD",
  # detection of deaths
  "mu.r[1]"  = "Carcass recovery: HPAI and lead deaths",
  "mu.r[2]"  = "Carcass recovery: other-cause deaths",
  "mu.rho.m" = "Cause of death diagnosed (recovered carcasses)",
  "sds.time[1]" = "Year effect SD: other-cause mortality",
  "sds.time[2]" = "Year effect SD: lead mortality",
  "sds.time[3]" = "Year effect SD: carcass recovery",
  "sds.time[4]" = "Year effect SD: cause diagnosis",
  "R[2, 1]" = "Year effect correlation: other-cause, lead",
  "R[3, 1]" = "Year effect correlation: other-cause, recovery",
  "R[4, 1]" = "Year effect correlation: other-cause, diagnosis",
  "R[3, 2]" = "Year effect correlation: lead, recovery",
  "R[4, 2]" = "Year effect correlation: lead, diagnosis",
  "R[4, 3]" = "Year effect correlation: recovery, diagnosis",
  # reproduction
  "r.p.psi[1]" = "Attempt: after no attempt (probability)",
  "r.p.psi[2]" = "Attempt: after a failed attempt",
  "r.p.psi[3]" = "Attempt: after fledging, young died",
  "r.p.psi[4]" = "Attempt: while rearing (young alive)",
  "r.p.psi[5]" = "Attempt: after a rearing year",
  "r.b.psi.age"  = "Attempt: age",
  "r.b.psi.age2" = "Attempt: age^2",
  "r.b.psi.bl"   = "Attempt: current BLL",
  "r.b.psi.cum"  = "Attempt: cumulative BLL",
  "r.b.psi.bb"   = "Attempt: bred before",
  "r.b.psi.wc"   = "Attempt: hatch origin (captive- vs wild-hatched)",
  "r.p.sE" = "Nest survival: egg to hatch (probability)",
  "r.p.sN" = "Nest survival: nestling to fledging (probability)",
  "r.b.chel.E" = "Egg survival: chelated during nesting",
  "r.b.chel.N" = "Nestling survival: chelated during nesting",
  "r.b.par"    = "Nest survival: a parent died during the attempt",
  "r.b.s.bl"   = "Nest survival: current BLL",
  "r.b.s.bllag" = "Nest survival: last year's BLL",
  "r.b.s.cum"  = "Nest survival: cumulative BLL",
  "r.b.s.bb"   = "Nest survival: bred before",
  "r.b.s.wc"   = "Nest survival: hatch origin (captive- vs wild-hatched)",
  "r.sd.yr"    = "Nest survival: SD among years",
  "r.p.dE" = "Nest detection: egg stage",
  "r.p.dN" = "Nest detection: nestling stage",
  "r.b.d.bb" = "Nest detection: bred before",
  "r.b.dF"   = "Nest detection: extra for nests failing at egg stage",
  "r.p.dep"  = "Young alive at next season",
  "r.bA" = "Nesting behaviour recorded: laid, nest not found",
  "r.bN" = "Nesting behaviour recorded: nonbreeder (false positive)",
  "r.bR" = "Nesting behaviour recorded: rearing"
)
par_grp <- function(p) ifelse(grepl("^(Factor|Frailty)", par_desc[p]), "Shared individual factor",
                              ifelse(grepl("^(Field test|Blood sampling)", par_desc[p]), "Field test and sampling",
                                     ifelse(grepl("^(BLL|Sex)", par_desc[p]), "Blood lead",
                                            ifelse(grepl("^(Carcass|Cause of death|Year effect)", par_desc[p]), "Death detection and year effects",
                                                   ifelse(grepl("^(Attempt|Nest|Egg|Nestling|Young)", par_desc[p]), "Reproduction",
                                                          "Mortality and HPAI exposure")))))
mu_rho_i <- grep("^mu\\.rho\\.i\\[", colnames(samps), value = TRUE)
par_desc <- c(par_desc, setNames(paste0("Live HPAI diagnosis: outbreak year ", seq_along(mu_rho_i)), mu_rho_i))
ptab_cols <- intersect(names(par_desc), colnames(samps))
coef_like <- grepl("^(deltas|kappas)\\[|^r\\.b\\.", ptab_cols)
in_fit <- !coef_like | vapply(ptab_cols, used_in, TRUE)
if (!any(grepl("lambda.m", code_txt, fixed = TRUE))) in_fit[ptab_cols == "lambda.m"] <- FALSE
ptab_cols <- ptab_cols[in_fit]
ptab_cols <- ptab_cols[apply(samps[, ptab_cols, drop = FALSE], 2, sd) > 0]   # drop constants
pml <- coda::as.mcmc.list(lapply(post, function(p) coda::mcmc(as.matrix(p$samples)[, ptab_cols, drop = FALSE])))
q <- function(pr) apply(samps[, ptab_cols, drop = FALSE], 2, quantile, pr)
ptab <- data.frame(group = par_grp(ptab_cols), parameter = ptab_cols,
                   description = unname(par_desc[ptab_cols]),
                   median = apply(samps[, ptab_cols, drop = FALSE], 2, median),
                   lo95 = q(0.025), hi95 = q(0.975), lo80 = q(0.1), hi80 = q(0.9),
                   Rhat = if (length(post) > 1) coda::gelman.diag(pml, multivariate = FALSE,
                                                                  autoburnin = FALSE)$psrf[, 1] else NA,
                   n.eff = round(coda::effectiveSize(pml)), row.names = NULL)
# Probability of direction: share of draws with the same sign as the median.
# Only for effects where 0 means "no effect" (slopes, offsets, loadings,
# correlations); NA for intercepts, probabilities, SDs and the like.
pd_ok <- grepl("^(deltas|kappas)\\[|^r\\.b\\.|^lambda\\.|^R\\[|^(d\\.one|log\\.bias|b\\.samp)$", ptab$parameter)
ptab$pd <- NA_real_
ptab$pd[pd_ok] <- vapply(ptab$parameter[pd_ok], function(cn) {
  x <- samps[, cn]; max(mean(x > 0), mean(x < 0)) }, 0)
ptab$pd <- round(ptab$pd, 3)
ptab <- ptab[, c(setdiff(names(ptab), c("pd", "Rhat", "n.eff")), "pd", "Rhat", "n.eff")]
ptab[c("median", "lo95", "hi95", "lo80", "hi80")] <- lapply(ptab[c("median", "lo95", "hi95", "lo80", "hi80")], signif, 3)
ptab$Rhat <- round(ptab$Rhat, 3)
grp_order <- c("Blood lead", "Field test and sampling", "Mortality and HPAI exposure",
               "Death detection and year effects", "Reproduction", "Shared individual factor")
ptab <- ptab[order(match(ptab$group, grp_order)), ]
cat("\nParameter estimates (median and 95% CrI; terms not in the fitted model left out):\n")
print(ptab[, c("group", "description", "median", "lo95", "hi95", "pd", "Rhat", "n.eff")], row.names = FALSE, right = FALSE)
cat("Not in the fitted model (left out):",
    paste(intersect(names(par_desc), colnames(samps))[!in_fit], collapse = ", "), "\n")
write.csv(ptab, file.path(out_dir, paste0("parameter-estimates-", label, ".csv")), row.names = FALSE)

#############################################################################
# 2. Posterior correlations (lead hazard; reproduction intercepts and slopes)
#############################################################################
lead_cols <- intersect(c("l.mus[3]", paste0("kappas[", 9:15, "]"), "log.bl50", "lead.slope"),
                       colnames(samps))
lead_cols <- lead_cols[apply(samps[, lead_cols, drop = FALSE], 2, sd) > 0]
rep_cols  <- intersect(c("r.a.psi[1]", "r.b.psi.bl", "r.b.psi.age", "r.b.psi.bb", "r.a.sE",
                         "r.a.sN", "r.b.s.bl", "r.b.s.bllag", "r.b.s.bb", "r.a.dE", "r.a.dN", "r.b.d.bb",
                         "r.b.dF", "lambda.r", "lambda.s"), colnames(samps))
for (cc in list(lead = lead_cols, reproduction = rep_cols)) {
  r <- round(cor(samps[, cc]), 2)
  print(r)
}
write.csv(round(cor(samps[, lead_cols]), 2), file.path(out_dir, paste0("correlations-lead-", label, ".csv")))
write.csv(round(cor(samps[, rep_cols]), 2), file.path(out_dir, paste0("correlations-repro-", label, ".csv")))

#############################################################################
# 3. Posterior predictive checks
#############################################################################
# live lead diagnoses are not in y (lead exposure enters through blood tests)
groups <- list(alive.hpai.diag = 2, dead.lead = 6:7,
               dead.hpai = 5, dead.other = 8:11, dead.undiagnosed = 12)
nG <- length(groups)
repro.model <- !is.null(datl$r.y10)

#############################################################################
# Inputs for the compiled sampler
#############################################################################
grp <- sapply(groups, function(g) as.numeric(1:13 %in% g))          # [13, nG] category membership
old <- if (is.null(constl$agec)) matrix(0, nind, nyr) else
  1 * (!is.na(constl$agec) & constl$agec >= old.age)
l.idx  <- cbind(constl$l.indiv.ind, constl$l.time.ind)
f.idx  <- rbind(cbind(constl$f.indiv.ind, constl$f.time.ind),
                cbind(constl$indiv.ind.h, constl$time.ind.h),
                cbind(constl$indiv.ind.l, constl$time.ind.l))
av.idx <- cbind(constl$av.i, constl$av.t)
key <- function(x) paste(x[, 1], x[, 2])
s.obs <- av.idx[datl$samp == 1, , drop = FALSE]
q.lab <- mean(key(s.obs) %in% key(l.idx))     # share of sampled bird-years with a lab test
q.fld <- mean(key(s.obs) %in% key(f.idx))     # ... with a field test

# Field tests are summarized as the share falling in fixed BLL ranges (field
# scale; 15 ug/dL field = 27 lab). Censored-low results count in the lowest
# range and censored-high in the highest, for both observed and replicate
# tests, so the comparison doesn't depend on which results were reported as
# censored (which wasn't consistent).
f.breaks <- c(3.3, 10, 15, 65)

# Output columns per replicate
stat.names <- c(names(groups), "old.dead.recovered", "old.dead.lead",
                "lab.mean.log", "lab.sd.log", "lab.prop.over27",
                "field.p.le3.3", "field.p.3.3to10", "field.p.10to15", "field.p.15to65", "field.p.ge65",
                "total.sampled")
nS <- length(stat.names)                      # number of overall statistics
off.ann  <- nS                                # then annual fate counts [group, year]
off.samp <- nS + nG * nyr                     # then annual number sampled [year]
off.r    <- off.samp + nyr                    # then reproduction: counts in categories 1-15,
#   then behaviour recorded in found nests
off.rfd  <- off.r + 16                        # then annual nests found [year]
off.rfl  <- off.rfd + nyr                     # then annual nests fledged [year]
n.out    <- off.rfl + nyr

# reproduction inputs (dummies when the model has no reproduction submodel)
nR <- if (repro.model) length(datl$r.y10) else 0
nB <- if (repro.model) length(datl$r.behf) else 0
r.y.names   <- if (repro.model) paste0("r.y10[", seq_len(nR), "]") else "p"   # row order
r.beh.names <- if (repro.model) paste0("r.behf[", seq_len(nB), "]") else "p"
r.t.idx     <- if (repro.model) constl$r.t else 1

#############################################################################
# Run in parallel: each worker compiles once, then simulates its draws
#############################################################################
draws <- samps[round(seq(1, nrow(samps), length.out = n.draws)), ]

# Each worker defines the compiled sampler itself (nimbleFunctions with a
# setup step can't be passed between R sessions), builds and compiles the
# model once, then simulates its share of the draws.

#############################################################################
# ppc_worker(): complete, annotated
#
# Runs on ONE parallel worker (one R session). It builds and compiles its own
# copy of the model and the posterior predictive sampler, then simulates a
# replicate dataset for each posterior draw assigned to it and returns a
# matrix of summary statistics (one row per draw) plus timing.
#############################################################################

ppc_worker <- function(idx,          # row numbers of `draws` this worker handles
                       draws,        # matrix of posterior draws (rows) x parameters (named columns)
                       mycode,       # the nimbleCode model definition
                       constl, datl, # constants and data, as used in the fit
                       inits,        # starting values (only so the model can be built)
                       par.nodes,    # names of the parameters copied in from the posterior
                       args,         # list of other setup inputs (see setup below)
                       px_alias) {   # TRUE: older lead-curve fits call calc_px for the curve
  
  # Each worker is a fresh R session: load packages and the model's
  # nimbleFunctions (calc_px, calc_po, reproduction matrices).
  library(nimble); library(nimbleEcology)
  source("R/model-functions.R")
  if (px_alias) assign("calc_px", calc_px_curve, envir = .GlobalEnv)
  
  # ---- compiled sampler: copy draw, recalculate, simulate, tally ----
  # A nimbleFunction has two parts:
  #   setup: plain R, run ONCE when the function is created. It works out
  #          everything that doesn't change between draws (which nodes to
  #          recalculate, sizes, indices) so the run code doesn't redo it.
  #   run:   translated to C++ and compiled. This is the fast loop over draws.
  ppcSampler <- nimbleFunction(
    setup = function(model,      # the (uncompiled) model; compiled together with this function
                     parCols,    # element-level names of posterior quantities, e.g. "kappas[3]",
                     #   in the same order as the columns of S passed to run()
                     parNodes,   # the same quantities at the variable level, e.g. "kappas"
                     mixed,      # TRUE: redraw latent BLL deviations; FALSE: keep posterior latent BLL
                     first,      # each bird's first year in the model
                     grp,        # [13 categories x groups] 0/1: which observed fate categories count
                     #   toward each fate group (e.g. dead.lead = categories 6, 7)
                     old,        # [bird x year] 0/1: bird-year at or above the older-bird age cutoff
                     avI, avT,   # bird and year of each "available" bird-year (could be sampled)
                     lIdx, fIdx, # [n x 2] bird and year of each observed lab test and field test
                     #   (field includes censored tests)
                     qLab, qFld, # observed share of sampled bird-years with a lab / field test
                     #   (used only in mixed mode)
                     fBreaks,    # field-scale BLL range boundaries: 3.3, 10, 15, 65 ug/dL
                     logThresh,  # log(27), the anchor of the field calibration curve
                     nG,         # number of fate groups
                     nS,         # number of overall statistics (last one = total sampled)
                     offAnn,     # column offset where the annual fate counts start in the output
                     offSamp,    # column offset where the annual numbers sampled start
                     nOut,       # total number of output columns
                     # reproduction (integrated model); dummies when absent
                     nR, nB,     # number of female-seasons, number of found-nest behaviour records
                     rT,         # year (column of y) of each female-season
                     rYNames,    # element names r.y10[1..nR], in row order
                     rBehNames,  # element names r.behf[1..nB]
                     offR, offRFd, offRFl) {  # output offsets: categories, annual found, annual fledged
      
      # Deterministic nodes to recompute after loading a draw: everything
      # downstream of the loaded parameters (hazards, px, po, latent BLL
      # pieces, p.samp, mu.obs...). self = FALSE excludes the loaded
      # quantities themselves, so values set directly (e.g. ind.eff, frail,
      # eps, nu.f) aren't overwritten. In mixed mode the deviations z.vec are
      # redrawn, so everything downstream of them is included as well.
      # reproduction year effects as their own nodes (r.z.yr) only in fits
      # where they are independent; in REPS fits they are eps[5, ] (loaded)
      hasRZ <- nR > 0 && "r.z.yr" %in% model$getVarNames()
      calcNodes <- model$getDependencies(c(parNodes, if (mixed) "z.vec", if (hasRZ) "r.z.yr"),
                                         self = FALSE, determOnly = TRUE)
      
      # Data nodes to simulate: the fate histories y and the sampling
      # indicators samp. (Blood tests are simulated by hand below, because
      # censored field tests are stored as zero-data tricks, not as values.)
      rp <- 1 * (nR > 0)                     # reproduction submodel present (1/0)
      rz <- 1 * hasRZ                        # separate reproduction year effects to redraw (1/0)
      simNodes  <- model$expandNodeNames(c("y", "samp", if (nR > 0) c("r.y10", "r.behf")))
      
      # Latent BLL deviations (alive bird-years), redrawn in mixed mode.
      zNodes    <- model$expandNodeNames("z.vec")
      # Reproduction year effects, redrawn for every replicate (not monitored).
      # Without a reproduction submodel this is a dummy that is never used.
      rZNodes   <- if (hasRZ) model$expandNodeNames("r.z.yr") else zNodes
      
      # Sizes used for loop bounds in run().
      nind <- length(first); nyr <- dim(old)[2]; nAv <- length(avI)
      nL <- dim(lIdx)[1]; nF <- dim(fIdx)[1]
      
      # nimble's compiled code can't branch on an R logical from setup
      # directly, so store mixed as a number (1/0).
      mx <- 1 * mixed
      
      # Range boundaries on the log scale, to compare with simulated log values.
      lfb <- log(fBreaks)
      
      # Scalar parameters read with values() inside run(). (Accessing scalar
      # nodes as model$x inside compiled code returns a length-1 array, so
      # values() is the reliable way to get plain numbers.)
      scalNodes <- c("sd.l.lead", "sd.f.lead", "log.bias", "nu.f", "beta.f", "gamma.f")
    },
    
    run = function(S = double(2)) {    # S: [draws x parameters] for this worker, columns in parCols order
      nD <- dim(S)[1]
      out <- matrix(0, nrow = nD, ncol = nOut)   # one row of statistics per draw
      
      for (j in 1:nD) {
        # 1. Load posterior draw j into the model (all parameters at once).
        values(model, parCols) <<- S[j, ]
        
        # 2. Mixed mode: replace the posterior deviations with new draws
        #    from their distribution, so latent BLL is regenerated from the
        #    process model rather than taken from the posterior.
        if (mx == 1) model$simulate(zNodes)
        if (rz == 1) model$simulate(rZNodes)   # reproduction year effects (not in REPS fits)
        
        # 3. Recompute everything downstream: latent BLL (mixed mode),
        #    hazards, transition and observation matrices, sampling
        #    probabilities, mu.obs.
        model$calculate(calcNodes)
        
        # 4. Simulate replicate data. includeData = TRUE is needed because y
        #    and samp are data nodes, which simulate() otherwise leaves alone.
        #    y is drawn with dDHMMo's random generator: each bird's true
        #    state and observation sequence from px and po.
        model$simulate(simNodes, includeData = TRUE)
        
        # ---- fates: totals and annual counts by group ----
        # Only years after each bird's first year count, as in the likelihood.
        for (i in 1:nind) {
          for (t in (first[i] + 1):nyr) {
            yy <- model$y[i, t]                       # simulated observed category, 1-13
            for (g in 1:nG) {
              if (grp[yy, g] == 1) {
                out[j, g] <- out[j, g] + 1            # overall total for group g
                # annual count: columns offAnn + 1 ... are [group 1 years 1..nyr,
                # group 2 years 1..nyr, ...]
                out[j, offAnn + (g - 1) * nyr + t] <- out[j, offAnn + (g - 1) * nyr + t] + 1
              }
            }
            if (old[i, t] == 1) {                     # older birds only
              if (yy >= 5 & yy <= 12) out[j, nG + 1] <- out[j, nG + 1] + 1   # any recovered carcass
              if (yy == 6 | yy == 7)  out[j, nG + 2] <- out[j, nG + 2] + 1   # recovered lead death
            }
          }
        }
        
        # ---- sampling ----
        # Total sampled (last overall statistic, column nS) and number
        # sampled in each year.
        for (k in 1:nAv) {
          out[j, nS] <- out[j, nS] + model$samp[k]
          out[j, offSamp + avT[k]] <- out[j, offSamp + avT[k]] + model$samp[k]
        }
        
        # ---- reproduction: observation categories, annual found/fledged ----
        # categories: 1-3, 15 found and failed; 4-9, 12-14 fledged (found as
        # egg, nestling or only as a fledgling; young's status known or not);
        # 10, 11 no nest found, with or without nesting behaviour
        if (rp == 1) {
          yv <- values(model, rYNames)
          for (k in 1:nR) {
            yc <- yv[k]
            out[j, offR + yc] <- out[j, offR + yc] + 1
            if (yc < 10 | yc > 11) out[j, offRFd + rT[k]] <- out[j, offRFd + rT[k]] + 1
            if ((yc >= 4 & yc <= 9) | (yc >= 12 & yc <= 14))
              out[j, offRFl + rT[k]] <- out[j, offRFl + rT[k]] + 1
          }
          bv <- values(model, rBehNames)
          for (f in 1:nB) out[j, offR + 16] <- out[j, offR + 16] + bv[f]
        }
        
        # ---- blood lead tests ----
        # Simulated by hand on the log scale, from mu.obs (latent BLL plus the
        # single-occasion offset).
        sc3 <- values(model, scalNodes)
        sdl <- sc3[1]; sdf <- sc3[2]; lb <- sc3[3]; nuf <- sc3[4]; bf <- sc3[5]; gf <- sc3[6]
        # running sums for lab tests: count, sum, sum of squares, count above 27
        nl <- 0; sl <- 0; ssl <- 0; o27 <- 0
        fb <- numeric(5); nf <- 0                # field tests per BLL range, total
        
        if (mx == 1) {
          # Mixed mode: tests go to the bird-years THIS replicate sampled.
          # Each gets a lab test with probability qLab and a field test with
          # probability qFld, the observed shares. (Lab tests in reality were
          # selective, which this can't reproduce, so lab statistics are
          # interpreted only in conditional mode.)
          for (k in 1:nAv) {
            if (model$samp[k] == 1) {
              mo <- model$mu.obs[avI[k], avT[k]]
              if (runif(1) < qLab) {
                v <- rnorm(1, mo, sdl)                           # lab: normal error on log scale
                nl <- nl + 1; sl <- sl + v; ssl <- ssl + v^2
                if (v > log(27)) o27 <- o27 + 1
              }
              if (runif(1) < qFld) {
                # field: saturating calibration curve for the mean, plus a
                # t-distributed error (standard normal / sqrt(chi-square / df)
                # is a standard t draw, scaled by sdf)
                # calibrated mean: straight line when gamma.f = 0 (LINCAL fits)
                if (gf < 1e-8) cm <- bf * (mo - logThresh)
                else cm <- bf * (1 - exp(-gf * (mo - logThresh))) / gf
                v <- logThresh - lb + cm +
                  sdf * rnorm(1, 0, 1) / sqrt(rchisq(1, nuf) / nuf)              # t error
                # assign to a BLL range: b = 1 (<= 3.3), 2, 3, 4, 5 (> 65).
                # Values beyond the reporting limits fall in the end ranges,
                # exactly as censored observed tests are counted.
                b <- 1
                for (q in 1:4) { if (v > lfb[q]) b <- q + 1 }
                fb[b] <- fb[b] + 1; nf <- nf + 1
              }
            }
          }
        } else {
          # Conditional mode: tests at the bird-years that were actually
          # tested, using each bird-year's posterior latent BLL. This tests
          # the measurement models only.
          for (k in 1:nL) {
            v <- rnorm(1, model$mu.obs[lIdx[k, 1], lIdx[k, 2]], sdl)
            nl <- nl + 1; sl <- sl + v; ssl <- ssl + v^2
            if (v > log(27)) o27 <- o27 + 1
          }
          for (k in 1:nF) {
            mo2 <- model$mu.obs[fIdx[k, 1], fIdx[k, 2]]
            if (gf < 1e-8) cm <- bf * (mo2 - logThresh)
            else cm <- bf * (1 - exp(-gf * (mo2 - logThresh))) / gf
            v <- logThresh - lb + cm +
              sdf * rnorm(1, 0, 1) / sqrt(rchisq(1, nuf) / nuf)                  # t error
            b <- 1
            for (q in 1:4) { if (v > lfb[q]) b <- q + 1 }
            fb[b] <- fb[b] + 1; nf <- nf + 1
          }
        }
        
        # Lab summaries from the running sums (log scale): mean, sample SD,
        # share above 27 ug/dL. Then the share of field tests in each range.
        out[j, nG + 3] <- sl / nl
        out[j, nG + 4] <- sqrt((ssl - nl * (sl / nl)^2) / (nl - 1))
        out[j, nG + 5] <- o27 / nl
        for (b in 1:5) out[j, nG + 5 + b] <- fb[b] / nf
      }
      returnType(double(2))
      return(out)
    })
  
  # ---- build the model, create and compile the sampler, run it ----
  tm <- c(build = 0, compile = 0, simulate = 0)       # minutes per phase, reported back
  
  # Build the model in R. calculate = FALSE skips the slow uncompiled full
  # calculation (constant nodes are filled after compiling instead), and
  # check = FALSE skips NIMBLE's model checks, which aren't needed here.
  tm["build"] <- system.time(
    m <- nimbleModel(mycode, constants = constl, data = datl, inits = inits,
                     calculate = FALSE, check = FALSE)
  )[3]
  
  # Element-level names of the posterior quantities to load, in the order
  # the model expects; stop early if any weren't monitored in the fit.
  par.cols <- m$expandNodeNames(par.nodes, returnScalarComponents = TRUE)
  missing <- setdiff(par.cols, colnames(draws))
  if (length(missing)) stop("Not monitored: ", paste(head(missing), collapse = ", "))
  
  # Create the sampler for this model: setup runs now, with the inputs in args.
  sm <- do.call(ppcSampler, c(list(model = m, parCols = par.cols, parNodes = par.nodes), args))
  
  # Compile the model, then the sampler in the same project so it can
  # operate on the compiled model.
  tm["compile"] <- system.time({ cm <- compileNimble(m); csm <- compileNimble(sm, project = m) })[3]
  
  cm$calculate()   # fills constant nodes (e.g. p, centered.cat); fast once compiled
  
  # Seed per worker so each worker's random draws differ, but runs are
  # reproducible; then simulate this worker's share of the draws.
  set.seed(idx[1])
  tm["simulate"] <- system.time(res <- csm$run(draws[idx, par.cols, drop = FALSE]))[3]
  
  list(out = res, time = tm)                          # statistics and timing
}

# Parameters copied in from the posterior: every candidate the fit saved
# (stochastic parameters and the deterministic quantities that carry them,
# e.g. ind.eff for z.ind); the logit-scale r.a.* are recomputed from r.p.*
candidates <- c("mus", "kappas", "mu.r", "mu.rho.i", "mu.rho.m", "eps", "sex",
                "mu.blood.lead", "deltas", "ind.eff", "phi", "sd.pred", "sd.ind", "d.one",
                "sd.tot", "p.ind",                     # VARPAR fits: sd.tot scales blood.lead.sc (sampling model)
                "sd.l.lead", "sd.f.lead", "log.bias", "a.samp", "b.samp", "yr.samp",
                "nu.f", "beta.f", "gamma.f", "log.bl50", "log.lead.slope",
                "z.frail", "lambda.r", "lambda.s", "lambda.m", "frail",        # (frail: older fits)
                "r.p.psi", "r.p.sE", "r.p.sN", "r.p.dE", "r.p.dN", "r.p.dep", "r.bA", "r.bN", "r.bR",
                "r.sd.yr", "r.b.psi.age", "r.b.psi.age2", "r.b.psi.bl", "r.b.psi.bb", "r.b.psi.wc",
                "r.b.s.bl", "r.b.s.bllag", "r.b.s.bb", "r.b.s.wc", "r.b.chel.E", "r.b.chel.N", "r.b.par",
                "r.b.d.bb", "r.b.dF",
                if (!mixed) "mu.bl")                   # conditional mode: keep the posterior latent BLL
saved <- function(n) any(grepl(paste0("^", gsub(".", "\\.", n, fixed = TRUE), "(\\[|$)"), colnames(draws)))
par.nodes <- Filter(saved, candidates)
if (!mixed && !("mu.bl" %in% par.nodes)) stop("conditional mode needs mu.bl in the fit's draws")
args <- list(mixed = mixed, first = first, grp = grp, old = old,
             avI = constl$av.i, avT = constl$av.t, lIdx = l.idx, fIdx = f.idx,
             qLab = q.lab, qFld = q.fld, fBreaks = f.breaks, logThresh = constl$log.thresh,
             nG = nG, nS = nS, offAnn = off.ann, offSamp = off.samp, nOut = n.out,
             nR = nR, nB = nB, rT = r.t.idx, rYNames = r.y.names, rBehNames = r.beh.names,
             offR = off.r, offRFd = off.rfd, offRFl = off.rfl)
chunks <- if (cpus == 1) list(1:n.draws) else split(1:n.draws, cut(1:n.draws, cpus, labels = FALSE))
# send workers only the columns they load (the fit monitors many latent
# quantities that the PPC doesn't need), to keep memory down
keep.cols <- grepl(paste0("^(", paste(gsub(".", "\\.", par.nodes, fixed = TRUE), collapse = "|"), ")(\\[|$)"),
                   colnames(draws))
draws <- draws[, keep.cols, drop = FALSE]
rm(samps); invisible(gc())
cat("PPC:", cpus, "workers,", ncol(draws), "columns of", nrow(draws), "draws\n")

t0 <- Sys.time()
cl <- makeCluster(cpus)
clusterCall(cl, setwd, getwd())                     # workers source R/model-functions.R
res <- parLapply(cl, chunks, ppc_worker, draws = draws, mycode = mycode, constl = constl,
                 datl = datl, inits = ppc.inits, par.nodes = par.nodes, args = args,
                 px_alias = px_alias)
stopCluster(cl)
cat("PPC simulations done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
out <- do.call(rbind, lapply(res, `[[`, "out"))
print(round(sapply(res, `[[`, "time") / 60, 1))   # minutes per phase (rows) for each worker (columns)

rep.stats <- out[, 1:nS]; colnames(rep.stats) <- stat.names
rep.ann   <- array(out[, off.ann + 1:(nG * nyr)], c(nrow(out), nyr, nG),
                   dimnames = list(NULL, NULL, names(groups)))
rep.samp  <- out[, off.samp + 1:nyr]
if (repro.model) {
  rep.rcat <- out[, off.r + 1:15, drop = FALSE]
  rep.rbeh <- out[, off.r + 16]
  rep.rfd  <- out[, off.rfd + 1:nyr, drop = FALSE]
  rep.rfl  <- out[, off.rfl + 1:nyr, drop = FALSE]
}

#############################################################################
# Observed statistics (same definitions as in the compiled sampler)
#############################################################################
mask <- outer(1:nind, 1:nyr, function(i, t) t > first[i])
y.obs <- datl$y; y.obs[!mask] <- NA
# field values: stored on the log scale (log.field) in the current model
field.raw <- if (!is.null(datl$log.field)) exp(datl$log.field) else datl$field.blood.lead.long
lf <- log(field.raw); ll <- log(datl$lab.blood.lead.long)
# observed field tests by BLL range: reported values by value, censored at the ends
fcount <- table(cut(field.raw, c(-Inf, f.breaks, Inf)))
fcount[1] <- fcount[1] + constl$N.low; fcount[5] <- fcount[5] + constl$N.high
field.bins <- setNames(as.numeric(fcount) / sum(fcount),
                       c("field.p.le3.3", "field.p.3.3to10", "field.p.10to15", "field.p.15to65", "field.p.ge65"))
obs <- c(sapply(groups, function(g) sum(y.obs %in% g)),
         old.dead.recovered = sum(y.obs %in% 5:12 & old == 1),
         old.dead.lead      = sum(y.obs %in% 6:7 & old == 1),
         lab.mean.log = mean(ll), lab.sd.log = sd(ll), lab.prop.over27 = mean(ll > log(27)),
         field.bins,
         total.sampled = sum(datl$samp))
obs.ann  <- sapply(groups, function(g) colSums(matrix(y.obs %in% g, nind, nyr)))
obs.samp <- sapply(1:nyr, function(t) sum(datl$samp[constl$av.t == t]))

#############################################################################
# Bayesian p-values, flagged years, plots
#############################################################################
pval <- function(x, o) mean(x > o) + 0.5 * mean(x == o)
ppc.table <- data.frame(statistic = names(obs), observed = obs,
                        rep.median = apply(rep.stats, 2, median),
                        rep.lo = apply(rep.stats, 2, quantile, 0.025),
                        rep.hi = apply(rep.stats, 2, quantile, 0.975),
                        p = sapply(names(obs), function(s) pval(rep.stats[, s], obs[s])))
ppc.table$flag <- ifelse(ppc.table$p < 0.05 | ppc.table$p > 0.95, "check", "")
rownames(ppc.table) <- NULL
print(ppc.table, digits = 3)
write.csv(ppc.table, file.path(out_dir, paste0("ppc-table-", tag, ".csv")), row.names = FALSE)

#############################################################################
# Reproduction: observed vs replicate (integrated model)
#############################################################################
# Summaries of the 15 observation categories. The shares of fledged nests
# first found as egg / nestling / fledgling check nest detection; failed nests
# found and no-nest seasons (with and without behaviour) check undetected
# failures and attempt probability.
repro_summ <- function(C, beh) {        # C: [replicates x 15] category counts
  s <- function(k) rowSums(C[, k, drop = FALSE])
  fl <- s(c(4:9, 12:14))
  cbind(nests.found = s(c(1:9, 12:15)), fledged = fl,
        failed.found = s(c(1:3, 15)), failed.egg = s(1), failed.nestling = s(2:3),
        failed.stage.unknown = s(15),
        no.nest.behavior = s(10), no.nest.no.behavior = s(11),
        young.alive.next = s(7:9), young.died = s(4:6),
        p.fledged.found.egg = s(c(4, 7, 12)) / fl,
        p.fledged.found.nestling = s(c(5, 8, 13)) / fl,
        p.fledged.only.fledgling = s(c(6, 9, 14)) / fl,
        p.behavior.found.nests = beh / nB)
}
if (repro.model) {
  obs.rcat <- matrix(tabulate(datl$r.y10, 15), 1)
  r.obs  <- repro_summ(obs.rcat, sum(datl$r.behf))[1, ]
  r.rep  <- repro_summ(rep.rcat, rep.rbeh)
  ppc.repro <- data.frame(statistic = names(r.obs), observed = r.obs,
                          rep.median = apply(r.rep, 2, median, na.rm = TRUE),
                          rep.lo = apply(r.rep, 2, quantile, 0.025, na.rm = TRUE),
                          rep.hi = apply(r.rep, 2, quantile, 0.975, na.rm = TRUE),
                          p = sapply(names(r.obs), function(s) pval(r.rep[, s], r.obs[s])))
  ppc.repro$flag <- ifelse(ppc.repro$p < 0.05 | ppc.repro$p > 0.95, "check", "")
  rownames(ppc.repro) <- NULL
  print(ppc.repro, digits = 3)
  write.csv(ppc.repro, file.path(out_dir, paste0("ppc-repro-table-", tag, ".csv")), row.names = FALSE)
  obs.rfd <- tabulate(constl$r.t[!(datl$r.y10 %in% 10:11)], nyr)
  obs.rfl <- tabulate(constl$r.t[datl$r.y10 %in% c(4:9, 12:14)], nyr)
}

ann_band <- function(R) apply(R, 2, quantile, c(0.025, 0.5, 0.975))
flag_rows <- function(o, b, name, yrs) {
  out <- which(o < b[1, ] | o > b[3, ])
  if (length(out)) data.frame(statistic = name, year = yrs[out], observed = o[out], lo = b[1, out], hi = b[3, out])
}
yrs <- 2:nyr
flag.years <- do.call(rbind, c(
  lapply(names(groups), function(g) flag_rows(obs.ann[yrs, g], ann_band(rep.ann[, yrs, g]), g, yrs)),
  list(flag_rows(obs.samp, ann_band(rep.samp), "sampled", 1:nyr))))
if (repro.model) {
  ryrs <- sort(unique(constl$r.t))
  flag.years <- rbind(flag.years,
                      flag_rows(obs.rfd[ryrs], ann_band(rep.rfd[, ryrs, drop = FALSE]), "repro.nests.found", ryrs),
                      flag_rows(obs.rfl[ryrs], ann_band(rep.rfl[, ryrs, drop = FALSE]), "repro.fledged", ryrs))
}
print(flag.years)

plot_band <- function(x, o, b, main) {
  plot(x, o, type = "n", ylim = range(0, o, b), xlab = "Year index", ylab = "Count", main = main)
  polygon(c(x, rev(x)), c(b[1, ], rev(b[3, ])), col = "grey85", border = NA)
  lines(x, b[2, ], col = "grey40")
  points(x, o, pch = 16, cex = 0.7, col = ifelse(o < b[1, ] | o > b[3, ], "red", "black"))
}
pdf(file.path(out_dir, paste0("ppc-plots-", tag, ".pdf")), width = 10, height = 7)
par(mfrow = c(2, 3), mar = c(4, 4, 2, 1))
for (g in names(groups)) plot_band(yrs, obs.ann[yrs, g], ann_band(rep.ann[, yrs, g]), g)
par(mfrow = c(1, 1))
plot_band(1:nyr, obs.samp, ann_band(rep.samp), "Birds sampled")
par(mfrow = c(4, 5), mar = c(3, 3, 2, 1))
for (s in names(obs)) {
  hist(rep.stats[, s], breaks = 30, col = "grey85", border = "white", main = s, xlab = "")
  abline(v = obs[s], col = "red", lwd = 2)
}
if (repro.model) {
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  plot_band(ryrs, obs.rfd[ryrs], ann_band(rep.rfd[, ryrs, drop = FALSE]), "Nests found")
  plot_band(ryrs, obs.rfl[ryrs], ann_band(rep.rfl[, ryrs, drop = FALSE]), "Nests fledged")
  par(mfrow = c(4, 4), mar = c(3, 3, 2, 1))
  for (s in names(r.obs)) {
    hist(r.rep[, s], breaks = 30, col = "grey85", border = "white", main = s, xlab = "")
    abline(v = r.obs[s], col = "red", lwd = 2)
  }
}
dev.off()