## =====================================================================
## Population viability analysis (PVA) driven by the integrated BLL +
## mortality + reproduction model (fit-model.R).
##
## Individual-based, female-only, wild (free-flying) population; captive
## releases are the only input from captivity. Every vital rate comes from
## joint posterior draws (the same draws in every scenario); the sex ratio
## of young (omega) and the management settings are the only other inputs.
##
## Each simulated female carries: age, hatch origin (wc), individual BLL
## effect, AR(1) BLL deviation, cumulative BLL, past exposure years, last
## year's chelation, last season's breeding state, whether she has bred
## before, and her breeding-propensity factor score.
##
## Each year, for every female:
##   latent BLL -> chelation decision
##   reproduction (age >= min_breed_age):
##     attempt  psi = ilogit(r.a.psi[prev] + age + age^2 + BLL + bred-before
##                           + wc + lambda.r * z)
##     egg      sE  = ilogit(r.a.sE + chel + parent death + BLL + bred-before
##                           + wc + year + lambda.s * z)
##     nestling sN  = same with r.a.sN and r.b.chel.N
##     young alive at next season = ilogit(r.a.dep)
##   survival: S = exp(-mO) [1 - eH (1 - e^-mH)] [1 - eL (1 - e^-mL)],
##             with lambda.m * z on the hazards it loads on in the fit
##   latent BLL includes deltas[11] * last year's exposure probability when
##             the fit has it (0 in a bird's first year)
##   coefficients not in the fitted model's code are set to 0
##   nest survival includes r.b.s.bllag * last year's BLL when the fit has it
##   recruits: young alive at next season, female with prob. omega,
##             enter at age 1 (mother must survive unless set otherwise)
##   releases: releases_now captive-hatched females per year at release_age_now
##             (status quo and release scenarios only; see section 4)
##
## Reproductive states (last season), indexing r.a.psi:
##   1 nonbreeder -> psi[1]           4 fledged, young died -> psi[3]
##   2 failed egg -> psi[2]           5 fledged, young alive (rearing) -> psi[4]
##   3 failed nestling -> psi[2]      6 rearing year, no attempt -> psi[5]
##
## Starting population: the wild females alive in the last data year, with
## their age, hatch origin, last breeding state and experience (from the
## reproduction data) and their own lead history from the fit (posterior
## median cumulative BLL, mean exposure years and individual BLL effect).
## =====================================================================

library(parallel)
RNGkind("L'Ecuyer-CMRG")   # reproducible parallel streams
set.seed(2026)

## ---------------------------------------------------------------------
## 1. FILES
## ---------------------------------------------------------------------
fit_file <- "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-2026-12-10.rdata"  # main fit
# (all fits are in outputs/fits/; new ones from fit-model.R are integrated-step-<date>.rdata)
out_dir  <- "outputs/pva"
run_tag  <- format(Sys.Date())
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------------
## 2. FIT: posterior draws, constants, data
## ---------------------------------------------------------------------
fit <- new.env()
load(fit_file, envir = fit)
constl <- fit$constl; datl <- fit$datl; repro.meta <- fit$repro.meta
for (nm in c("constl", "datl", "repro.meta", "post"))
  if (is.null(fit[[nm]])) stop(fit_file, " has no '", nm, "' (saved by fit-model.R)")
nyr <- constl$nyr
samps <- do.call(rbind, lapply(fit$post, function(x) as.matrix(x$samples)))
cn <- colnames(samps)
lead_curve <- isTRUE(constl$lead.curve == 1) || all(c("log.bl50", "lead.slope") %in% cn)
# Which terms are in the fitted model? Read from the saved model code
# (commented-out terms are not in it), so parameters that were only
# sampled from their priors never enter the projection. Flags in constl are
# the fallback for fits saved without the code.
code_txt <- if (!is.null(fit$run.deets$model.code)) deparse(fit$run.deets$model.code) else character(0)
# a term is in the model if it is multiplied by something (a prior line
# such as "r.b.psi.cum ~ dnorm(...)" alone does not count)
used_in <- function(term, txt) {
  e <- gsub("([.\\[\\]])", "\\\\\\1", term, perl = TRUE)
  any(grepl(paste0(e, "\\s*\\*|\\*\\s*", e), txt, perl = TRUE))
}
in_code  <- function(term, flag_dropped)
  if (length(code_txt)) used_in(term, code_txt) else !isTRUE(flag_dropped == 1)
lead_int <- !lead_curve && in_code("kappas[14]", constl$lead.int.dropped)  # chelation x BLL, x cumulative
oh_bl    <- length(code_txt) > 0 && in_code("kappas[4]", 1)     # BLL in other/HPAI hazards
r_cum    <- length(code_txt) > 0 && in_code("r.b.psi.cum", 1)   # cumulative BLL in reproduction
if (oh_bl || r_cum)
  stop("This fit has terms pva.R does not include (BLL in the other/HPAI hazards: ", oh_bl,
       "; cumulative BLL in reproduction: ", r_cum, "). pva.R is for fits without them.")
if (!length(code_txt)) warning("No model code saved with the fit: model terms taken from constl flags")

# Coefficients that are not in the fitted model are only sampled from their
# priors: set them to 0 so they never enter the projection. Read from the
# saved model code (covers kappas[1], [5], [6], [12], deltas[10] and any
# later removals); without the code, all are kept.
nD <- sum(grepl("^deltas\\[", cn))                # 10, or 11 with lagged exposure
k_on <- vapply(1:16, function(j) !length(code_txt) || used_in(paste0("kappas[", j, "]"), code_txt), TRUE)
d_on <- vapply(1:nD, function(j) !length(code_txt) || used_in(paste0("deltas[", j, "]"), code_txt), TRUE)
if (!lead_int) k_on[c(14, 15)] <- FALSE
if (!length(code_txt)) k_on[c(4, 8)] <- FALSE      # BLL in the other/HPAI hazards (dropped)
nm_off <- function(v, on) if (any(!on)) paste0(v, "[", which(!on), "]")
# reproduction slopes (r.b.*) not in the code
rb_off <- if (length(code_txt)) Filter(function(nm) !used_in(nm, code_txt), grep("^r\\.b\\.", cn, value = TRUE)) else character(0)
# lambda.m: which hazards it loads on (mO, mH, mL), read from each hazard's
# expression in the code
code_one <- paste(code_txt, collapse = " ")
haz_txt <- function(from, to) {
  a <- regexpr(from, code_one, fixed = TRUE); b <- regexpr(to, code_one, fixed = TRUE)
  if (a < 0 || b < 0 || b < a) "" else substr(code_one, a, b)
}
lm_on <- c(O = grepl("lambda.m", haz_txt("mO[i, t] <-", "mH[i, t] <-"), fixed = TRUE),
           H = grepl("lambda.m", haz_txt("mH[i, t] <-", "mL[i, t] <-"), fixed = TRUE),
           L = grepl("lambda.m", haz_txt("mL[i, t] <-", "hH[i, t] <-"), fixed = TRUE))
if (!"lambda.m" %in% cn) lm_on[] <- FALSE
cat("Terms set to 0 (not in the fitted model):",
    paste(c(nm_off("kappas", k_on), nm_off("deltas", d_on), if (nD < 11) "deltas[11]", rb_off), collapse = ", "),
    "\nlambda.m on hazards:", if (any(lm_on)) paste(names(lm_on)[lm_on], collapse = ", ") else "none", "\n")

# VARPAR fits (sd.tot, p.ind, phi): derive sd.ind, sd.marg and sd.pred if not monitored
if (all(c("sd.tot", "p.ind", "phi") %in% cn)) {
  add <- cbind(sd.ind  = samps[, "sd.tot"] * sqrt(samps[, "p.ind"]),
               sd.marg = samps[, "sd.tot"] * sqrt(1 - samps[, "p.ind"]))
  add <- cbind(add, sd.pred = add[, "sd.marg"] * sqrt(1 - samps[, "phi"]^2))
  samps <- cbind(samps, add[, setdiff(colnames(add), cn), drop = FALSE]); cn <- colnames(samps)
}
# REPS fits: the nest-survival year effect is the 5th effect of the year-effect
# MVN, so it is drawn jointly with the other-cause and lead mortality effects
reps_mvn <- all(c("sds.time[5]", "R[5, 1]", "R[5, 2]") %in% cn)
cat("Nest-survival year effect:", if (reps_mvn) "correlated with mortality year effects (MVN)" else
  "independent (r.sd.yr)", "\n")
need <- c("mu.blood.lead", "sd.pred", "phi", "sd.ind", "sd.marg",
          paste0("deltas[", 1:nD, "]"), if (any(lm_on)) "lambda.m", paste0("l.mus[", 1:4, "]"),
          paste0("kappas[", 1:16, "]"), paste0("sds.time[", 1:2, "]"), "R[2, 1]",
          if (reps_mvn) c("sds.time[5]", "R[5, 1]", "R[5, 2]"),
          paste0("r.a.psi[", 1:5, "]"), "r.a.dep", "r.sd.yr",
          "r.b.psi.age", "r.b.psi.age2", "r.b.psi.bl", "r.b.psi.bb", "r.b.psi.wc",
          "r.a.sE", "r.a.sN", "r.b.chel.E", "r.b.chel.N", "r.b.par",
          "r.b.s.bl", "r.b.s.bb", "r.b.s.wc", "lambda.r", "lambda.s",
          if ("r.b.s.bllag" %in% cn) "r.b.s.bllag",              # SBLLAG: last year's BLL
          if (lead_curve) c("log.bl50", "lead.slope"))
miss <- setdiff(need, cn)
if (length(miss)) stop("Not found in the posterior: ", paste(miss, collapse = ", "))
post <- samps[, need]
if (anyNA(post)) stop("Posterior draws contain NA")
cat("Posterior draws:", nrow(post), "| lead hazard:",
    if (lead_curve) "dose-response curve" else "exposure step",
    "| chelation interactions kappas[14], [15]:", if (lead_int) "in the model" else "not in the model (set to 0)", "\n")

## ---------------------------------------------------------------------
## 3. CONSTANTS (from the fit's constants and data)
## ---------------------------------------------------------------------
bl_center  <- constl$bl.center;  bl_scale  <- constl$bl.scale
cum_center <- constl$cum.center; cum_scale <- constl$cum.scale
nexp_center <- constl$nexp.center; nexp_scale <- constl$nexp.scale
nref_L <- constl$nexp.ref.L; cref_L <- constl$cum.ref.L   # lead hazard centring
log_thresh <- constl$log.thresh; s_exp <- constl$s.exp
r_bl_ref   <- constl$r.bl.ref
r_bllag_ref <- if (is.null(constl$r.bllag.ref)) 0 else constl$r.bllag.ref   # SBLLAG centring
cc <- c(-1, 1)                                   # centered.cat in the model

# BLL year trend held at the last observed year (no extrapolation)
year_ref  <- constl$year[nyr]
year2_ref <- constl$year2[nyr]

# age.sc is linear in age (age = agec - 1); clamped to the observed range
ok <- is.finite(constl$agec) & is.finite(constl$age.sc)
fa <- coef(lm(constl$age.sc[ok] ~ I(constl$agec[ok] - 1)))
age_rng   <- range(constl$age.sc, na.rm = TRUE)
age_to_sc <- function(age) pmin(pmax(fa[1] + fa[2] * age, age_rng[1]), age_rng[2])
# reproduction age: the data's age column is constl$agec (age + 1), so
# r.age.sc = (agec - 15) / 5; recovered from the data in years, clamped to
# the observed range (the age^2 curve is not extrapolated)
fr <- coef(lm(constl$r.age.sc ~ I(repro.meta$age - 1)))
repro_age_rng <- range(repro.meta$age - 1, na.rm = TRUE)
repro_age_sc  <- function(age)
  fr[1] + fr[2] * pmin(pmax(age, repro_age_rng[1]), repro_age_rng[2])

FEMALE <- 0; WC_WILD <- 0; WC_CAPTIVE <- 1       # codes in the data
csx <- 2 * FEMALE - 1

# Free-flying days (model units) by chelation status, from bird-years of
# birds ALIVE in the wild in the last ffd_years data years. All bird-years
# would include captive and pre-release years with almost no free-flying
# time: their median (about -1.7 SD) lowered every simulated bird's BLL
# (deltas[8]) and exposure about five-fold.
ffd_years <- 5
yr_ok <- col(datl$y) > ncol(datl$y) - ffd_years & col(datl$y) >= constl$first[row(datl$y)]
wild  <- yr_ok & !is.na(datl$y) & datl$y %in% 1:4 & is.finite(constl$ffd)
if (sum(wild & constl$chel == 0) < 20) {          # too few: fall back to all bird-years
  warning("Few recent wild bird-years: free-flying days taken from all bird-years")
  wild <- is.finite(constl$ffd)
}
ffd_free <- median(constl$ffd[wild & constl$chel == 0])
ffd_chel <- median(constl$ffd[wild & constl$chel == 1])
if (!is.finite(ffd_chel)) ffd_chel <- ffd_free
cat("Free-flying days (scaled), recent wild bird-years: not chelated", round(ffd_free, 2),
    "| chelated", round(ffd_chel, 2), "| n =", sum(wild), "\n")
# Breeding-season chelation (Feb-Aug, r.chel in the reproduction model) is
# a subset of the year's chelations (chel, used for BLL and mortality).
# Share of a breeding female's chelation years with a chelation in the
# breeding season, from the reproduction data:
chel_yr <- constl$chel[cbind(constl$r.i, constl$r.t)]
p_chel_breed <- mean(constl$r.chel[chel_yr %in% 1] == 1)
if (any(constl$r.chel == 1 & chel_yr %in% 0))
  warning(sum(constl$r.chel == 1 & chel_yr %in% 0),
          " female-seasons chelated in the breeding season but not that year: check chel / chel.b")
cat("P(breeding-season chelation | chelated that year):", round(p_chel_breed, 3), "\n")
# share of nesting attempts in which a parent died
p_parent_nest <- mean(repro.meta$parent_died_nest[repro.meta$first_stage != "none"])
psi_idx <- c(1, 2, 2, 3, 4, 5)   # last season's state -> r.a.psi index

## ---------------------------------------------------------------------
## 3b. STARTING POPULATION: wild females alive in the last data year
## ---------------------------------------------------------------------
alive <- datl$y[, nyr] %in% 1:2 & datl$sex %in% FEMALE
rows  <- which(alive)
init_pop <- data.frame(studbook = rownames(datl$y)[rows],
                       age = constl$agec[rows, nyr] - 1, wc = constl$wc[rows],
                       rstate = 1L, bb = 0L)
last_year <- as.integer(gsub("[^0-9]", "", colnames(datl$y)[nyr]))
state_of <- function(r) {          # PVA state from a season's record
  if (r$first_stage == "none") return(if (r$rearing == 1) 6L else 1L)
  switch(r$fate, failed_egg = 2L, failed_unknown = 2L, failed_nestling = 3L,
         fledged = 5L)             # last season's young assumed alive (fate not yet known)
}
for (k in seq_along(rows)) {
  r <- repro.meta[repro.meta$bird_id == init_pop$studbook[k], ]
  if (!nrow(r)) next
  r <- r[order(r$year), ]
  init_pop$bb[k] <- as.integer(any(r$first_stage != "none") | isTRUE(r$bb[1] == 1))
  if (max(r$year) == last_year) init_pop$rstate[k] <- state_of(r[nrow(r), ])
}
# lead history through the last data year, from the fit's latent BLL
p_exp_fit <- function(mu) 1e-4 + (1 - 2e-4) * plogis(1.702 * (mu - constl$log.thresh) / constl$s.exp)
col_of <- function(v, j = nyr) paste0(v, "[", rows, if (!is.null(j)) paste0(", ", j), "]")
lat <- c(col_of("cum.bl"), col_of("blood.lead"), col_of("n.exp"), col_of("ind.eff", NULL))
if (!all(lat %in% colnames(samps)))
  stop("The fit must monitor cum.bl, blood.lead, n.exp and ind.eff for the starting population")
init_pop$cum_bl  <- apply(samps[, col_of("cum.bl")] + samps[, col_of("blood.lead")], 2, median)
init_pop$n_exp   <- colMeans(samps[, col_of("n.exp")] + (samps[, col_of("blood.lead")] > 27))
init_pop$ind_eff <- colMeans(samps[, col_of("ind.eff", NULL)])
# exposure probability in the last data year (lagged-exposure covariate next year)
init_pop$pexp_prev <- colMeans(p_exp_fit(log(samps[, col_of("blood.lead"), drop = FALSE])))
# scaled BLL in the last data year (last year's BLL for nest survival next year)
init_pop$bl_prev  <- apply((log(samps[, col_of("blood.lead"), drop = FALSE]) - constl$bl.center) /
                             constl$bl.scale, 2, median)
init_pop$has_prev <- 1
# shared factor score (survival and reproduction): each replicate takes the
# starting females' scores from its own posterior draw, if monitored
z0 <- if (all(col_of("z.frail", NULL) %in% colnames(samps)))
  samps[, col_of("z.frail", NULL), drop = FALSE] else NULL
init_pop$pchel   <- if (ncol(constl$chel) >= nyr) constl$chel[rows, nyr] else 0
init_pop$pchel[is.na(init_pop$pchel)] <- 0
rm(fit, samps); invisible(gc())
cat("Starting population:", nrow(init_pop), "females; ages", paste(range(init_pop$age), collapse = "-"),
    "| breeding states:", paste(names(table(init_pop$rstate)), table(init_pop$rstate), sep = ":", collapse = " "),
    "| chelated last year:", sum(init_pop$pchel), "\n")
if (any(init_pop$age < 1)) stop("starting ages below 1: check constl$agec")

## ---------------------------------------------------------------------
## 4. INPUTS TO EDIT
## ---------------------------------------------------------------------
min_breed_age <- 5         # first age that can attempt (life-cycle graph)
omega         <- 0.5       # prob. a young bird is female (prepare-data.R prints the
#   estimate from young wild birds)
recruit_needs_mother <- TRUE   # young recruit only if the mother survives the
# year (phi^B arc); FALSE follows the fitted
# model, which has no parent effect on r.a.dep

# Background blood lead (lab scale, ug/dL) for a 100% lead reduction
# (lead_reduction = 1): birds' BLL then varies around this level, with the
# same individual and year-to-year variation as in the model.
bll_background <- 5      # PLACEHOLDER: e.g. a low quantile of lab BLLs in your data

# Upper limit of data support for the lead hazard (lab scale, ug/dL). Few
# tested birds were above it (nearly all treated, almost no lead deaths), so
# the fitted hazard there is extrapolation. The BLL entering the LEAD HAZARD
# is softly capped here, so the hazard levels off at its value at this BLL.
# BLL itself, exposure, chelation decisions, cumulative BLL and reproduction
# use the uncapped value. Inf = no cap (sensitivity run).
lead_haz_cap <- 200

n_rep    <- 1000
n_years  <- 50
n_cores  <- max(1, detectCores() - 1)
qe_threshold <- 5        # quasi-extinction: females of breeding age below this

# Captive releases under current management. Only the status quo and the
# release scenarios include them. All other management scenarios run
# WITHOUT releases and are compared with no_releases (current management,
# no releases), so their effects are not mixed with the release input.
# To add releases to one of them, give it releases = releases_now.
releases_now    <- 5     # captive-bred FEMALES released per year now
release_age_now <- 2     # age at release (years)

# Management scenarios: baseline, then overrides
base <- list(
  lead_reduction = 0,      # proportional cut in median latent BLL (1 = lead-free)
  chel_threshold = 27,     # LAB-scale ug/dL that triggers treatment (= 15 field x 1.8)
  p_chel_high    = 0.8,    # PLACEHOLDER P(tested AND chelated | BLL > threshold)
  p_chel_low     = 0,      # P(chelated | BLL <= threshold)
  p_chel_breed   = p_chel_breed,   # P(chelated in the breeding season | chelated that year), from the data
  ffd_free       = ffd_free,
  ffd_chel       = ffd_chel,
  p_hpai         = 1/9,    # annual probability an HPAI outbreak STARTS (random; with 2-year
  #   outbreaks this gives a mean of 10 years between starts;
  #   no new start while one is under way)
  hpai_every     = NA,     # fixed interval instead: outbreaks start in years k, 2k, 3k, ...
  # (NA = use p_hpai; Inf = never)
  vax_cov        = 0,      # HPAI vaccination: P(a bird is protected when an outbreak reaches
  #   it). Protection lasts ~4-6 months, so this is coverage x timing
  vax_ve         = 0,      # vaccine efficacy: proportional cut in P(death | HPAI exposure)
  #   for protected birds (protects against death, not infection)
  hpai_years     = 2,      # years each outbreak lasts. The model fits one exposure
  #   hazard shared by both observed outbreak years (about the
  #   per-year average), so a 2-year outbreak reproduces the
  #   observed outbreak's total exposure on average
  p_parent_nest  = p_parent_nest,  # prob. a parent dies during a nesting attempt
  other_mult     = 1,      # multiplier on the "other" hazard mO (0 = removed)
  # Two-lever analysis (pva-levers.R); 1 = as fitted, so other scenarios are unchanged
  exp_keep        = 1,     # share of bird-years that still encounter lead; the rest have
  #   background BLL that year (no exposure, no cumulative lead,
  #   no chelation). Exposure reduction = 1 - exp_keep
  lead_death_keep = 1,     # multiplier on P(die of lead | lead exposed).
  #   Reduction in lead mortality given exposure = 1 - lead_death_keep
  # Chelation pathway switches (1 = on). Off = chelation still happens, but
  # that one effect is evaluated as if the bird had not been chelated.
  chel_lead      = 1,      # lead hazard: kappas[10] (and [14], [15] if estimated)
  chel_other     = 1,      # other hazard: kappas[5]
  chel_ffd       = 1,      # fewer free-flying days when chelated (other + HPAI)
  chel_pchel     = 1,      # last year's chelation on this year's BLL: deltas[10]
  chel_repro     = 1,      # egg and nestling survival: r.b.chel.E, r.b.chel.N
  releases       = 0,                # captive-bred females released per year (none by default)
  release_until  = Inf,              # last projection year with releases (Inf = never stop)
  release_age    = release_age_now   # age at release (sets the life stage)
)
scenarios <- list(
  # Releases (compared with status_quo)
  status_quo       = list(releases = releases_now),       # current management incl. releases
  releases_stop_10 = list(releases = releases_now, release_until = 10),  # releases for 10 years, then stop
  releases_stop_20 = list(releases = releases_now, release_until = 20),  # ... for 20 years, then stop
  releases_double  = list(releases = 2 * releases_now),   # twice the current releases
  # Reference for everything below: current management, no releases
  no_releases      = list(),
  # Management without releases (compared with no_releases)
  lead_red_25      = list(lead_reduction = 0.25),
  lead_red_50      = list(lead_reduction = 0.50),
  lead_red_75      = list(lead_reduction = 0.75),
  no_treatment     = list(p_chel_high = 0),
  chel_50          = list(p_chel_high = 0.5),
  chel_95          = list(p_chel_high = 0.95),
  chel_lower       = list(chel_threshold = 20), # PLACEHOLDER: treat at a lower lab BLL (< 27)
  hpai_every_5     = list(hpai_every = 5),
  hpai_every_10    = list(hpai_every = 10),
  hpai_every_20    = list(hpai_every = 20),
  # HPAI vaccination (not part of current management in these runs)
  hpai_vax_low     = list(vax_cov = 0.4, vax_ve = 0.5),   # vaccinated at one routine capture a year
  hpai_vax_mid     = list(vax_cov = 0.7, vax_ve = 0.5),   # twice-yearly boosters or reactive campaign
  hpai_vax_high    = list(vax_cov = 0.7, vax_ve = 0.8),   # same coverage, more effective vaccine
  # Chelation pathways: no_releases with one pathway switched off at a time,
  # and with only the direct lead-hazard effect left on
  cpath_no_lead    = list(chel_lead = 0),
  cpath_no_other   = list(chel_other = 0),
  cpath_no_ffd     = list(chel_ffd = 0),
  cpath_no_pchel   = list(chel_pchel = 0),
  cpath_no_repro   = list(chel_repro = 0),
  cpath_lead_only  = list(chel_other = 0, chel_ffd = 0, chel_pchel = 0, chel_repro = 0),
  # Cause-removal comparison (unrealistic; shows each cause's contribution)
  # (lead-free scenarios: no chelation, since it would not be needed)
  lead_free        = list(lead_reduction = 1, p_chel_high = 0),    # BLL around bll_background
  hpai_free        = list(hpai_every = Inf),      # no HPAI outbreaks
  other_free       = list(other_mult = 0),        # no "other" mortality (mO = 0)
  lead_hpai_free   = list(lead_reduction = 1, hpai_every = Inf, p_chel_high = 0)   # best case: no lead, no HPAI
)
# Release exit: management options combined with current releases that stop
# after 10 or 20 years ("<option>+stop_<years>"). Answers whether releases
# can end once management is in place: judged by growth AFTER the last
# release (lambda_post) and quasi-extinction risk. Compared with
# releases_stop_10 / releases_stop_20 (current management, same releases).
exit_options <- c("lead_red_25", "lead_red_50", "lead_red_75", "chel_95", "chel_lower")
exit_stops   <- c(10, 20)
for (o in exit_options) for (k in exit_stops)
  scenarios[[paste0(o, "+stop_", k)]] <-
  c(scenarios[[o]], list(releases = releases_now, release_until = k))

# Combined management (own figure and heatmap group): lead reduction,
# chelation at 95%, and HPAI vaccination together, without releases and
# with current releases ending after 10 or 20 years
combos <- list(
  combo_lr50_chel95_vax     = list(lead_reduction = 0.50, p_chel_high = 0.95, vax_cov = 0.7, vax_ve = 0.5),
  combo_lr75_chel95_vax     = list(lead_reduction = 0.75, p_chel_high = 0.95, vax_cov = 0.7, vax_ve = 0.5),
  combo_lr75_chel95_vaxhigh = list(lead_reduction = 0.75, p_chel_high = 0.95, vax_cov = 0.7, vax_ve = 0.8))
for (o in names(combos)) {
  scenarios[[o]] <- combos[[o]]
  for (k in exit_stops)
    scenarios[[paste0(o, "+stop_", k)]] <- c(combos[[o]], list(releases = releases_now, release_until = k))
}
scenarios <- lapply(scenarios, function(s) modifyList(base, s))

# Display names for scenarios (heatmap rows and the scenario table): "%"
# after percentages, "yr" after years. Scenario names in the code, the
# summary files and the other figures are unchanged.
heat_rlab <- function(x) {
  x <- gsub("(lead_red_|chel_|lr|chel)([0-9]+)(?![0-9])", "\\1\\2%", x, perl = TRUE)
  x <- gsub("(stop_|every_)([0-9]+)(?![0-9])", "\\1\\2yr", x, perl = TRUE)
  x
}

# Scenario table: every setting of every scenario (after filling in the
# baseline), plus which settings differ from the baseline
scen_table <- do.call(rbind, lapply(names(scenarios), function(nm) {
  sc <- scenarios[[nm]]
  v  <- vapply(names(base), function(k) paste(format(sc[[k]], digits = 4), collapse = " "), "")
  changed <- names(base)[!mapply(identical, sc[names(base)], base)]
  data.frame(scenario = nm, changed = paste(changed, collapse = ", "), t(v), check.names = FALSE)
}))
# hpai_every: label random outbreaks with their mean interval between starts,
# "~k" (outbreak years plus the mean wait 1/p_hpai - 1 after one ends), and
# no outbreaks as "none"
hp_lab <- vapply(names(scenarios), function(nm) {
  sc <- scenarios[[nm]]
  if (is.na(sc$hpai_every)) {
    if (sc$p_hpai <= 0) "none" else paste0("~", round(sc$hpai_years + 1 / sc$p_hpai - 1))
  } else if (!is.finite(sc$hpai_every)) "none" else as.character(sc$hpai_every)
}, "")
scen_table$hpai_every <- unname(hp_lab[scen_table$scenario])
# release_until means nothing without releases
scen_table$release_until[scen_table$releases == "0"] <- NA
# (settings that do not differ between scenarios are dropped below)
# chelation-pathway scenarios (a model check) go to their own table
is_cp <- grepl("^cpath_", scen_table$scenario)
keep_cols <- function(tab) {
  v <- vapply(tab[-(1:2)], function(x) length(unique(x)) > 1, TRUE)
  tab[, c(TRUE, TRUE, v), drop = FALSE]
}
if (any(is_cp)) {
  cp_tab <- scen_table[is_cp | scen_table$scenario %in% c("no_releases", "no_treatment"), ]
  write.csv(cp_tab[, c("scenario", "changed", "p_chel_high", grep("^chel_", names(cp_tab), value = TRUE))],
            file.path(out_dir, paste0("pva-chel-pathways-scenarios-", run_tag, ".csv")), row.names = FALSE)
}
scen_table <- keep_cols(scen_table[!is_cp, ])
# written after the heatmap rows are set (below), in the same order and groups

# Line-type groups for plots, from the scenario name: status_quo and
# no_releases (solid, the two references); *_free (long dash); lead_*
# (dashed); chel_* and no_treatment (dot-dash); rel* (dotted); hpai*
# (two-dash); others (dash-dot-dot). Override here, e.g.
# scenario_groups <- c(my_combo = "Releases")
scenario_groups <- NULL

## ---------------------------------------------------------------------
## Input checks
## ---------------------------------------------------------------------
chk <- c(bl_center = bl_center, bl_scale = bl_scale, cum_center = cum_center,
         cum_scale = cum_scale, nexp_center = nexp_center, nexp_scale = nexp_scale,
         nref_L = nref_L, cref_L = cref_L, r_bl_ref = r_bl_ref, ffd_free = ffd_free,
         ffd_chel = ffd_chel, year_ref = year_ref, year2_ref = year2_ref,
         p_parent_nest = p_parent_nest, p_chel_breed = p_chel_breed, omega = omega,
         bll_background = bll_background)
bad <- names(chk)[!is.finite(chk)]
if (length(bad)) stop("Missing or non-finite inputs: ", paste(bad, collapse = ", "))
if (bll_background <= 0) stop("bll_background must be > 0")
for (sc in names(scenarios)) {
  s <- scenarios[[sc]]
  if (any(lengths(s) != 1)) stop("Each setting must be a single value in scenario ", sc)
  if (is.na(s$release_until) || s$release_until < 0) stop("release_until must be >= 0 (or Inf) in ", sc)
  if (s$lead_reduction < 0 || s$lead_reduction > 1) stop("lead_reduction must be 0-1 in ", sc)
  if (s$hpai_years < 1 || s$hpai_years != round(s$hpai_years)) stop("hpai_years must be a whole number >= 1 in ", sc)
  if (!all(unlist(s[c("chel_lead", "chel_other", "chel_ffd", "chel_pchel", "chel_repro")]) %in% 0:1))
    stop("chel_* switches must be 0 or 1 in ", sc)
}

## ---------------------------------------------------------------------
## 5. FUNCTIONS
## ---------------------------------------------------------------------
get_pars <- function(row) {
  g   <- function(nm) ifelse(nm %in% rb_off, 0, unname(row[nm]))   # dropped r.b.* slopes = 0
  sds <- g(paste0("sds.time[", 1:2, "]"))
  cv  <- g("R[2, 1]") * sds[1] * sds[2]
  k   <- g(paste0("kappas[", 1:16, "]"))
  k[!k_on] <- 0                                    # not in the fitted model
  d   <- g(paste0("deltas[", 1:nD, "]")); d[!d_on] <- 0
  d   <- c(d, rep(0, 11 - nD))                     # deltas[11] = 0 for fits without lagged exposure
  list(mu.bl0 = g("mu.blood.lead"), deltas = d,
       ar = g("phi"), sd.pred = g("sd.pred"), sd.ind = g("sd.ind"), sd.marg = g("sd.marg"),
       l.mus = g(paste0("l.mus[", 1:4, "]")), k = k,
       # year effects: other-cause, lead mortality (and nest survival in REPS fits)
       eps_chol = if (reps_mvn) {
         s3 <- c(sds, g("sds.time[5]"))
         R3 <- diag(3); R3[1, 2] <- R3[2, 1] <- g("R[2, 1]")
         R3[1, 3] <- R3[3, 1] <- g("R[5, 1]"); R3[2, 3] <- R3[3, 2] <- g("R[5, 2]")
         chol(diag(s3) %*% R3 %*% diag(s3))
       } else chol(matrix(c(sds[1]^2, cv, cv, sds[2]^2), 2)),
       r = list(a.psi = g(paste0("r.a.psi[", 1:5, "]")),
                b.age = g("r.b.psi.age"), b.age2 = g("r.b.psi.age2"), b.bl = g("r.b.psi.bl"),
                b.bb = g("r.b.psi.bb"), b.wc = g("r.b.psi.wc"),
                a.sE = g("r.a.sE"), a.sN = g("r.a.sN"),
                b.chel.E = g("r.b.chel.E"), b.chel.N = g("r.b.chel.N"),
                b.par = g("r.b.par"), b.s.bl = g("r.b.s.bl"), b.s.bb = g("r.b.s.bb"),
                b.s.wc = g("r.b.s.wc"), a.dep = g("r.a.dep"), sd.yr = g("r.sd.yr"),
                b.s.lag = if ("r.b.s.bllag" %in% names(row)) g("r.b.s.bllag") else 0),
       omega = omega,
       lc = if (lead_curve) c(bl50 = g("log.bl50"), slope = g("lead.slope")) else c(bl50 = NA, slope = NA),
       lam = c(r = g("lambda.r"), s = g("lambda.s"),
               m = if (any(lm_on)) g("lambda.m") else 0))   # mortality loading, on the
  # hazards in lm_on
}

# Smoothed lead-exposure probability, p.exp in the model
p_exp <- function(mu_bl) 1e-4 + (1 - 2e-4) * plogis(1.702 * (mu_bl - log_thresh) / s_exp)
soft_cap <- function(x) 0.5 * (x + log(2000) - sqrt((x - log(2000))^2 + 0.01))
# soft cap at log(lead_haz_cap) for the BLL entering the lead hazard
cap_lead <- function(x) if (is.finite(lead_haz_cap))
  0.5 * (x + log(lead_haz_cap) - sqrt((x - log(lead_haz_cap))^2 + 0.01)) else x

new_birds <- function(n, age, wc, p) {
  if (n == 0) return(NULL)
  data.frame(age = age, wc = wc,
             ind_eff = rnorm(n, 0, p$sd.ind),
             e_bl = rnorm(n, 0, p$sd.marg),  # stationary deviation in first year
             first = TRUE, mu_bl = NA_real_, chel = 0, chel_b = 0,
             cum_bl = 0, n_exp = 0, pchel = 0, pexp_prev = 0,
             bl_prev = 0, has_prev = 0,     # last year's scaled BLL (none in a bird's first year)
             rstate = 1, bb = 0, z = rnorm(n))
}

# Expected latent log BLL (mu.pred in the model, minus d.one).
# lead_reduction = 1 (lead-free): covariate effects dropped and BLL varies
# around bll_background via the individual effect and the AR(1) deviation.
bll_pred <- function(p, pop, scen) {
  if (scen$lead_reduction >= 1) return(log(bll_background) + pop$ind_eff)
  a <- age_to_sc(pop$age); d <- p$deltas
  p$mu.bl0 + log(1 - scen$lead_reduction) +
    d[1] * csx + d[2] * a + d[3] * csx * a + d[4] * a^2 + d[5] * a^3 +
    d[6] * year_ref + d[7] * year2_ref + d[8] * scen$ffd_free +
    d[9] * cc[pop$wc + 1] + d[10] * cc[pop$pchel * scen$chel_pchel + 1] +
    d[11] * pop$pexp_prev + pop$ind_eff               # last year's exposure (0 in a bird's first year)
}

# Latent BLL this year and chelation decision
step_bll <- function(p, pop, scen) {
  if (nrow(pop) == 0) return(pop)
  pop$e_bl  <- ifelse(pop$first, pop$e_bl, p$ar * pop$e_bl + p$sd.pred * rnorm(nrow(pop)))
  pop$first <- FALSE
  pop$mu_bl <- bll_pred(p, pop, scen) + pop$e_bl
  if (scen$exp_keep < 1) {                 # two-lever analysis: fewer lead encounters
    no_lead <- runif(nrow(pop)) > scen$exp_keep
    pop$mu_bl[no_lead] <- log(bll_background) + pop$ind_eff[no_lead]
  }
  high      <- exp(soft_cap(pop$mu_bl)) > scen$chel_threshold
  pop$chel  <- rbinom(nrow(pop), 1, ifelse(high, scen$p_chel_high, scen$p_chel_low))
  pop$chel_b <- pop$chel * rbinom(nrow(pop), 1, scen$p_chel_breed)   # in the breeding season
  pop
}

# Scaled BLL covariates shared by mortality and reproduction
covs <- function(pop)
  list(bl  = (soft_cap(pop$mu_bl) - bl_center) / bl_scale,       # bl.mort.sc
       cum = (log(1 + pop$cum_bl) - cum_center) / cum_scale)     # cum.bl.sc

# After the year: update histories and age
update_hist <- function(pop) {
  pop$cum_bl <- pop$cum_bl + exp(soft_cap(pop$mu_bl))
  pop$pexp_prev <- p_exp(pop$mu_bl)
  pop$bl_prev  <- (soft_cap(pop$mu_bl) - bl_center) / bl_scale
  pop$has_prev <- 1
  pop$n_exp  <- pop$n_exp + pop$pexp_prev
  pop$pchel  <- pop$chel
  pop$age    <- pop$age + 1
  pop
}

# Annual survival, matching mO, mH, mL, hH, p.exp and calc_px
surv_prob <- function(p, pop, cv, scen, eps, hpai_on) {
  k <- p$k; m <- p$l.mus
  prv  <- (pop$n_exp - nexp_center) / nexp_scale
  cchO <- cc[pop$chel * scen$chel_other + 1]    # chelation term, other hazard
  chL  <- pop$chel * scen$chel_lead             # chelation as seen by the lead hazard
  unt  <- 1 - chL
  ffd  <- ifelse(pop$chel == 1 & scen$chel_ffd == 1, scen$ffd_chel, scen$ffd_free)
  a    <- age_to_sc(pop$age)
  mO <- exp(m[1] + k[1] * ffd + k[2] * csx + k[3] * a + k[5] * cchO + k[6] * prv +
              k[7] * cv$cum + lm_on[["O"]] * p$lam[["m"]] * pop$z + eps[1])
  mH <- exp(m[2] + lm_on[["H"]] * p$lam[["m"]] * pop$z)
  mu_L <- cap_lead(soft_cap(pop$mu_bl))          # BLL as seen by the lead hazard (capped)
  bl_L <- (mu_L - bl_center) / bl_scale
  common <- k[9] * csx + k[10] * unt + k[12] * (prv - nref_L) + k[13] * (cv$cum - cref_L) +
    lm_on[["L"]] * p$lam[["m"]] * pop$z + eps[2]
  mL <- if (lead_curve)
    exp(m[3] - log1p(exp(-p$lc[["slope"]] * (mu_L - p$lc[["bl50"]]))) + common)
  else
    exp(m[3] + k[11] * bl_L + k[14] * unt * bl_L + k[15] * unt * cv$cum + common)
  eH <- 1 - exp(-exp(m[4] + k[16] * ffd) * hpai_on)
  eL <- if (lead_curve) 1 else p_exp(pop$mu_bl)   # curve model: no exposure state
  pdH <- 1 - exp(-mH)                             # P(death | HPAI exposure)
  if (hpai_on > 0 && scen$vax_cov > 0)            # protected birds: cut by vaccine efficacy
    pdH <- pdH * (1 - scen$vax_ve * rbinom(nrow(pop), 1, scen$vax_cov))
  pdL <- (1 - exp(-mL)) * scen$lead_death_keep     # P(die of lead | lead exposed)
  phi <- exp(-scen$other_mult * mO) * (1 - eH * pdH) * (1 - eL * pdL)
  # diagnostics: expected number exposed to lead, and expected deaths by
  # cause (each cause on its own, ignoring competition between causes)
  attr(phi, "diag") <- c(exp_sum = sum(eL), d_lead = sum(eL * pdL),
                         d_other = sum(1 - exp(-scen$other_mult * mO)),
                         d_hpai = sum(eH * pdH))
  phi
}

# One breeding season for females of breeding age, matching the
# reproduction submodel's psi, sE, sN and phidep
reproduce <- function(p, pop, cv, scen, eps_r) {
  n <- nrow(pop); r <- p$r
  out <- list(state = pop$rstate, bb = pop$bb, attempt = logical(n),
              fledged = logical(n), young = logical(n))
  i <- which(pop$age >= min_breed_age)
  if (!length(i)) return(out)
  ra  <- repro_age_sc(pop$age[i])
  bb  <- pop$bb[i]; bbx <- cc[bb + 1]; wcx <- cc[pop$wc[i] + 1]
  bl  <- cv$bl[i] - r_bl_ref                        # centred as in the model
  psi <- plogis(r$a.psi[psi_idx[pop$rstate[i]]] + r$b.age * ra + r$b.age2 * ra^2 +
                  r$b.bl * bl + r$b.bb * bbx + r$b.wc * wcx + p$lam[["r"]] * pop$z[i])
  att <- runif(length(i)) < psi
  par <- rbinom(length(i), 1, scen$p_parent_nest)
  lagx <- pop$has_prev[i] * (pop$bl_prev[i] - r_bllag_ref)   # last year's BLL (SBLLAG fits)
  s_cov <- r$b.par * par + r$b.s.bl * bl + r$b.s.lag * lagx + r$b.s.bb * bbx + r$b.s.wc * wcx +
    p$lam[["s"]] * pop$z[i] + eps_r
  chR <- pop$chel_b[i] * scen$chel_repro          # breeding-season chelation only
  sE  <- plogis(r$a.sE + r$b.chel.E * chR + s_cov)
  sN  <- plogis(r$a.sN + r$b.chel.N * chR + s_cov)
  egg <- att & runif(length(i)) < sE
  fl  <- egg & runif(length(i)) < sN
  yg  <- fl  & runif(length(i)) < plogis(r$a.dep)
  out$state[i] <- ifelse(!att, ifelse(pop$rstate[i] == 5, 6, 1),
                         ifelse(!egg, 2, ifelse(!fl, 3, ifelse(yg, 5, 4))))
  out$bb[i] <- pmax(bb, att)
  out$attempt[i] <- att; out$fledged[i] <- fl; out$young[i] <- yg
  out
}

# Starting population for one replicate: the observed females with their
# lead histories; AR(1) deviation and factor score drawn
init_birds <- function(p) {
  pop <- new_birds(nrow(init_pop), init_pop$age, init_pop$wc, p)
  for (v in c("rstate", "bb", "cum_bl", "n_exp", "pchel", "ind_eff", "pexp_prev", "bl_prev", "has_prev"))
    pop[[v]] <- init_pop[[v]]
  if (!is.null(p$z0)) pop$z <- p$z0
  pop
}

rec_cols <- c("N", "adults", "attempts", "fledged", "young_alive", "recruits",
              "released", "chelated", "surv_sub", "n_sub", "surv_ad", "n_ad",
              "exp_sum", "d_lead", "d_other", "d_hpai")     # last four: diagnostics

# One replicate: returns a [year, quantity] matrix
run_rep <- function(p, scen) {
  pop <- init_birds(p)
  rec <- matrix(0, n_years + 1, length(rec_cols), dimnames = list(0:n_years, rec_cols))
  rec[1, c("N", "adults")] <- c(nrow(pop), sum(pop$age >= min_breed_age))
  
  hpai_left <- 0                                  # years left in the current outbreak
  for (t in 1:n_years) {
    n_new <- 0
    start <- if (is.na(scen$hpai_every)) hpai_left == 0 && runif(1) < scen$p_hpai else
      is.finite(scen$hpai_every) && t %% scen$hpai_every == 0
    if (start) hpai_left <- scen$hpai_years
    hpai_on   <- as.numeric(hpai_left > 0)
    hpai_left <- max(hpai_left - 1, 0)
    if (nrow(pop) > 0) {
      pop <- step_bll(p, pop, scen)
      cv  <- covs(pop)
      if (reps_mvn) {                      # joint draw: mortality and nest-survival year effects
        e3  <- drop(rnorm(3) %*% p$eps_chol)
        eps <- e3[1:2]
        rp  <- reproduce(p, pop, cv, scen, e3[3])
      } else {                             # independent (older fits); same draw order as before
        rp  <- reproduce(p, pop, cv, scen, rnorm(1, 0, p$r$sd.yr))
        eps <- drop(rnorm(2) %*% p$eps_chol)
      }
      phi <- surv_prob(p, pop, cv, scen, eps, hpai_on)
      if (anyNA(phi)) stop("NA survival in year ", t)
      rec[t + 1, names(attr(phi, "diag"))] <- attr(phi, "diag")
      alive <- runif(nrow(pop)) < phi
      ad <- pop$age >= min_breed_age
      
      mothers <- rp$young & (alive | !recruit_needs_mother)
      n_new   <- rbinom(1, sum(mothers), p$omega)
      rec[t + 1, c("attempts", "fledged", "young_alive", "chelated",
                   "surv_sub", "n_sub", "surv_ad", "n_ad")] <-
        c(sum(rp$attempt), sum(rp$fledged), sum(rp$young), sum(pop$chel),
          sum(phi[!ad]), sum(!ad), sum(phi[ad]), sum(ad))
      
      pop$rstate <- rp$state; pop$bb <- rp$bb
      pop <- update_hist(pop)[alive, ]
      pop <- rbind(pop, new_birds(n_new, 1, WC_WILD, p))
    }
    n_rel <- if (t <= scen$release_until) scen$releases else 0
    pop <- rbind(pop, new_birds(n_rel, scen$release_age, WC_CAPTIVE, p))
    rec[t + 1, c("recruits", "released", "N", "adults")] <-
      c(n_new, n_rel, nrow(pop), sum(pop$age >= min_breed_age))
  }
  rec
}

# Same posterior draws for every scenario, so differences between
# scenarios come only from the management settings
draw_idx <- sample(nrow(post), n_rep, replace = nrow(post) < n_rep)
par_list <- lapply(draw_idx, function(i) {
  p <- get_pars(post[i, ]); p$z0 <- if (!is.null(z0)) unname(z0[i, ]); p })
rm(z0)

simulate_scenario <- function(scen) {
  force(scen)   # evaluate here: cluster workers only have the objects exported at setup
  outs <- par_apply(1:n_rep, function(r) run_rep(par_list[[r]], scen))
  R <- aperm(array(unlist(outs), c(n_years + 1, length(rec_cols), n_rep)), c(3, 1, 2))
  dimnames(R) <- list(NULL, 0:n_years, rec_cols)      # [replicate, year, quantity]
  R
}

summarise_scenario <- function(R, scen) {
  N <- R[, , "N"]; A <- R[, , "adults"]
  # growth after the last release (years release_until to n_years); for
  # scenarios without releases, the whole projection; NA if releases never stop
  t_stop <- if (scen$releases == 0) 0 else scen$release_until
  post <- if (is.finite(t_stop) && t_stop < n_years) {
    n0 <- N[, t_stop + 1]; n1 <- N[, n_years + 1]
    list(log_lambda = ifelse(n0 > 0 & n1 > 0, (log(n1) - log(n0)) / (n_years - t_stop), -Inf),
         N_stop = n0)
  } else list(log_lambda = rep(NA_real_, nrow(N)), N_stop = rep(NA_real_, nrow(N)))
  qe    <- t(apply(A < qe_threshold, 1, cummax))    # ever below threshold
  alive <- N[, n_years + 1] > 0
  yr    <- 2:(n_years + 1)
  tot   <- function(col) sum(R[, yr, col])
  ratio <- function(a, b) if (tot(b) > 0) tot(a) / tot(b) else NA
  list(N_q = apply(N, 2, quantile, c(0.1, 0.5, 0.9)),   # 80% interval (95% too wide for the figures)
       A_q = apply(A, 2, quantile, c(0.1, 0.5, 0.9)),
       p_qe = colMeans(qe),
       p_extinct = mean(!alive),
       log_lambda = (log(N[alive, n_years + 1]) - log(N[alive, 1])) / n_years,
       post = post,
       rates = c(adult_survival     = ratio("surv_ad", "n_ad"),
                 subadult_survival  = ratio("surv_sub", "n_sub"),
                 attempt_rate       = ratio("attempts", "n_ad"),
                 nest_success       = ratio("fledged", "attempts"),
                 young_alive_next   = ratio("young_alive", "fledged"),
                 recruits_per_adult = ratio("recruits", "n_ad"),
                 chelations_per_yr  = tot("chelated") / (n_rep * n_years)))
}

## ---------------------------------------------------------------------
## 6. RUN
## ---------------------------------------------------------------------
# Debugging: set n_cores <- 1 to run serially, or one replicate by hand:
#   p <- par_list[[1]]; rec <- run_rep(p, scenarios$status_quo); head(rec)

# Forking (mclapply) on Linux/macOS; a socket cluster on Windows
use_cluster <- .Platform$OS.type == "windows" && n_cores > 1
if (use_cluster) {
  cl <- makeCluster(n_cores)
  # Send the workers what the PVA needs, not everything in the session:
  # large leftovers from other scripts (posterior lists, compiled models,
  # environments) can exhaust memory and kill the workers ("error writing
  # to connection"). The PVA's own objects are small; par_list is always sent.
  g_objs <- ls(globalenv())
  g_size <- sapply(g_objs, function(x) as.numeric(object.size(get(x, envir = globalenv()))))
  g_env  <- sapply(g_objs, function(x) is.environment(get(x, envir = globalenv())))
  skip   <- setdiff(g_objs[g_size > 50e6 | g_env], "par_list")
  if (length(skip)) cat("Not sent to workers (large or environments, not used by the PVA):",
                        paste(skip, collapse = ", "), "\n")
  clusterExport(cl, setdiff(g_objs, c("cl", skip)))
  clusterSetRNGStream(cl, 2026)
  par_apply <- function(X, FUN) parLapply(cl, X, FUN)
} else {
  par_apply <- function(X, FUN) mclapply(X, FUN, mc.cores = n_cores)
}

## >>> SETUP END (pva-levers.R runs everything above this line, then its own grid)
t0 <- Sys.time()
results <- lapply(names(scenarios), function(s) {
  cat("Running", s, "...\n")
  R <- simulate_scenario(scenarios[[s]])
  list(R = R, summary = summarise_scenario(R, scenarios[[s]]))
})
names(results) <- names(scenarios)

# Validation run (not in the figures): conditions of 2016-2022, no HPAI and
# the observed female release rate (6.4 a year, about 6), to compare the
# first 5 projected years with observed female growth in those years
# (geometric mean about 1.066; growth net of releases about 0.95)
val_releases <- 6
val_scen <- modifyList(base, list(releases = val_releases, p_hpai = 0, hpai_every = NA))
cat("Running validation (2016-2022 conditions) ...\n")
R_val <- simulate_scenario(val_scen)
lam5 <- function(R) { m <- apply(R[, , "N"], 2, median); unname((m[6] / m[1])^(1/5)) }
validation <- data.frame(
  run = c("check_2016_22 (6 female releases/yr, no HPAI)", "status_quo", "no_releases"),
  lambda_years_1to5 = round(c(lam5(R_val), lam5(results$status_quo$R), lam5(results$no_releases$R)), 3),
  observed_2016_22  = c(1.066, NA, 0.95))
cat("\nValidation: median growth over the first 5 projected years\n")
print(validation, row.names = FALSE)
write.csv(validation, file.path(out_dir, paste0("pva-validation-", run_tag, ".csv")), row.names = FALSE)

if (use_cluster) stopCluster(cl)
cat("Run time:", format(Sys.time() - t0), "\n")

## ---------------------------------------------------------------------
## 7. SUMMARIES
## ---------------------------------------------------------------------
summary_tab <- do.call(rbind, lapply(names(results), function(s) {
  x <- results[[s]]$summary
  data.frame(scenario       = s,
             N0             = x$N_q[2, 1],
             N_final_median = x$N_q[2, n_years + 1],
             N_final_lo80   = x$N_q[1, n_years + 1],
             N_final_hi80   = x$N_q[3, n_years + 1],
             P_qe           = x$p_qe[n_years + 1],
             P_extinct      = x$p_extinct,
             lambda_median  = exp(median(x$log_lambda)),
             lambda_lo80    = exp(quantile(x$log_lambda, 0.1, names = FALSE)),
             lambda_hi80    = exp(quantile(x$log_lambda, 0.9, names = FALSE)),
             # after the last release (extinct replicates count as declining)
             N_at_stop_median    = median(x$post$N_stop),
             lambda_post_median  = exp(median(x$post$log_lambda)),
             lambda_post_lo80    = exp(quantile(x$post$log_lambda, 0.1, names = FALSE, na.rm = TRUE)),
             lambda_post_hi80    = exp(quantile(x$post$log_lambda, 0.9, names = FALSE, na.rm = TRUE)),
             P_lambda_post_below1 = mean(x$post$log_lambda < 0),
             t(x$rates), row.names = NULL)
}))
key <- c("scenario", "N_final_median", "P_qe", "P_extinct", "lambda_median",
         "adult_survival", "attempt_rate", "nest_success", "recruits_per_adult")
print(format(summary_tab[!grepl("^cpath_", summary_tab$scenario), key], digits = 3),
      row.names = FALSE)   # full table in the CSV; chelation pathways printed separately below

# Chelation-pathway comparison
path_set <- c("no_releases", "no_treatment", grep("^cpath_", summary_tab$scenario, value = TRUE))
pt <- summary_tab[summary_tab$scenario %in% path_set, ]
if (nrow(pt) > 2) {
  cat("\nChelation pathways (no_releases with one pathway off):\n")
  print(format(pt[, c("scenario", "N_final_median", "P_qe", "lambda_median",
                      "lambda_lo80", "lambda_hi80", "adult_survival", "nest_success")],
               digits = 3), row.names = FALSE)
}

# Cause-removal comparison
cause_set <- c("no_releases", "lead_free", "hpai_free", "lead_hpai_free", "other_free")
ct <- summary_tab[summary_tab$scenario %in% cause_set, ]
if (nrow(ct) > 1) {
  cat("\nCause-removal comparison:\n")
  print(format(ct[, c("scenario", "N_final_median", "P_qe", "P_extinct", "lambda_median",
                      "lambda_lo80", "lambda_hi80", "adult_survival")], digits = 3),
        row.names = FALSE)
}

# Release exit: can releases stop? (growth after the last release)
exit_set <- c("no_releases", grep("^releases_stop_|\\+stop_", summary_tab$scenario, value = TRUE))
et <- summary_tab[summary_tab$scenario %in% exit_set, ]
if (nrow(et) > 1) {
  cat("\nRelease exit (lambda_post: growth after the last release; no_releases: whole projection):\n")
  print(format(et[, c("scenario", "N_at_stop_median", "lambda_post_median", "lambda_post_lo80",
                      "lambda_post_hi80", "P_lambda_post_below1", "P_qe", "N_final_median")],
               digits = 3), row.names = FALSE)
}

#############################################################################
# Diagnostics: simulated vital rates in the first diag_years of each
# scenario, per bird alive at the start of the year (summed over
# replicates), to compare with the fitted data-era values: share of birds
# exposed to lead (fit: mean p.exp over alive birds, recent years), lead,
# other-cause and HPAI death probabilities (each on its own), survival, and
# fledglings per breeding-age female
#############################################################################
diag_years <- 10
pva_diag <- do.call(rbind, lapply(names(results), function(s) {
  R <- results[[s]]$R[, 1 + seq_len(min(diag_years, n_years)), , drop = FALSE]
  tot <- function(q) sum(R[, , q])
  n <- tot("n_sub") + tot("n_ad")
  data.frame(scenario = s, years = paste0("1-", min(diag_years, n_years)),
             share_exposed   = tot("exp_sum") / n,
             p_lead_death    = tot("d_lead") / n,
             p_other_death   = tot("d_other") / n,
             p_hpai_death    = tot("d_hpai") / n,
             survival_all    = (tot("surv_sub") + tot("surv_ad")) / n,
             survival_adult  = tot("surv_ad") / tot("n_ad"),
             survival_subad  = tot("surv_sub") / tot("n_sub"),
             fledged_per_adult_female = tot("fledged") / tot("n_ad"),
             attempts_per_adult_female = tot("attempts") / tot("n_ad"))
}))
pva_diag[-(1:2)] <- lapply(pva_diag[-(1:2)], round, 3)
cp_rows <- grepl("^cpath_", pva_diag$scenario)
write.csv(pva_diag[!cp_rows, ], file.path(out_dir, paste0("pva-diagnostics-", run_tag, ".csv")), row.names = FALSE)
if (any(cp_rows))
  write.csv(pva_diag[cp_rows | pva_diag$scenario %in% c("no_releases", "no_treatment"), ],
            file.path(out_dir, paste0("pva-chel-pathways-diagnostics-", run_tag, ".csv")), row.names = FALSE)
cat("\nSimulated rates, first", diag_years, "years (per bird alive at the start of the year):\n")
print(pva_diag[pva_diag$scenario %in% c("no_releases", "status_quo", "no_treatment", "lead_free"), ],
      row.names = FALSE)

# chelation pathways (a model check) in their own file; the main summary
# excludes them
cp_sum <- grepl("^cpath_", summary_tab$scenario)
if (any(cp_sum))
  write.csv(summary_tab[cp_sum | summary_tab$scenario %in% c("no_releases", "no_treatment"), ],
            file.path(out_dir, paste0("pva-chel-pathways-summary-", run_tag, ".csv")), row.names = FALSE)
write.csv(summary_tab[!cp_sum, ], file.path(out_dir, paste0("pva-summary-", run_tag, ".csv")),
          row.names = FALSE)
saveRDS(list(results = results, summary = summary_tab, scenarios = scenarios,
             init_pop = init_pop,
             settings = list(n_rep = n_rep, n_years = n_years, omega = omega,
                             qe_threshold = qe_threshold, releases_now = releases_now,
                             release_age_now = release_age_now, lead_haz_cap = lead_haz_cap,
                             recruit_needs_mother = recruit_needs_mother,
                             fit_file = fit_file)),
        file.path(out_dir, paste0("pva-results-", run_tag, ".rds")))

## ---------------------------------------------------------------------
## 8. PLOTS
##   outputs/pva/pva-releases-<date>.pdf       status quo vs release scenarios (and no_releases)
##   outputs/pva/pva-plots-<date>.pdf          management without releases vs no_releases
##   outputs/pva/pva-cause-removal-<date>.pdf  no_releases vs *_free scenarios
##   outputs/pva/pva-chel-pathways-<date>.pdf  no_releases, no_treatment, cpath_*
##   outputs/pva/pva-release-exit-<date>.pdf   management + releases that stop after
##                                             10 or 20 years: growth after the last release
##   One colour per scenario; line type shows the scenario group.
## ---------------------------------------------------------------------
yrs  <- 0:n_years
labs <- names(results)

# High-contrast colours (each figure's reference is black); recycled after 15 scenarios
scen_pal <- c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9",
              "#CC79A7", "#8C564B", "#6A3D9A", "#B2182B", "#7F7F00",
              "#1F3A5F", "#999999", "#00A3A3", "#F0C800", "#66A61E")

# Line type by group (from the scenario name, or scenario_groups)
grp <- ifelse(labs %in% c("status_quo", "no_releases"), "Reference",
              ifelse(grepl("^combo_", labs), "Combined management",
                     ifelse(grepl("\\+stop_", labs), "Release exit",
                            ifelse(grepl("_free$", labs), "Cause removal",
                                   ifelse(grepl("^cpath_", labs), "Chelation pathways",
                                          ifelse(grepl("^lead", labs), "Lead reduction",
                                                 ifelse(grepl("^chel|^no_treat", labs), "Chelation",
                                                        ifelse(grepl("^rel", labs), "Releases",
                                                               ifelse(grepl("^hpai", labs), "HPAI", "Other")))))))))
names(grp) <- labs
if (length(scenario_groups)) grp[names(scenario_groups)] <- scenario_groups
lty_map <- c("Reference" = "solid", "Lead reduction" = "dashed",
             "Chelation" = "dotdash", "Releases" = "dotted", "HPAI" = "twodash",
             "Cause removal" = "longdash", "Chelation pathways" = "dashed",
             "Release exit" = "dashed", "Combined management" = "solid",
             "Other" = "1343")
ltys <- setNames(unname(ifelse(grp %in% names(lty_map), lty_map[grp], "1343")), labs)
lwds <- setNames(ifelse(ltys == "dotted", 3, 2), labs)   # dotted lines drawn thicker

# Scenario sets for the figures; the first entry of each is its reference.
# Scenarios are placed by their release setting, so added ones land in the
# right figure.
with_rel <- sapply(scenarios[labs], function(s) s$releases > 0)
rel_labs   <- c("status_quo", setdiff(labs[with_rel & !grp %in% c("Release exit", "Combined management")],
                                      "status_quo"), "no_releases")
cause_labs <- c("no_releases", labs[grp == "Cause removal" & !with_rel])
path_labs  <- c("no_releases", labs[(grp == "Chelation pathways" | labs == "no_treatment") & !with_rel])
main_labs  <- c("no_releases", labs[!with_rel & !grp %in% c("Reference", "Cause removal", "Chelation pathways",
                                                            "Combined management")])
rel_labs <- intersect(rel_labs, labs); cause_labs <- intersect(cause_labs, labs)
path_labs <- intersect(path_labs, labs); main_labs <- intersect(main_labs, labs)

# Colours assigned within each figure, so each figure has its own full
# palette; the figure's reference (first scenario) is black
pal_for <- function(sc) {
  cl <- setNames(character(length(sc)), sc)
  cl[-1] <- rep_len(scen_pal, length(sc) - 1)
  cl[1] <- "black"
  cl
}

traj_qe <- function(sc, cl, main, leg_cex, vline = NULL) {
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1)); on.exit(par(op))
  plot(NA, xlim = range(yrs),
       ylim = c(0, max(sapply(results[sc], function(x) max(x$summary$N_q)))),
       xlab = "Year", ylab = "Females (median, 80% interval)", main = main)
  for (s in sc) {
    q <- results[[s]]$summary$N_q
    polygon(c(yrs, rev(yrs)), c(q[1, ], rev(q[3, ])),
            col = adjustcolor(cl[[s]], 0.15), border = NA)
  }
  for (s in sc) lines(yrs, results[[s]]$summary$N_q[2, ], col = cl[[s]],
                      lty = ltys[[s]], lwd = lwds[[s]])
  legend("topleft", sc, col = cl[sc], lty = ltys[sc], lwd = lwds[sc],
         bty = "n", cex = leg_cex, seg.len = 3)
  if (!is.null(vline)) abline(v = vline, lty = 3, col = "grey40")
  plot(NA, xlim = range(yrs), ylim = c(0, 1), xlab = "Year",
       ylab = paste0("P(breeding-age females < ", qe_threshold, ")"),
       main = "Quasi-extinction risk")
  if (!is.null(vline)) abline(v = vline, lty = 3, col = "grey40")
  for (s in sc) lines(yrs, results[[s]]$summary$p_qe, col = cl[[s]],
                      lty = ltys[[s]], lwd = lwds[[s]])
}

dot_ci <- function(sc, cl, m, lo, hi, xlab, main, ref = NULL) {
  o <- rev(seq_along(sc))
  plot(m, o, xlim = range(c(lo, hi, m, ref), na.rm = TRUE), yaxt = "n", ylab = "",
       xlab = xlab, main = main, pch = 19, col = cl[sc])
  segments(lo, o, hi, o, col = cl[sc], lty = ltys[sc], lwd = lwds[sc])
  if (!is.null(ref)) abline(v = ref, lty = 2, col = "grey50")
  axis(2, o, sc, las = 1, cex.axis = 0.8)
}

abund_lambda <- function(sc, cl) {
  st <- summary_tab[match(sc, summary_tab$scenario), ]
  op <- par(mfrow = c(1, 2), mar = c(4, 9, 2, 1)); on.exit(par(op))
  dot_ci(sc, cl, st$N_final_median, st$N_final_lo80, st$N_final_hi80,
         "Females (median, 80%)", paste("Year", n_years))
  dot_ci(sc, cl, st$lambda_median, st$lambda_lo80, st$lambda_hi80,
         "Stochastic growth rate", "Lambda", ref = 1)
}

vital_rates <- function(sc, cl) {
  st <- summary_tab[match(sc, summary_tab$scenario), ]
  op <- par(mfrow = c(2, 3), mar = c(4, 9, 2, 1)); on.exit(par(op))
  rate_labs <- c(adult_survival = "Adult survival", subadult_survival = "Subadult survival",
                 attempt_rate = "Attempts per adult female", nest_success = "Nest success",
                 recruits_per_adult = "Female recruits per adult female",
                 chelations_per_yr = "Chelations per year")
  for (r in names(rate_labs)) {
    o <- rev(seq_along(sc))
    plot(st[[r]], o, yaxt = "n", ylab = "", xlab = "", main = rate_labs[[r]],
         pch = 19, col = cl[sc])
    axis(2, o, sc, las = 1, cex.axis = 0.8)
  }
}

make_figure <- function(sc, main, leg_cex) {
  cl <- pal_for(sc)
  traj_qe(sc, cl, main, leg_cex)
  abund_lambda(sc, cl)
  vital_rates(sc, cl)
}

figs <- list()
if (length(rel_labs) > 1)
  figs$releases <- list(sc = rel_labs, file = paste0("pva-releases-", run_tag, ".pdf"),
                        title = "Captive releases vs status quo", cex = 0.8)
if (length(main_labs) > 1)
  figs$main <- list(sc = main_labs, file = paste0("pva-plots-", run_tag, ".pdf"),
                    title = "Management without releases vs no_releases", cex = 0.7)
if (length(cause_labs) > 1)
  figs$cause <- list(sc = cause_labs, file = paste0("pva-cause-removal-", run_tag, ".pdf"),
                     title = "Cause removal vs no_releases", cex = 0.9)
if (length(path_labs) > 1)
  figs$paths <- list(sc = path_labs, file = paste0("pva-chel-pathways-", run_tag, ".pdf"),
                     title = "Chelation pathways vs no_releases", cex = 0.8)

for (f in figs) {
  pdf(file.path(out_dir, f$file), width = 11, height = 6)
  make_figure(f$sc, f$title, f$cex)
  dev.off()
}

# Release exit figure: one page of trajectories per stop year (with the
# year releases end marked), then growth after the last release and the
# risk that the population declines once releases end
exit_page <- function(k) {
  sc <- c(paste0("releases_stop_", k), grep(paste0("\\+stop_", k, "$"), labs, value = TRUE), "no_releases")
  sc <- intersect(sc, labs[grp[labs] != "Combined management"])
  if (length(sc) < 2) return(invisible())
  cl <- pal_for(sc)
  traj_qe(sc, cl, paste("Releases stop after year", k, "(dotted line)"), 0.75, vline = k)
}
exit_summary <- function() {
  sc <- intersect(c(grep("^releases_stop_", labs, value = TRUE),
                    grep("\\+stop_", labs, value = TRUE), "no_releases"),
                  labs[grp[labs] != "Combined management"])
  if (length(sc) < 2) return(invisible())
  st <- summary_tab[match(sc, summary_tab$scenario), ]
  cl <- setNames(ifelse(grepl("10$", sc), "#0072B2", ifelse(grepl("20$", sc), "#D55E00", "black")), sc)
  op <- par(mfrow = c(1, 2), mar = c(4, 11, 3, 1)); on.exit(par(op))
  o <- rev(seq_along(sc))
  plot(st$lambda_post_median, o, xlim = range(c(st$lambda_post_lo80, st$lambda_post_hi80, 1), na.rm = TRUE),
       yaxt = "n", ylab = "", pch = 19, col = cl, xlab = "Growth rate after the last release (median, 80%)",
       main = "Stable without releases?")
  segments(st$lambda_post_lo80, o, st$lambda_post_hi80, o, col = cl, lwd = 2)
  abline(v = 1, lty = 2, col = "grey50")
  axis(2, o, sc, las = 1, cex.axis = 0.75)
  plot(st$P_lambda_post_below1, o, xlim = c(0, 1), yaxt = "n", ylab = "", pch = 19, col = cl,
       xlab = "Probability", main = "Declining after releases end")
  points(st$P_qe, o, pch = 4, col = cl)
  axis(2, o, sc, las = 1, cex.axis = 0.75)
  legend("topright", c("P(growth < 1)", paste0("P(quasi-extinction by year ", n_years, ")"),
                       "stop after 10 yr", "stop after 20 yr", "never released"),
         pch = c(19, 4, 15, 15, 15), col = c("grey30", "grey30", "#0072B2", "#D55E00", "black"),
         bty = "n", cex = 0.75)
}
if (any(grp == "Release exit") || any(grepl("^releases_stop_", labs))) {
  exit_file <- file.path(out_dir, paste0("pva-release-exit-", run_tag, ".pdf"))
  pdf(exit_file, width = 11, height = 6)
  for (k in sort(unique(c(exit_stops, as.numeric(sub("releases_stop_", "",
                                                     grep("^releases_stop_", labs, value = TRUE))))))) exit_page(k)
  exit_summary()
  dev.off()
  if (interactive()) { for (k in exit_stops) exit_page(k); exit_summary() }
}
if (interactive()) for (f in figs) make_figure(f$sc, f$title, f$cex)

# Combined management figure: the combined strategies without releases (vs
# no_releases and the single actions they combine), then one page per stop
# year (vs releases_stop_k), then growth after the last release
combo_base <- grep("^combo_[^+]*$", labs, value = TRUE)
if (length(combo_base)) {
  combo_file <- file.path(out_dir, paste0("pva-combined-", run_tag, ".pdf"))
  pdf(combo_file, width = 11, height = 6)
  sc <- intersect(c("no_releases", "lead_red_50", "lead_red_75", "chel_95", "hpai_vax_mid", combo_base), labs)
  make_figure(sc, "Combined management (no releases) vs single actions", 0.7)
  for (k in exit_stops) {
    sc <- intersect(c(paste0("releases_stop_", k), paste0(combo_base, "+stop_", k), "no_releases"), labs)
    if (length(sc) > 1) traj_qe(sc, pal_for(sc), paste("Combined management, releases stop after year", k), 0.75, vline = k)
  }
  sc <- intersect(c(grep("^releases_stop_", labs, value = TRUE), grep("^combo_.*\\+stop_", labs, value = TRUE)), labs)
  st <- summary_tab[match(sc, summary_tab$scenario), ]
  cl <- setNames(ifelse(grepl("10$", sc), "#0072B2", "#D55E00"), sc)
  op <- par(mfrow = c(1, 2), mar = c(4, 14, 3, 1))
  o <- rev(seq_along(sc))
  plot(st$lambda_post_median, o, xlim = range(c(st$lambda_post_lo80, st$lambda_post_hi80, 1), na.rm = TRUE),
       yaxt = "n", ylab = "", pch = 19, col = cl, xlab = "Growth rate after the last release (median, 80%)",
       main = "Stable without releases?")
  segments(st$lambda_post_lo80, o, st$lambda_post_hi80, o, col = cl, lwd = 2)
  abline(v = 1, lty = 2, col = "grey50"); axis(2, o, sc, las = 1, cex.axis = 0.7)
  plot(st$P_lambda_post_below1, o, xlim = c(0, 1), yaxt = "n", ylab = "", pch = 19, col = cl,
       xlab = "Probability", main = "Declining after releases end")
  points(st$P_qe, o, pch = 4, col = cl); axis(2, o, sc, las = 1, cex.axis = 0.7)
  legend("topright", c("P(growth < 1)", paste0("P(quasi-extinction by year ", n_years, ")"),
                       "stop after 10 yr", "stop after 20 yr"),
         pch = c(19, 4, 15, 15), col = c("grey30", "grey30", "#0072B2", "#D55E00"), bty = "n", cex = 0.75)
  par(op)
  dev.off()
  cat("Combined management figure:", combo_file, "\n")
}

## ---------------------------------------------------------------------
## Heatmaps: every scenario, rows in group order, with the value in each
## cell: females after n_years (median), quasi-extinction probability by
## n_years, and lambda (median growth rate over the projection; for
## scenarios whose releases stop, also lambda after the last release).
## Each column has its own colour scale.
##   outputs/pva/pva-heatmaps-<date>.pdf
## ---------------------------------------------------------------------
heat_order <- c("Reference", "Releases", "Release exit", "Combined management", "Lead reduction",
                "Chelation", "HPAI", "Chelation pathways", "Cause removal", "Other")
hg <- grp[labs]
hg[labs == "status_quo"] <- "Releases"                 # status quo heads the release group
hg <- factor(hg, levels = union(heat_order, unique(hg)))
hrows <- labs[order(as.integer(hg), match(labs, labs))]
hrows <- hrows[hg[hrows] != "Chelation pathways"]       # model check: separate figure only
hrows <- c("no_releases", setdiff(hrows, "no_releases"))  # the no-release reference on top
hgrp  <- ifelse(hrows == "no_releases", "Reference", as.character(hg[hrows]))
ht <- summary_tab[match(hrows, summary_tab$scenario), ]


# colour helpers: sequential or diverging around a centre
seq_col <- function(x, rng, pal = hcl.colors(101, "Reds 3", rev = TRUE)) {
  i <- round(100 * (x - rng[1]) / max(diff(rng), 1e-12)) + 1
  ifelse(is.na(x), "grey92", pal[pmin(pmax(i, 1), 101)])
}
div_col <- function(x, ctr, half, pal = hcl.colors(101, "Blue-Red 2", rev = TRUE)) {
  i <- round(50 * (x - ctr) / max(half, 1e-12)) + 51
  ifelse(is.na(x), "grey92", pal[pmin(pmax(i, 1), 101)])
}
txt_col <- function(fill) {                           # dark text on light cells
  rgbm <- col2rgb(fill) / 255
  ifelse(colSums(rgbm * c(0.299, 0.587, 0.114)) > 0.55, "black", "white")
}
lam_half <- max(abs(c(ht$lambda_median, ht$lambda_post_median) - 1), 0.01, na.rm = TRUE)
nf <- ht$N_final_median
cols <- list(
  list(name = "No. of\nfemales", x = nf, lab = formatC(nf, format = "f", digits = 0),
       fill = seq_col(log1p(nf), range(log1p(nf), na.rm = TRUE), hcl.colors(101, "Blues 3", rev = TRUE))),
  list(name = "P(quasi-\nextinction)", x = ht$P_qe, lab = sprintf("%.2f", ht$P_qe),
       fill = seq_col(ht$P_qe, c(0, max(0.05, max(ht$P_qe, na.rm = TRUE))))),
  list(name = "Lambda\noverall", x = ht$lambda_median, lab = sprintf("%.3f", ht$lambda_median),
       fill = div_col(ht$lambda_median, 1, lam_half)),
  list(name = "Lambda after\nlast release", x = ht$lambda_post_median,
       lab = ifelse(is.na(ht$lambda_post_median) | hrows == "no_releases" | !grepl("stop", hrows), "",
                    sprintf("%.3f", ht$lambda_post_median)),
       fill = ifelse(grepl("stop", hrows), div_col(ht$lambda_post_median, 1, lam_half), "grey92")))

# display names for the heatmap's group labels
heat_glab <- function(g) {
  lab <- c(Releases = "Captive releases", "Release exit" = "Captive release exit")
  ifelse(g %in% names(lab), lab[g], g)
}

# Scenario table: rows in heatmap order, with the heatmap's group and row labels
st_rows <- c(hrows, setdiff(scen_table$scenario, hrows))  # any not on the heatmap go last
st_grp  <- c(heat_glab(hgrp), rep("Other", length(st_rows) - length(hrows)))
scen_out <- scen_table[match(st_rows, scen_table$scenario), ]
scen_out <- data.frame(group = st_grp, scen_out, check.names = FALSE, row.names = NULL)
scen_out$scenario <- heat_rlab(scen_out$scenario)           # same labels as the heatmap rows
write.csv(scen_out, file.path(out_dir, paste0("pva-scenarios-", run_tag, ".csv")), row.names = FALSE)

heat_page <- function() {
  n <- length(hrows); k <- length(cols)
  op <- par(mar = c(5, 19, 5, 1), xpd = NA); on.exit(par(op))
  plot.new(); plot.window(xlim = c(0, k), ylim = c(0, n), xaxs = "i", yaxs = "i")
  y <- rev(seq_len(n)) - 0.5
  for (j in seq_len(k)) {
    rect(j - 1, y - 0.5, j, y + 0.5, col = cols[[j]]$fill, border = "white")
    text(j - 0.5, y, cols[[j]]$lab, cex = 0.62, col = txt_col(cols[[j]]$fill))
    text(j - 0.5, n + 0.9, cols[[j]]$name, cex = 0.75, font = 2)
  }
  mtext(heat_rlab(hrows), side = 2, at = y, las = 1, line = 0.3, cex = 0.62)
  # group separators (full width) and group labels at the far left
  x0 <- grconvertX(0.01, "ndc", "user")
  brk <- which(hgrp[-1] != hgrp[-n])
  for (b in brk) segments(x0, n - b, k, n - b, lwd = 1.5)
  starts <- c(1, brk + 1); ends <- c(brk, n)
  for (g in seq_along(starts))
    text(x0, n - (starts[g] + ends[g] - 1) / 2, heat_glab(hgrp[starts[g]]), adj = 0, cex = 0.65, font = 3, col = "grey30")
  text(x0, n + 0.9, "Group", adj = 0, cex = 0.75, font = 2)
  mtext("Scenario", side = 2, at = n + 0.9, las = 1, line = 0.3, cex = 0.75, font = 2)
  mtext(paste0(n_rep, " replicates, ", n_years, " years. Females: median after year ", n_years,
               ". P(quasi-extinction): by year ", n_years, "."), side = 1, line = 1, cex = 0.7, adj = 1)
  mtext("Lambda: median growth rate over the whole projection, or after the last release. Blue above 1, red below 1.",
        side = 1, line = 2, cex = 0.7, adj = 1)
  mtext("'Lambda after last release' only for scenarios whose releases stop.", side = 1, line = 3, cex = 0.7, adj = 1)
}
heat_file <- file.path(out_dir, paste0("pva-heatmaps-", run_tag, ".pdf"))
heat_h <- max(7, 0.2 * length(hrows) + 2.5)
pdf(heat_file, width = 8.5, height = heat_h)
heat_page()
dev.off()
# high-resolution JPEG of the same figure, for Word documents
heat_jpg <- sub("\\.pdf$", ".jpg", heat_file)
jpeg(heat_jpg, width = 8.5, height = heat_h, units = "in", res = 600, quality = 100)
heat_page()
dev.off()
if (interactive()) heat_page()
cat("Heatmaps:", heat_file, "and", heat_jpg, "\n")