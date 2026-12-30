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
##   survival: S = exp(-mO) [1 - eH (1 - e^-mH)] [1 - eL (1 - e^-mL)]
##   recruits: young alive at next season, female with prob. omega,
##             enter at age 1 (mother must survive unless set otherwise)
##   releases: releases_now captive-hatched females per year at release_age_now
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
fit_file <- "outputs/integrated-mort-repro-factor1-nexp-2026-12-04.rdata"  # main fit
# (new fits from fit-model.R are saved as outputs/fits/integrated-step-<date>.rdata)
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
lead_int   <- !lead_curve && !isTRUE(constl$lead.int.dropped == 1)   # kappas[14], [15] estimated

need <- c("mu.blood.lead", "sd.pred", "phi", "sd.ind", "sd.marg",
          paste0("deltas[", 1:10, "]"), paste0("l.mus[", 1:4, "]"),
          paste0("kappas[", 1:16, "]"), paste0("sds.time[", 1:2, "]"), "R[2, 1]",
          paste0("r.a.psi[", 1:5, "]"), "r.a.dep", "r.sd.yr",
          "r.b.psi.age", "r.b.psi.age2", "r.b.psi.bl", "r.b.psi.bb", "r.b.psi.wc",
          "r.a.sE", "r.a.sN", "r.b.chel.E", "r.b.chel.N", "r.b.par",
          "r.b.s.bl", "r.b.s.bb", "r.b.s.wc", "lambda.r", "lambda.s",
          if (lead_curve) c("log.bl50", "lead.slope"))
miss <- setdiff(need, cn)
if (length(miss)) stop("Not found in the posterior: ", paste(miss, collapse = ", "))
post <- samps[, need]
if (anyNA(post)) stop("Posterior draws contain NA")
cat("Posterior draws:", nrow(post), "| lead hazard:",
    if (lead_curve) "dose-response curve" else "exposure step", "\n")

## ---------------------------------------------------------------------
## 3. CONSTANTS (from the fit's constants and data)
## ---------------------------------------------------------------------
bl_center  <- constl$bl.center;  bl_scale  <- constl$bl.scale
cum_center <- constl$cum.center; cum_scale <- constl$cum.scale
nexp_center <- constl$nexp.center; nexp_scale <- constl$nexp.scale
nref_L <- constl$nexp.ref.L; cref_L <- constl$cum.ref.L   # lead hazard centring
log_thresh <- constl$log.thresh; s_exp <- constl$s.exp
r_bl_ref   <- constl$r.bl.ref
cc <- c(-1, 1)                                   # centered.cat in the model

# BLL year trend held at the last observed year (no extrapolation)
year_ref  <- constl$year[nyr]
year2_ref <- constl$year2[nyr]

# age.sc is linear in age (age = agec - 1); clamped to the observed range
ok <- is.finite(constl$agec) & is.finite(constl$age.sc)
fa <- coef(lm(constl$age.sc[ok] ~ I(constl$agec[ok] - 1)))
age_rng   <- range(constl$age.sc, na.rm = TRUE)
age_to_sc <- function(age) pmin(pmax(fa[1] + fa[2] * age, age_rng[1]), age_rng[2])
# reproduction age scale: r.age.sc = (age - 15) / 5 (prep_repro_hmm defaults)
RA_CENTER <- 15; RA_SCALE <- 5
repro_age_rng <- range(repro.meta$age, na.rm = TRUE)   # the age^2 curve is not extrapolated
repro_age_sc  <- function(age)
  (pmin(pmax(age, repro_age_rng[1]), repro_age_rng[2]) - RA_CENTER) / RA_SCALE

FEMALE <- 0; WC_WILD <- 0; WC_CAPTIVE <- 1       # codes in the data
csx <- 2 * FEMALE - 1

# free-flying days (model units) by chelation status
ffd_free <- median(constl$ffd[constl$chel == 0], na.rm = TRUE)
ffd_chel <- median(constl$ffd[constl$chel == 1], na.rm = TRUE)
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
col_of <- function(v, j = nyr) paste0(v, "[", rows, if (!is.null(j)) paste0(", ", j), "]")
lat <- c(col_of("cum.bl"), col_of("blood.lead"), col_of("n.exp"), col_of("ind.eff", NULL))
if (!all(lat %in% colnames(samps)))
  stop("The fit must monitor cum.bl, blood.lead, n.exp and ind.eff for the starting population")
init_pop$cum_bl  <- apply(samps[, col_of("cum.bl")] + samps[, col_of("blood.lead")], 2, median)
init_pop$n_exp   <- colMeans(samps[, col_of("n.exp")] + (samps[, col_of("blood.lead")] > 27))
init_pop$ind_eff <- colMeans(samps[, col_of("ind.eff", NULL)])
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

# Captive releases under current management, included in EVERY scenario
# and continued for the whole projection; the release scenarios change it.
releases_now    <- 5     # captive-bred FEMALES released per year now
release_age_now <- 2     # age at release (years)

# Management scenarios: baseline, then overrides
base <- list(
  lead_reduction = 0,      # proportional cut in median latent BLL (1 = lead-free)
  chel_threshold = 27,     # LAB-scale ug/dL that triggers treatment (= 15 field x 1.8)
  p_chel_high    = 0.8,    # PLACEHOLDER P(tested AND chelated | BLL > threshold)
  p_chel_low     = 0,      # P(chelated | BLL <= threshold)
  ffd_free       = ffd_free,
  ffd_chel       = ffd_chel,
  p_hpai         = 0.1,    # PLACEHOLDER annual probability HPAI is present (random years)
  hpai_every     = NA,     # fixed interval instead: HPAI in years k, 2k, 3k, ...
                           # (NA = use p_hpai; Inf = never)
  p_parent_nest  = p_parent_nest,  # prob. a parent dies during a nesting attempt
  other_mult     = 1,      # multiplier on the "other" hazard mO (0 = removed)
  # Chelation pathway switches (1 = on). Off = chelation still happens, but
  # that one effect is evaluated as if the bird had not been chelated.
  chel_lead      = 1,      # lead hazard: kappas[10] (and [14], [15] if estimated)
  chel_other     = 1,      # other hazard: kappas[5]
  chel_ffd       = 1,      # fewer free-flying days when chelated (other + HPAI)
  chel_pchel     = 1,      # last year's chelation on this year's BLL: deltas[10]
  chel_repro     = 1,      # egg and nestling survival: r.b.chel.E, r.b.chel.N
  releases       = releases_now,     # captive-bred females released per year
  release_until  = Inf,              # last projection year with releases (Inf = never stop)
  release_age    = release_age_now   # age at release (sets the life stage)
)
scenarios <- list(
  status_quo       = list(),
  lead_red_25      = list(lead_reduction = 0.25),
  lead_red_50      = list(lead_reduction = 0.50),
  lead_red_75      = list(lead_reduction = 0.75),
  no_treatment     = list(p_chel_high = 0),
  releases_none    = list(releases = 0),                  # stop all releases now
  releases_stop_10 = list(release_until = 10),            # current releases for 10 years, then stop
  releases_stop_20 = list(release_until = 20),            # ... for 20 years, then stop
  releases_double  = list(releases = 2 * releases_now),   # twice the current releases
  chel_50          = list(p_chel_high = 0.5),
  chel_95          = list(p_chel_high = 0.95),
  chel_lower       = list(chel_threshold = 20), # PLACEHOLDER: treat at a lower lab BLL (< 27)
  hpai_every_5     = list(hpai_every = 5),
  hpai_every_10    = list(hpai_every = 10),
  hpai_every_20    = list(hpai_every = 20),
  # Chelation pathways: status quo with one pathway switched off at a time,
  # and with only the direct lead-hazard effect left on
  cpath_no_lead    = list(chel_lead = 0),
  cpath_no_other   = list(chel_other = 0),
  cpath_no_ffd     = list(chel_ffd = 0),
  cpath_no_pchel   = list(chel_pchel = 0),
  cpath_no_repro   = list(chel_repro = 0),
  cpath_lead_only  = list(chel_other = 0, chel_ffd = 0, chel_pchel = 0, chel_repro = 0),
  # Cause-removal comparison (unrealistic; shows each cause's contribution)
  lead_free        = list(lead_reduction = 1),    # BLL around bll_background
  hpai_free        = list(hpai_every = Inf),      # no HPAI outbreaks
  other_free       = list(other_mult = 0)         # no "other" mortality (mO = 0)
)
scenarios <- lapply(scenarios, function(s) modifyList(base, s))

# Line-type groups for plots, from the scenario name: status_quo (solid);
# *_free (long dash); lead_* (dashed); chel_* and no_treatment (dot-dash);
# rel* (dotted); hpai* (two-dash); others (dash-dot-dot). Override here, e.g.
# scenario_groups <- c(my_combo = "Releases")
scenario_groups <- NULL

## ---------------------------------------------------------------------
## Input checks
## ---------------------------------------------------------------------
chk <- c(bl_center = bl_center, bl_scale = bl_scale, cum_center = cum_center,
         cum_scale = cum_scale, nexp_center = nexp_center, nexp_scale = nexp_scale,
         nref_L = nref_L, cref_L = cref_L, r_bl_ref = r_bl_ref, ffd_free = ffd_free,
         ffd_chel = ffd_chel, year_ref = year_ref, year2_ref = year2_ref,
         p_parent_nest = p_parent_nest, omega = omega, bll_background = bll_background)
bad <- names(chk)[!is.finite(chk)]
if (length(bad)) stop("Missing or non-finite inputs: ", paste(bad, collapse = ", "))
if (bll_background <= 0) stop("bll_background must be > 0")
for (sc in names(scenarios)) {
  s <- scenarios[[sc]]
  if (any(lengths(s) != 1)) stop("Each setting must be a single value in scenario ", sc)
  if (is.na(s$release_until) || s$release_until < 0) stop("release_until must be >= 0 (or Inf) in ", sc)
  if (s$lead_reduction < 0 || s$lead_reduction > 1) stop("lead_reduction must be 0-1 in ", sc)
  if (!all(unlist(s[c("chel_lead", "chel_other", "chel_ffd", "chel_pchel", "chel_repro")]) %in% 0:1))
    stop("chel_* switches must be 0 or 1 in ", sc)
}

## ---------------------------------------------------------------------
## 5. FUNCTIONS
## ---------------------------------------------------------------------
get_pars <- function(row) {
  g   <- function(nm) unname(row[nm])
  sds <- g(paste0("sds.time[", 1:2, "]"))
  cv  <- g("R[2, 1]") * sds[1] * sds[2]
  k   <- g(paste0("kappas[", 1:16, "]"))
  k[c(4, 8)] <- 0                                  # not in the model
  if (!lead_int) k[c(14, 15)] <- 0                 # chelation interactions not estimated
  list(mu.bl0 = g("mu.blood.lead"), deltas = g(paste0("deltas[", 1:10, "]")),
       ar = g("phi"), sd.pred = g("sd.pred"), sd.ind = g("sd.ind"), sd.marg = g("sd.marg"),
       l.mus = g(paste0("l.mus[", 1:4, "]")), k = k,
       eps_chol = chol(matrix(c(sds[1]^2, cv, cv, sds[2]^2), 2)),
       r = list(a.psi = g(paste0("r.a.psi[", 1:5, "]")),
                b.age = g("r.b.psi.age"), b.age2 = g("r.b.psi.age2"), b.bl = g("r.b.psi.bl"),
                b.bb = g("r.b.psi.bb"), b.wc = g("r.b.psi.wc"),
                a.sE = g("r.a.sE"), a.sN = g("r.a.sN"),
                b.chel.E = g("r.b.chel.E"), b.chel.N = g("r.b.chel.N"),
                b.par = g("r.b.par"), b.s.bl = g("r.b.s.bl"), b.s.bb = g("r.b.s.bb"),
                b.s.wc = g("r.b.s.wc"), a.dep = g("r.a.dep"), sd.yr = g("r.sd.yr")),
       omega = omega,
       lc = if (lead_curve) c(bl50 = g("log.bl50"), slope = g("lead.slope")) else c(bl50 = NA, slope = NA),
       lam = c(r = g("lambda.r"), s = g("lambda.s")))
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
             first = TRUE, mu_bl = NA_real_, chel = 0,
             cum_bl = 0, n_exp = 0, pchel = 0,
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
    d[9] * cc[pop$wc + 1] + d[10] * cc[pop$pchel * scen$chel_pchel + 1] + pop$ind_eff
}

# Latent BLL this year and chelation decision
step_bll <- function(p, pop, scen) {
  if (nrow(pop) == 0) return(pop)
  pop$e_bl  <- ifelse(pop$first, pop$e_bl, p$ar * pop$e_bl + p$sd.pred * rnorm(nrow(pop)))
  pop$first <- FALSE
  pop$mu_bl <- bll_pred(p, pop, scen) + pop$e_bl
  high      <- exp(soft_cap(pop$mu_bl)) > scen$chel_threshold
  pop$chel  <- rbinom(nrow(pop), 1, ifelse(high, scen$p_chel_high, scen$p_chel_low))
  pop
}

# Scaled BLL covariates shared by mortality and reproduction
covs <- function(pop)
  list(bl  = (soft_cap(pop$mu_bl) - bl_center) / bl_scale,       # bl.mort.sc
       cum = (log(1 + pop$cum_bl) - cum_center) / cum_scale)     # cum.bl.sc

# After the year: update histories and age
update_hist <- function(pop) {
  pop$cum_bl <- pop$cum_bl + exp(soft_cap(pop$mu_bl))
  pop$n_exp  <- pop$n_exp + p_exp(pop$mu_bl)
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
            k[7] * cv$cum + eps[1])
  mH <- exp(m[2])
  mu_L <- cap_lead(soft_cap(pop$mu_bl))          # BLL as seen by the lead hazard (capped)
  bl_L <- (mu_L - bl_center) / bl_scale
  common <- k[9] * csx + k[10] * unt + k[12] * (prv - nref_L) + k[13] * (cv$cum - cref_L) + eps[2]
  mL <- if (lead_curve)
          exp(m[3] - log1p(exp(-p$lc[["slope"]] * (mu_L - p$lc[["bl50"]]))) + common)
        else
          exp(m[3] + k[11] * bl_L + k[14] * unt * bl_L + k[15] * unt * cv$cum + common)
  eH <- 1 - exp(-exp(m[4] + k[16] * ffd) * hpai_on)
  eL <- if (lead_curve) 1 else p_exp(pop$mu_bl)   # curve model: no exposure state
  exp(-scen$other_mult * mO) * (1 - eH * (1 - exp(-mH))) * (1 - eL * (1 - exp(-mL)))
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
  s_cov <- r$b.par * par + r$b.s.bl * bl + r$b.s.bb * bbx + r$b.s.wc * wcx +
           p$lam[["s"]] * pop$z[i] + eps_r
  chR <- pop$chel[i] * scen$chel_repro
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
  for (v in c("rstate", "bb", "cum_bl", "n_exp", "pchel", "ind_eff")) pop[[v]] <- init_pop[[v]]
  pop
}

rec_cols <- c("N", "adults", "attempts", "fledged", "young_alive", "recruits",
              "released", "chelated", "surv_sub", "n_sub", "surv_ad", "n_ad")

# One replicate: returns a [year, quantity] matrix
run_rep <- function(p, scen) {
  pop <- init_birds(p)
  rec <- matrix(0, n_years + 1, length(rec_cols), dimnames = list(0:n_years, rec_cols))
  rec[1, c("N", "adults")] <- c(nrow(pop), sum(pop$age >= min_breed_age))

  for (t in 1:n_years) {
    n_new <- 0
    if (nrow(pop) > 0) {
      pop <- step_bll(p, pop, scen)
      cv  <- covs(pop)
      rp  <- reproduce(p, pop, cv, scen, rnorm(1, 0, p$r$sd.yr))
      eps <- drop(rnorm(2) %*% p$eps_chol)
      hpai_on <- if (is.na(scen$hpai_every)) rbinom(1, 1, scen$p_hpai) else
                   as.numeric(is.finite(scen$hpai_every) && t %% scen$hpai_every == 0)
      phi <- surv_prob(p, pop, cv, scen, eps, hpai_on)
      if (anyNA(phi)) stop("NA survival in year ", t)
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
par_list <- lapply(draw_idx, function(i) get_pars(post[i, ]))

simulate_scenario <- function(scen) {
  outs <- par_apply(1:n_rep, function(r) run_rep(par_list[[r]], scen))
  R <- aperm(array(unlist(outs), c(n_years + 1, length(rec_cols), n_rep)), c(3, 1, 2))
  dimnames(R) <- list(NULL, 0:n_years, rec_cols)      # [replicate, year, quantity]
  R
}

summarise_scenario <- function(R) {
  N <- R[, , "N"]; A <- R[, , "adults"]
  qe    <- t(apply(A < qe_threshold, 1, cummax))    # ever below threshold
  alive <- N[, n_years + 1] > 0
  yr    <- 2:(n_years + 1)
  tot   <- function(col) sum(R[, yr, col])
  ratio <- function(a, b) if (tot(b) > 0) tot(a) / tot(b) else NA
  list(N_q = apply(N, 2, quantile, c(0.1, 0.5, 0.9)),
       A_q = apply(A, 2, quantile, c(0.1, 0.5, 0.9)),
       p_qe = colMeans(qe),
       p_extinct = mean(!alive),
       log_lambda = (log(N[alive, n_years + 1]) - log(N[alive, 1])) / n_years,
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

t0 <- Sys.time()
results <- lapply(names(scenarios), function(s) {
  cat("Running", s, "...\n")
  R <- simulate_scenario(scenarios[[s]])
  list(R = R, summary = summarise_scenario(R))
})
names(results) <- names(scenarios)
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
             t(x$rates), row.names = NULL)
}))
key <- c("scenario", "N_final_median", "P_qe", "P_extinct", "lambda_median",
         "adult_survival", "attempt_rate", "nest_success", "recruits_per_adult")
print(format(summary_tab[, key], digits = 3), row.names = FALSE)   # full table in the CSV

# Chelation-pathway comparison
path_set <- c("status_quo", "no_treatment", grep("^cpath_", summary_tab$scenario, value = TRUE))
pt <- summary_tab[summary_tab$scenario %in% path_set, ]
if (nrow(pt) > 2) {
  cat("\nChelation pathways (status quo with one pathway off):\n")
  print(format(pt[, c("scenario", "N_final_median", "P_qe", "lambda_median",
                      "lambda_lo80", "lambda_hi80", "adult_survival", "nest_success")],
               digits = 3), row.names = FALSE)
}

# Cause-removal comparison
cause_set <- c("status_quo", "lead_free", "hpai_free", "other_free")
ct <- summary_tab[summary_tab$scenario %in% cause_set, ]
if (nrow(ct) > 1) {
  cat("\nCause-removal comparison:\n")
  print(format(ct[, c("scenario", "N_final_median", "P_qe", "P_extinct", "lambda_median",
                      "lambda_lo80", "lambda_hi80", "adult_survival")], digits = 3),
        row.names = FALSE)
}

write.csv(summary_tab, file.path(out_dir, paste0("pva-summary-", run_tag, ".csv")),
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
##   outputs/pva/pva-plots-<date>.pdf          management scenarios
##   outputs/pva/pva-cause-removal-<date>.pdf  status quo vs *_free scenarios
##   outputs/pva/pva-chel-pathways-<date>.pdf  status quo, no_treatment, cpath_*
##   One colour per scenario; line type shows the scenario group.
## ---------------------------------------------------------------------
yrs  <- 0:n_years
labs <- names(results)

# High-contrast colours (status quo is black); recycled after 15 scenarios
scen_pal <- c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9",
              "#CC79A7", "#8C564B", "#6A3D9A", "#B2182B", "#7F7F00",
              "#1F3A5F", "#999999", "#00A3A3", "#F0C800", "#66A61E")

# Line type by group (from the scenario name, or scenario_groups)
grp <- ifelse(labs == "status_quo", "Status quo",
       ifelse(grepl("_free$", labs), "Cause removal",
       ifelse(grepl("^cpath_", labs), "Chelation pathways",
       ifelse(grepl("^lead", labs), "Lead reduction",
       ifelse(grepl("^chel|^no_treat", labs), "Chelation",
       ifelse(grepl("^rel", labs), "Releases",
       ifelse(grepl("^hpai", labs), "HPAI", "Other")))))))
names(grp) <- labs
if (length(scenario_groups)) grp[names(scenario_groups)] <- scenario_groups
lty_map <- c("Status quo" = "solid", "Lead reduction" = "dashed",
             "Chelation" = "dotdash", "Releases" = "dotted", "HPAI" = "twodash",
             "Cause removal" = "longdash", "Chelation pathways" = "dashed",
             "Other" = "1343")
ltys <- setNames(unname(ifelse(grp %in% names(lty_map), lty_map[grp], "1343")), labs)
lwds <- setNames(ifelse(ltys == "dotted", 3, 2), labs)   # dotted lines drawn thicker

# Scenario sets for the two figures
cause_labs <- labs[grp %in% c("Status quo", "Cause removal")]
path_labs  <- labs[grp %in% c("Status quo", "Chelation pathways") | labs == "no_treatment"]
main_labs  <- labs[!grp %in% c("Cause removal", "Chelation pathways")]

# Colours assigned within each figure, so each figure has its own full palette
pal_for <- function(sc) {
  cl <- setNames(character(length(sc)), sc)
  cl[sc != "status_quo"] <- rep_len(scen_pal, sum(sc != "status_quo"))
  cl[sc == "status_quo"] <- "black"
  cl
}

traj_qe <- function(sc, cl, main, leg_cex) {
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
  plot(NA, xlim = range(yrs), ylim = c(0, 1), xlab = "Year",
       ylab = paste0("P(breeding-age females < ", qe_threshold, ")"),
       main = "Quasi-extinction risk")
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
if (length(main_labs) > 0)
  figs$main <- list(sc = main_labs, file = paste0("pva-plots-", run_tag, ".pdf"),
                    title = "Projected females", cex = 0.7)
if (length(cause_labs) > 1)
  figs$cause <- list(sc = cause_labs, file = paste0("pva-cause-removal-", run_tag, ".pdf"),
                     title = "Cause removal vs status quo", cex = 0.9)

if (sum(grp == "Chelation pathways") > 0)
  figs$paths <- list(sc = path_labs, file = paste0("pva-chel-pathways-", run_tag, ".pdf"),
                     title = "Chelation pathways vs status quo", cex = 0.8)

for (f in figs) {
  pdf(file.path(out_dir, f$file), width = 11, height = 6)
  make_figure(f$sc, f$title, f$cex)
  dev.off()
}
if (interactive()) for (f in figs) make_figure(f$sc, f$title, f$cex)
