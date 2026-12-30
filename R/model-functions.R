#############################################################################
# Model functions for the California condor integrated model
#
# Sourced by fit-model.R, fit-model-lcurve.R, checks.R and prepare-data.R.
#   calc_px, calc_px_curve, calc_po   mortality HMM transition / observation
#                                     matrices (step lead hazard; dose-
#                                     response curve, no exposure state)
#   buildObs, buildTrans, singleProb  reproduction HMM matrices
#   repro_monitors, repro_inits       reproduction parameters to monitor and
#                                     generic starting values
#   prep_repro_data, prep_repro_hmm   reproduction data -> model inputs
#   fit_draws, start_from_draws       starting values from previous fits
#############################################################################
library(nimble)

ilogit <- function(x) 1 / (1 + exp(-x))

#############################################################################
# Mortality HMM: transition (px) and observation (po) matrices
# 12 true states, 13 observation categories. Loop indices are excluded from
# AD so they stay integers.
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

calc_px_curve <- nimbleFunction(
  run = function(hH = double(0),
                 mO = double(0), mH = double(0), mL = double(0)) {
    returnType(double(2))
    # >>> LCURVE: no lead exposure state; the lead hazard mL acts on every
    # bird. Same 12 states as before; states 3, 4, 7, 10 and 11 (lead
    # exposed) are never entered, so calc_po and the data codes are unchanged.
    P <- matrix(0, nrow = 12, ncol = 12)
    aH <- exp(-hH); eH <- 1 - aH        # avoid / experience severe HPAI exposure
    sLO  <- exp(-(mL + mO))             # survive lead + other
    sHLO <- exp(-(mH + mL + mO))        # survive HPAI + lead + other
    dLO  <- aH * (1 - sLO) / (mO + mL)            # deaths, no HPAI, per unit hazard
    dHLO <- eH * (1 - sHLO) / (mO + mL + mH)      # deaths, HPAI exposed, per unit hazard
    v <- numeric(12)
    v[1]  <- aH * sLO                   # alive
    v[2]  <- eH * sHLO                  # alive, HPAI exposed
    v[5]  <- dHLO * mH                  # HPAI death
    v[6]  <- dLO * mL + dHLO * mL       # lead death
    v[8]  <- dLO * mO                   # other-cause death
    v[9]  <- dHLO * mO                  # other-cause death, HPAI exposed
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
# Reproduction HMM: conventions
#############################################################################
## for females alive at the start of the season and old enough to breed.
## Reproduction spans two years: the fledging year, then a rearing year in
## which the parent supervises the dependent young.
## Previous state (observed), used to index attempt probability psi:
##   1 = no attempt detected last season (and not rearing)
##   2 = detected attempt that failed before fledging
##   3 = fledged young, but it died before this nesting season (parent freed)
##   4 = fledged young still alive at the start of this nesting season
##       (this season is a rearing year; psi[4] should be near 0)
##   5 = last season was a rearing year with no attempt detected
##       (post-rearing; psi[5] is the BY -> B arc of the life cycle graph)
## Observation categories for the current season (nest record x behavior):
##   1 found as egg, failed as egg          5 found as nestling, fledged
##   2 found as egg, failed as nestling     6 found only as fledgling
##   3 found as egg, fledged                7 no nest found, nesting behavior yes
##   4 found as nestling, failed            8 no nest found, nesting behavior no
##   9 found as egg, failed, stage of failure unknown (egg or nestling)
## Nesting behavior (yes/no, recorded every season) is imperfectly recorded:
##   bA = P(behavior recorded | female laid)            estimated from found
##        nests, assuming behavior is recorded at the same rate whether or
##        not the nest was found
##   bN = P(behavior recorded | nonbreeder)             e.g. pairing, prospecting
##   bR = P(behavior recorded | rearing female, no attempt)
## A season with no nest and no behavior can still be an undetected failure
## (with probability proportional to 1 - bA), so nothing is assumed certain.

## ---- observation matrices for a run of seasons: [state, obs, season] --------
buildObs <- nimbleFunction(
  run = function(dE = double(1), dN = double(1), dF = double(1), bA = double(0),
                 bN = double(0), bR = double(0), known = double(1),
                 fk = double(1)) {
    ## dF: detection of a nest that fails at the egg stage (during or after
    ## failure, e.g. from egg fragments); dE: live detection in the egg stage
    n <- length(dE)
    out <- nimArray(0, dim = c(6, 15, n))
    for (t in 1:n) {
      out[1, 10, t] <- bN
      out[1, 11, t] <- 1 - bN
      out[6, 10, t] <- bR
      out[6, 11, t] <- 1 - bR
      out[2, 1, t] <- fk[t] * dF[t]
      out[2, 15, t] <- (1 - fk[t]) * dF[t]
      out[2, 10, t] <- (1 - dF[t]) * bA
      out[2, 11, t] <- (1 - dF[t]) * (1 - bA)
      out[3, 2, t] <- fk[t] * dE[t]
      out[3, 15, t] <- (1 - fk[t]) * dE[t]
      out[3, 3, t] <- (1 - dE[t]) * dN[t]
      out[3, 10, t] <- (1 - dE[t]) * (1 - dN[t]) * bA
      out[3, 11, t] <- (1 - dE[t]) * (1 - dN[t]) * (1 - bA)
      ## fledged states: young's status observed (known = 1, classes 4-9) or
      ## missing (known = 0, classes 12-14, produced by both states 4 and 5);
      ## written as products rather than if/else so derivatives are clean
      kn <- known[t]
      out[4, 4, t] <- kn * dE[t]
      out[4, 5, t] <- kn * (1 - dE[t]) * dN[t]
      out[4, 6, t] <- kn * (1 - dE[t]) * (1 - dN[t])
      out[5, 7, t] <- kn * dE[t]
      out[5, 8, t] <- kn * (1 - dE[t]) * dN[t]
      out[5, 9, t] <- kn * (1 - dE[t]) * (1 - dN[t])
      for (k in 4:5) {
        out[k, 12, t] <- (1 - kn) * dE[t]
        out[k, 13, t] <- (1 - kn) * (1 - dE[t]) * dN[t]
        out[k, 14, t] <- (1 - kn) * (1 - dE[t]) * (1 - dN[t])
      }
    }
    returnType(double(3))
    return(out)
  }, buildDerivs = list(run = list(ignore = c("t", "n", "k"))))

## ---- transition matrices: slice t = transition from season t into t+1, -----
## ---- using season t+1's covariates (last slice is unused filler)       -----
buildTrans <- nimbleFunction(
  run = function(apsi = double(1), lp = double(1), sE = double(1),
                 sN = double(1), phidep = double(1)) {
    n <- length(lp)
    out <- nimArray(0, dim = c(6, 6, n))
    for (t in 1:n) {
      if (t < n) {
        for (k in 1:6) {
          if (k == 1) a <- apsi[1]
          if (k == 2 | k == 3) a <- apsi[2]
          if (k == 4) a <- apsi[3]
          if (k == 5) a <- apsi[4]
          if (k == 6) a <- apsi[5]
          psi <- 1 / (1 + exp(-(a + lp[t + 1])))
          if (k == 5) {
            out[k, 6, t] <- 1 - psi        # rearing year
          } else {
            out[k, 1, t] <- 1 - psi        # nonbreeding year
          }
          out[k, 2, t] <- psi * (1 - sE[t + 1])
          out[k, 3, t] <- psi * sE[t + 1] * (1 - sN[t + 1])
          out[k, 4, t] <- psi * sE[t + 1] * sN[t + 1] * (1 - phidep[t + 1])
          out[k, 5, t] <- psi * sE[t + 1] * sN[t + 1] * phidep[t + 1]
        }
      } else {
        for (k in 1:6) out[k, k, t] <- 1
      }
    }
    returnType(double(3))
    return(out)
  }, buildDerivs = list(run = list(ignore = c("t", "k", "n"))))

## ---- observation probabilities for a female with a single season -----------
singleProb <- nimbleFunction(
  run = function(init = double(1), dE = double(0), dN = double(0), dF = double(0),
                 bA = double(0), bN = double(0), bR = double(0),
                 known = double(0), fk = double(0)) {
    out <- nimNumeric(15)
    und <- init[2] * (1 - dF) + init[3] * (1 - dE) * (1 - dN)
    out[10] <- init[1] * bN + init[6] * bR + und * bA
    out[11] <- init[1] * (1 - bN) + init[6] * (1 - bR) + und * (1 - bA)
    out[1] <- fk * init[2] * dF
    out[2] <- fk * init[3] * dE
    out[15] <- (1 - fk) * (init[2] * dF + init[3] * dE)
    out[3] <- init[3] * (1 - dE) * dN
    out[4] <- known * init[4] * dE
    out[5] <- known * init[4] * (1 - dE) * dN
    out[6] <- known * init[4] * (1 - dE) * (1 - dN)
    out[7] <- known * init[5] * dE
    out[8] <- known * init[5] * (1 - dE) * dN
    out[9] <- known * init[5] * (1 - dE) * (1 - dN)
    fl <- (1 - known) * (init[4] + init[5])
    out[12] <- fl * dE
    out[13] <- fl * (1 - dE) * dN
    out[14] <- fl * (1 - dE) * (1 - dN)
    returnType(double(1))
    return(out)
  }, buildDerivs = TRUE)
repro_inits <- function(nyr) {   # generic starting values
  list(r.p.psi = runif(5, 0.3, 0.7), r.b.psi.age = 0,
       r.b.psi.bl = 0, r.p.sE = 0.7, r.p.sN = 0.7,
       r.b.chel.E = 0, r.b.chel.N = 0, r.b.s.bl = 0,
       r.p.dE = 0.6, r.p.dN = 0.6, r.b.d.bb = 0, r.b.dF = 0, r.p.dep = 0.7,
       r.b.par = 0, r.b.psi.age2 = 0, r.b.psi.bb = 0,
       r.b.psi.wc = 0, r.b.s.bb = 0, r.b.s.wc = 0, r.bA = 0.7, r.bN = 0.4, r.bR = 0.3,
       r.sd.yr = 0.3, r.z.yr = rnorm(nyr, 0, 0.1))
}


repro_monitors <- c("r.a.psi", "r.b.psi.age", "r.b.psi.bl", "r.a.sE",
                    "r.a.sN", "r.b.chel.E", "r.b.chel.N", "r.b.s.bl",
                    "r.a.dE", "r.a.dN", "r.b.d.bb", "r.b.dF", "r.a.dep", "r.b.par",
                    "r.b.psi.age2", "r.b.psi.bb", "r.b.psi.wc",
                    "r.b.s.bb", "r.b.s.wc",
                    "r.a.bA", "r.a.bN", "r.a.bR", "r.sd.yr",
                    # the same intercepts on the probability scale
                    "r.p.psi", "r.p.sE", "r.p.sN", "r.p.dE", "r.p.dN",
                    "r.p.dep", "r.bA", "r.bN", "r.bR")

#############################################################################
# Reproduction data -> model inputs
#############################################################################
## -----------------------------------------------------------------------------
## Data preparation
## Input: one row per female per season with columns
##   bird_id, year, age (constl$agec, i.e. age in years + 1),
##   first_stage  "egg", "nestling", "fledgling" or "none"
##   fate         "failed_egg", "failed_nestling", "failed_unknown" (did not
##                fledge, stage of failure unknown), "fledged", or NA (if none).
##                A nest first seen as a nestling with failed_unknown is
##                recoded to failed_nestling (it was already past the egg).
##   nest_behavior 0/1, nesting behavior (pairing, prospecting, nest-site
##                activity) recorded this season; required every season
##   chel_nest    0/1, chelated (held) during the nesting season
##   bl_sc, cum_sc  not needed with plugin_bll = FALSE (the integrated model
##                uses its latent BLL; prepare-data.R does this). Only for a
##                standalone reproduction model with plug-in blood lead.
##   wc           0/1 hatch origin, coded as constl$wc in the mortality model
##   rearing      0/1, female entered this nesting season still supervising a
##                dependent young from last season (a rearing year). Put it
##                on the rearing year's own row. It also tells the model
##                whether last season's fledgling survived to this season.
##   young_alive_next  optional, 0/1 for a fledged nest with no next row
##                (e.g. the female died or the study ended) when the young's
##                status at the next nesting season is known anyway; leave NA
##                otherwise. The model treats unknown status as missing.
##   parent_died_nest 0/1, either parent (the female or her mate) died
##                between laying and fledging; required every season (use 0
##                when there was no attempt or no known mate)
##   parent_died_dep optional and currently unused: its effect on the young's
##                survival to the next season was not identifiable
##   prev_state_known  observed state from the previous season (1-5); needed
##                for each female's first row only, computed for later rows
##   bred_before  optional, 0/1 for the first row (detected attempt before the
##                study); later rows are computed
## -----------------------------------------------------------------------------
prep_repro_data <- function(df, age_center = 15, age_scale = 5,
                            bird_levels = NULL, year_levels = NULL,
                            plugin_bll = TRUE) {
  ## plugin_bll = FALSE: blood lead comes from the latent BLL in the
  ## integrated model, so bl_sc and cum_sc are not needed (set to 0 here and
  ## dropped by the integrated script)
  if (!plugin_bll) { df$bl_sc <- 0; df$cum_sc <- 0 }
  df <- df[order(df$bird_id, df$year), ]
  ## indices into the mortality model's bird (i) x year (t) matrices: pass that
  ## model's bird IDs (row order) and years (column order) so both line up
  if (is.null(bird_levels)) bird_levels <- sort(unique(df$bird_id))
  if (is.null(year_levels)) year_levels <- seq(min(df$year), max(df$year))
  r.i <- match(df$bird_id, bird_levels)
  r.t <- match(df$year, year_levels)
  if (any(is.na(r.i))) stop("bird_id not found in bird_levels: ",
                            paste(unique(df$bird_id[is.na(r.i)]), collapse = ", "))
  if (any(is.na(r.t))) stop("year not found in year_levels: ",
                            paste(unique(df$year[is.na(r.t)]), collapse = ", "))
  stopifnot(all(df$first_stage %in% c("egg", "nestling", "fledgling", "none")))
  bad <- (df$first_stage == "none") != is.na(df$fate)
  if (any(bad)) stop("fate must be NA exactly when first_stage is 'none'")
  if (any(df$first_stage == "fledgling" & df$fate != "fledged"))
    stop("a nest first seen as a fledgling must have fate 'fledged'")
  if (any(df$first_stage == "nestling" & df$fate == "failed_egg", na.rm = TRUE))
    stop("a nest first seen as a nestling cannot fail as an egg")
  df$fate[df$first_stage == "nestling" & df$fate %in% "failed_unknown"] <- "failed_nestling"
  
  key <- paste(df$first_stage, df$fate)
  map <- c("egg failed_egg" = 1, "egg failed_nestling" = 2, "egg fledged" = 3,
           "nestling failed_nestling" = 4, "nestling fledged" = 5,
           "fledgling fledged" = 6, "none NA" = 7, "egg failed_unknown" = 9)
  df$y <- unname(map[key])                 # nest record only (1-7, 9)
  if (any(is.na(df$y))) stop("unrecognised first_stage / fate combination: ",
                             paste(unique(key[is.na(df$y)]), collapse = "; "))
  if (is.null(df$nest_behavior) || any(!df$nest_behavior %in% c(0, 1)))
    stop("nest_behavior must be 0 or 1 in every season")
  df$y8 <- ifelse(df$y == 7, ifelse(df$nest_behavior == 1, 7L, 8L), df$y)
  
  if (is.null(df$rearing) || any(!df$rearing %in% c(0, 1)))
    stop("rearing must be 0 or 1 in every season")
  ## young's status at the next nesting season, from the next row's rearing
  ## flag (same female, next year); optional young_alive_next covers fledged
  ## nests with no next row; otherwise unknown (NA, treated as missing)
  override <- if (is.null(df$young_alive_next)) rep(NA, nrow(df)) else df$young_alive_next
  nxt <- c(df$bird_id[-1] == df$bird_id[-nrow(df)] &
             df$year[-1] == df$year[-nrow(df)] + 1, FALSE)
  df$young_alive_next <- ifelse(nxt, c(df$rearing[-1], NA), override)
  df$young_alive_next[is.na(df$fate) | df$fate != "fledged"] <- NA
  prv <- c(FALSE, nxt[-nrow(df)])        # row has a previous row, prior year
  bad_rear <- df$rearing == 1 & prv & !(c(NA, df$fate[-nrow(df)]) %in% "fledged")
  if (any(bad_rear))
    stop("rearing = 1 but the previous season did not fledge young: bird ",
         paste(unique(df$bird_id[bad_rear]), collapse = ", "))
  if (is.null(df$bred_before)) df$bred_before <- NA
  df$prev <- NA_integer_
  df$bb <- NA_integer_
  for (b in unique(df$bird_id)) {
    r <- which(df$bird_id == b)
    if (any(diff(df$year[r]) != 1))
      warning("bird ", b, " has a gap in its seasons; its previous state ",
              "after the gap is taken from the last recorded season")
    df$prev[r[1]] <- df$prev_state_known[r[1]]
    if (df$rearing[r[1]] == 1) {            # rearing flag fixes state 4
      if (!is.na(df$prev[r[1]]) && df$prev[r[1]] != 4)
        stop("bird ", b, ": first row has rearing = 1 but prev_state_known ",
             "is not 4")
      df$prev[r[1]] <- 4L
    }
    bb0 <- df$bred_before[r[1]]
    if (is.na(bb0)) bb0 <- as.integer(df$prev[r[1]] > 1)
    df$bb[r[1]] <- bb0
    if (length(r) > 1) {
      for (k in 2:length(r)) {        # observed state at the end of season k-1
        q <- r[k - 1]
        df$prev[r[k]] <- if (df$y[q] == 7) {
          if (df$prev[q] == 4) 5L else 1L     # rearing year vs nonbreeder
        } else if (df$fate[q] != "fledged") 2L
        else if (df$rearing[r[k]] == 1) 4L else 3L
      }
      df$bb[r[-1]] <- as.integer(bb0 == 1 |
                                   cumsum(df$y[r] != 7)[-length(r)] > 0)
    }
  }
  if (any(is.na(df$prev))) stop("missing previous state for a first record")
  
  if (is.null(df$bl_sc) || any(!is.finite(df$bl_sc)))
    stop("bl_sc must be a number in every season (no NAs)")
  if (is.null(df$cum_sc) || any(!is.finite(df$cum_sc)))
    stop("cum_sc must be a number in every season (no NAs)")
  if (is.null(df$wc) || any(!df$wc %in% c(0, 1)))
    stop("wc must be 0 or 1 in every season")
  fl <- which(df$fate == "fledged" & !is.na(df$young_alive_next))  # status known
  if (is.null(df$parent_died_nest) || any(!df$parent_died_nest %in% c(0, 1)))
    stop("parent_died_nest must be 0 or 1 in every season")
  
  fd <- which(df$y != 7)                  # seasons with a nest found
  
  list(
    ## all reproduction nodes and constants carry the prefix r. so they cannot
    ## clash with mortality-model names in a joint model
    constants = list(r.nobs = nrow(df), r.nyr = length(year_levels),
                     r.i = r.i, r.t = r.t,          # mortality-matrix indices
                     r.prev = df$prev,
                     r.age.sc = (df$age - age_center) / age_scale,
                     r.age.sc2 = ((df$age - age_center) / age_scale)^2,
                     r.cum = df$cum_sc, r.wc = df$wc,
                     r.bl = df$bl_sc, r.chel = df$chel_nest, r.bb = df$bb,
                     r.parnest = df$parent_died_nest,
                     r.fk = as.integer(!(df$fate %in% "failed_unknown")),  # failure stage known
                     r.rear = as.integer(df$prev == 4),
                     r.nfl = length(fl),
                     r.nfd = length(fd), r.beh = df$nest_behavior),
    data = list(r.y8 = df$y8, r.ydep = df$young_alive_next[fl],
                r.behf = df$nest_behavior[fd]),
    table = df)
}

## ---- data preparation: builds on prep_repro_data() --------------------------
## Each female's seasons must be consecutive (the forward algorithm assumes
## one transition per year). The first season's previous state is taken as
## known (prev_state_known), as in the simplified model.
prep_repro_hmm <- function(df, ...) {   # ... passes bird_levels, year_levels
  p <- prep_repro_data(df, ...)
  tb <- p$table
  dep <- ifelse(is.na(tb$young_alive_next), 0, tb$young_alive_next)
  y10 <- c(1, 2, 4, 3, 5, 6, 10, NA, 15)[tb$y]        # y: 1-7, 9
  y10[tb$y == 7 & tb$nest_behavior == 0] <- 11
  y10[tb$y == 3 & dep == 1] <- 7
  y10[tb$y == 5 & dep == 1] <- 8
  y10[tb$y == 6 & dep == 1] <- 9
  unk <- tb$fate %in% "fledged" & is.na(tb$young_alive_next)
  y10[unk & tb$y == 3] <- 12
  y10[unk & tb$y == 5] <- 13
  y10[unk & tb$y == 6] <- 14
  
  rl <- rle(tb$bird_id)
  en <- cumsum(rl$lengths)
  st <- en - rl$lengths + 1
  multi <- which(rl$lengths > 1)
  single <- which(rl$lengths == 1)
  cst <- p$constants
  cst$r.nfl <- NULL
  list(constants = c(cst, list(
    r.nbird = length(st), r.st = st, r.en = en, r.len = rl$lengths,
    r.prev1 = tb$prev[st], r.rear1 = as.integer(tb$prev[st] == 4),
    r.known = as.integer(!unk),
    r.nmulti = length(multi), r.multi = multi,
    r.nsingle = length(single), r.single = single)),
    data = list(r.y10 = y10, r.behf = p$data$r.behf), table = tb)
}


#############################################################################
# Starting values from previous fits
#   fit_draws(files)   saved draws of one or more fits (a list, one matrix
#                      per file found); stops if none of the files exist
#   start_from_draws(draws, generic, constl)
#                      for each fit in turn, one random draw of every
#                      parameter in `generic` that the fit saved with the
#                      same size (later fits override earlier ones). Starting
#                      values for parameters the fit saved only on another
#                      scale are recovered from it (nu.raw from nu.f,
#                      log.beta.f from beta.f, u.high from t.high, ...).
#                      Parameters found in no fit keep their generic values;
#                      their names are returned in attr(, "generic").
#############################################################################
fit_draws <- function(files) {
  files <- files[!is.null(files)]
  found <- files[file.exists(files)]
  if (!length(found))
    stop("No starting-value fit found (", paste(files, collapse = ", "), "). ",
         "Chains stall from generic values: fit the submodels first and list their output files.")
  if (length(found) < length(files))
    warning("Not found (skipped): ", paste(setdiff(files, found), collapse = ", "))
  lapply(found, function(f) {
    e <- new.env(); load(f, envir = e)
    do.call(rbind, lapply(e$post, function(p) as.matrix(p$samples)))
  })
}
derived_starts <- function(row, constl) {   # parameters saved on another scale
  d <- numeric(0); has <- function(n) any(names(row) == n)
  if (has("nu.f")) d["nu.raw"] <- row[["nu.f"]] - 2.5
  for (p in c("beta.f", "gamma.f", "lambda.r", "lead.slope", "bl50"))
    if (has(p)) d[paste0("log.", p)] <- log(row[[p]])
  for (s in c("high", "low")) {             # censored field tests: u from t
    tc <- grep(paste0("^t\\.", s, "\\["), names(row))
    Tc <- constl[[paste0("T.", s)]]
    if (length(tc) && !is.null(Tc)) {
      gap <- if (s == "high") log(row[tc]) - log(Tc) else log(Tc) - log(row[tc])
      d[sub("^t", "u", names(row)[tc])] <- log(pmax(gap, 1e-8))
    }
  }
  d[!names(d) %in% names(row)]
}
start_from_draws <- function(draws, generic, constl = NULL) {
  if (is.matrix(draws)) draws <- list(draws)
  matched <- character(0)
  for (D in draws) {
    row <- D[sample(nrow(D), 1), ]
    row <- c(row, derived_starts(row, constl))
    for (nm in names(generic)) {
      pat  <- paste0("^", gsub(".", "\\.", nm, fixed = TRUE), "(\\[|$)")
      cols <- grep(pat, names(row))
      if (length(cols) == length(generic[[nm]]) && all(is.finite(row[cols]))) {
        generic[[nm]][] <- row[cols]           # column-major order, as nimble saves
        matched <- c(matched, nm)
      }
    }
  }
  attr(generic, "generic") <- setdiff(names(generic), matched)
  generic
}
