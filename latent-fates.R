#############################################################################
#############################################################################
# Estimated (latent) fates: cause-specific deaths and nest outcomes per year
# (runs on a laptop; NIMBLE compiles the model once per core)
#
# The data record only what was detected: recovered carcasses with a
# diagnosed cause, found nests. This script estimates what actually
# happened, including undetected deaths and undetected nesting attempts.
# For each posterior draw it samples every bird's true state history
# conditional on that bird's own observations (forward filtering, backward
# sampling) through the same transition and observation matrices used in
# the fit (px, po; r.init, r.obsP, r.trP). Summed over birds, each draw
# gives one realisation of the year-by-year numbers of
#   - deaths from HPAI, lead and other causes (detected or not)
#   - birds alive, and lead-exposed birds (step model)
#   - nesting attempts, failures at the egg and nestling stage, nests that
#     fledged young, and young alive at the next season
# and across draws the posterior distribution of each number.
#
# Covers the birds in the model only (monitored free-flying birds; females
# of breeding age for reproduction). Detected numbers are plotted alongside.
#
# Checks: on the first draw the forward pass must reproduce the model's own
# log-likelihood of y and r.y10 (the script stops if it doesn't).
#
# Outputs: outputs/latent/ (CSV tables), figs/<label>/latent_*.png
#############################################################################
library(nimble); library(parallel); library(ggplot2)

#############################################################################
# Settings
#############################################################################
fit_file <- "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-2026-12-10.rdata"
label    <- "main"     # used in output and figure names
n.draws  <- 500        # posterior draws (one latent history per bird per draw)
cpus     <- max(1, detectCores() - 1)
out_dir  <- "outputs/latent"
fig_dir  <- file.path("figs", label)
set.seed(321)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
load(fit_file)                                   # post, run.deets, datl, constl, repro.meta
mycode <- run.deets$model.code
inits  <- run.deets$inits[[1]]$inits
lead_curve <- isTRUE(constl$lead.curve == 1)
px_alias <- lead_curve && !any(grepl("calc_px_curve", deparse(mycode), fixed = TRUE))
samps <- do.call(rbind, lapply(post, function(p) as.matrix(p$samples)))
draws <- samps[round(seq(1, nrow(samps), length.out = n.draws)), ]
nind <- constl$nind; nyr <- constl$nyr
yrs  <- suppressWarnings(as.integer(colnames(datl$y)))
if (is.null(yrs) || anyNA(yrs)) yrs <- seq_len(nyr)
repro.model <- !is.null(datl$r.y10)

#############################################################################
# Forward filtering, backward sampling (plain R, vectorised over birds)
#############################################################################
# Categorical draws, one per row of a weight matrix
draw_cat <- function(W) {
  W <- matrix(W, ncol = ncol(as.matrix(W)))
  P <- W / rowSums(W)
  cp <- P %*% upper.tri(diag(ncol(P)), diag = TRUE)        # row-wise cumulative sums
  pmin(rowSums(runif(nrow(P)) > cp) + 1, ncol(P))
}

# Mortality HMM, as dDHMMo in the model: state at `first` is y.first (known);
# state in year t (t > first) is observed with po[, , t - 1]; the move from
# year t - 1 to t uses px[i, , , t - 1]. Returns sampled states [bird, year]
# and the log-likelihood of each bird's observations.
ffbs_mort <- function(px, po, y, first, yfirst) {
  nind <- dim(px)[1]; S <- dim(px)[2]; nyr <- dim(px)[4]
  A  <- array(0, c(nind, S, nyr))                # filtered state probabilities
  ll <- numeric(nind)
  for (t in 2:nyr) {
    act <- which(first < t)
    if (!length(act)) next
    n  <- length(act)
    ob <- t(matrix(po[, y[act, t], t - 1], S, n))          # P(observed code | state)
    pred <- matrix(0, n, S)
    nw <- which(first[act] == t - 1)                        # first transition: from y.first
    if (length(nw)) {
      b <- act[nw]
      pred[nw, ] <- matrix(px[cbind(rep(b, S), rep(yfirst[b], S), rep(1:S, each = length(b)),
                                    rep(first[b], S))], length(b), S)
    }
    od <- which(first[act] < t - 1)
    if (length(od)) {
      b <- act[od]
      a <- matrix(A[b, , t - 1], length(b), S)
      pr <- matrix(0, length(b), S)
      for (r in 1:S) pr <- pr + a[, r] * matrix(px[b, r, , t - 1], length(b), S)
      pred[od, ] <- pr
    }
    w <- pred * ob; tot <- rowSums(w)
    if (any(!(tot > 0))) stop("Impossible observation for bird(s) ", paste(head(act[!(tot > 0)]), collapse = ", "),
                              " in year ", t)
    A[act, , t] <- w / tot
    ll[act] <- ll[act] + log(tot)
  }
  Z <- matrix(NA_integer_, nind, nyr)
  Z[cbind(1:nind, first)] <- yfirst
  act <- which(first < nyr)
  Z[act, nyr] <- draw_cat(A[act, , nyr])
  for (t in (nyr - 1):2) {
    act <- which(first < t)
    if (!length(act)) next
    n <- length(act)
    w <- matrix(A[act, , t], n, S) *
      matrix(px[cbind(rep(act, S), rep(1:S, each = n), rep(Z[act, t + 1], S), t)], n, S)
    Z[act, t] <- draw_cat(w)
  }
  list(Z = Z, ll = ll)
}

# Reproduction HMM: observation and transition probabilities for every
# female-season, mirroring buildObs() and buildTrans() in R/model-functions.R
# (checked against the compiled model's r.obsP and r.trP on the first draw).
#   O[j, state, category]; Tr[j, from, to] = move from season j to j + 1,
#   using season j + 1's probabilities.
repro_obs <- function(dE, dN, dF, bA, bN, bR, kn, fk) {
  n <- length(dE); O <- array(0, c(n, 6, 15))
  O[, 1, 10] <- bN;            O[, 1, 11] <- 1 - bN
  O[, 6, 10] <- bR;            O[, 6, 11] <- 1 - bR
  O[, 2, 1]  <- fk * dF;       O[, 2, 15] <- (1 - fk) * dF
  O[, 2, 10] <- (1 - dF) * bA; O[, 2, 11] <- (1 - dF) * (1 - bA)
  O[, 3, 2]  <- fk * dE;       O[, 3, 15] <- (1 - fk) * dE
  O[, 3, 3]  <- (1 - dE) * dN
  O[, 3, 10] <- (1 - dE) * (1 - dN) * bA
  O[, 3, 11] <- (1 - dE) * (1 - dN) * (1 - bA)
  O[, 4, 4] <- kn * dE; O[, 4, 5] <- kn * (1 - dE) * dN; O[, 4, 6] <- kn * (1 - dE) * (1 - dN)
  O[, 5, 7] <- kn * dE; O[, 5, 8] <- kn * (1 - dE) * dN; O[, 5, 9] <- kn * (1 - dE) * (1 - dN)
  for (k in 4:5) {
    O[, k, 12] <- (1 - kn) * dE
    O[, k, 13] <- (1 - kn) * (1 - dE) * dN
    O[, k, 14] <- (1 - kn) * (1 - dE) * (1 - dN)
  }
  O
}
repro_trans <- function(apsi, lp, sE, sN, phidep) {
  n <- length(lp); Tr <- array(0, c(n, 6, 6))
  nx <- c(2:n, n)                                 # season j + 1 (last slice unused)
  a_of <- apsi[c(1, 2, 2, 3, 4, 5)]               # previous state -> attempt intercept
  for (k in 1:6) {
    psi <- 1 / (1 + exp(-(a_of[k] + lp[nx])))
    Tr[, k, if (k == 5) 6 else 1] <- 1 - psi
    Tr[, k, 2] <- psi * (1 - sE[nx])
    Tr[, k, 3] <- psi * sE[nx] * (1 - sN[nx])
    Tr[, k, 4] <- psi * sE[nx] * sN[nx] * (1 - phidep[nx])
    Tr[, k, 5] <- psi * sE[nx] * sN[nx] * phidep[nx]
  }
  Tr
}
# Female-season FFBS, vectorised over females by season position.
# init[b, ]: first-season state probabilities; ob[j, ]: P(observed category | state)
ffbs_repro <- function(init, ob, Tr, st, en) {
  nb <- length(st); S <- 6; len <- en - st + 1
  A <- matrix(0, length(ob[, 1]), S); ll <- numeric(nb)
  for (p in 1:max(len)) {
    b <- which(len >= p); j <- st[b] + p - 1; n <- length(b)
    pred <- if (p == 1) matrix(init[b, ], n, S) else {
      pr <- matrix(0, n, S); a <- matrix(A[j - 1, ], n, S)
      for (k in 1:S) pr <- pr + a[, k] * matrix(Tr[j - 1, k, ], n, S)
      pr
    }
    w <- pred * matrix(ob[j, ], n, S); tot <- rowSums(w)
    if (any(!(tot > 0))) stop("Impossible reproduction record for female(s) ", paste(head(b[!(tot > 0)]), collapse = ", "))
    A[j, ] <- w / tot; ll[b] <- ll[b] + log(tot)
  }
  Z <- integer(nrow(A))
  Z[en] <- draw_cat(A[en, , drop = FALSE])
  for (p in rev(seq_len(max(len) - 1))) {
    b <- which(len > p); j <- st[b] + p - 1; n <- length(b)
    w <- matrix(A[j, ], n, S) * matrix(Tr[cbind(rep(j, S), rep(1:S, each = n), rep(Z[j + 1], S))], n, S)
    Z[j] <- draw_cat(w)
  }
  list(Z = Z, ll = ll)
}

# Tallies for one draw
mort_cols <- c("alive", "lead_exposed", "dead_hpai", "dead_lead", "dead_other", "dead_all")
rep_cols  <- c("females", "attempts", "failed_egg", "failed_nestling", "fledged", "young_alive_next")
tally_mort <- function(Z) {
  f <- function(s) colSums(matrix(Z %in% s, nrow(Z)))
  cbind(alive = f(1:4), lead_exposed = f(3:4), dead_hpai = f(5), dead_lead = f(6:7),
        dead_other = f(8:11), dead_all = f(5:11))
}
tally_repro <- function(Z, rt, nyr) {
  f <- function(s) tabulate(rt[Z %in% s], nyr)
  cbind(females = tabulate(rt, nyr), attempts = f(2:5), failed_egg = f(2),
        failed_nestling = f(3), fledged = f(4:5), young_alive_next = f(5))
}
fate_of <- function(Z) {           # each bird's final fate: alive, HPAI, lead, other
  d <- apply(Z, 1, function(z) { z <- z[!is.na(z) & z >= 5 & z <= 11]; if (length(z)) z[1] else 0 })
  cbind(alive = d == 0, hpai = d == 5, lead = d %in% 6:7, other = d %in% 8:11)
}

#############################################################################
# Worker: builds and compiles the model once, then for each draw loads the
# parameters, recalculates the matrices and samples the latent histories
#############################################################################
latent_worker <- function(idx, draws, mycode, constl, datl, inits, par.nodes, sim_rz, px_alias,
                          repro.model) {
  library(nimble); library(nimbleEcology)
  source("R/model-functions.R")
  if (px_alias) assign("calc_px", calc_px_curve, envir = .GlobalEnv)
  
  loader <- nimbleFunction(
    setup = function(model, parCols, calcNodes, rzNodes, simRZ) { sr <- 1 * simRZ },
    run = function(x = double(1)) {
      values(model, parCols) <<- x
      if (sr == 1) model$simulate(rzNodes)     # reproduction year effects (if not saved)
      model$calculate(calcNodes)
    })
  
  m <- nimbleModel(mycode, constants = constl, data = datl, inits = inits,
                   calculate = FALSE, check = FALSE)
  par.cols <- m$expandNodeNames(par.nodes, returnScalarComponents = TRUE)
  missing <- setdiff(par.cols, colnames(draws))
  if (length(missing)) stop("Not monitored: ", paste(head(missing), collapse = ", "))
  rz <- if (repro.model && sim_rz) m$expandNodeNames("r.z.yr") else m$expandNodeNames("mus")[1]
  calcNodes <- m$getDependencies(c(par.nodes, if (sim_rz && repro.model) "r.z.yr"),
                                 self = FALSE, determOnly = TRUE)
  ld <- loader(m, par.cols, calcNodes, rz, sim_rz && repro.model)
  cm <- compileNimble(m); cld <- compileNimble(ld, project = m)
  cm$calculate()
  yNodes <- m$expandNodeNames("y")
  rNodes <- if (repro.model) m$expandNodeNames("r.y10") else character(0)
  
  nyr <- constl$nyr; first <- constl$first
  M <- array(0, c(length(idx), nyr, length(mort_cols)))
  R <- array(0, c(length(idx), nyr, length(rep_cols)))
  fate <- matrix(0, constl$nind, 4)
  set.seed(idx[1])
  for (k in seq_along(idx)) {
    cld$run(draws[idx[k], par.cols])
    mo <- ffbs_mort(cm$px, cm$po, datl$y, first, constl$y.first)
    M[k, , ] <- tally_mort(mo$Z); fate <- fate + fate_of(mo$Z)
    if (k == 1) {                                  # forward pass = model's log-likelihood
      ll_mod <- cm$calculate(yNodes)
      if (abs(sum(mo$ll) - ll_mod) > 1e-6 * abs(ll_mod))
        stop("Mortality forward pass ", sum(mo$ll), " != model log-likelihood ", ll_mod)
    }
    if (repro.model) {
      ob_all <- repro_obs(cm$r.dE, cm$r.dN, cm$r.dF, cm$r.bA, cm$r.bN, cm$r.bR,
                          constl$r.known, constl$r.fk)
      nr <- length(datl$r.y10)
      ob <- matrix(ob_all[cbind(rep(1:nr, 6), rep(1:6, each = nr), rep(datl$r.y10, 6))], nr, 6)
      Tr <- repro_trans(cm$r.a.psi, cm$r.lp, cm$r.sE, cm$r.sN, cm$r.phidep)
      re <- ffbs_repro(cm$r.init, ob, Tr, constl$r.st, constl$r.en)
      R[k, , ] <- tally_repro(re$Z, constl$r.t, nyr)
      if (k == 1) {
        ll_mod <- cm$calculate(rNodes)
        if (abs(sum(re$ll) - ll_mod) > 1e-6 * abs(ll_mod))
          stop("Reproduction forward pass ", sum(re$ll), " != model log-likelihood ", ll_mod)
        if (constl$r.nmulti > 0) {                 # R copies match buildObs/buildTrans
          j <- unlist(lapply(constl$r.multi, function(b) constl$r.st[b]:constl$r.en[b]))
          jt <- unlist(lapply(constl$r.multi, function(b) constl$r.st[b]:(constl$r.en[b] - 1)))
          dO <- max(abs(aperm(cm$r.obsP[, , j, drop = FALSE], c(3, 1, 2)) - ob_all[j, , , drop = FALSE]))
          dT <- max(abs(aperm(cm$r.trP[, , jt, drop = FALSE], c(3, 1, 2)) - Tr[jt, , , drop = FALSE]))
          if (dO > 1e-10 || dT > 1e-10) stop("R copies of buildObs/buildTrans differ from the model")
        }
      }
    }
  }
  list(M = M, R = R, fate = fate)
}

#############################################################################
# Run
#############################################################################
# Parameters loaded from each draw (as in checks.R, conditional mode): the
# posterior latent BLL (mu.bl, z.vec) is kept, not re-simulated
candidates <- c("mus", "kappas", "mu.r", "mu.rho.i", "mu.rho.m", "eps", "sex",
                "mu.blood.lead", "deltas", "ind.eff", "phi", "sd.pred", "sd.ind", "d.one", "z.vec", "mu.bl",
                "log.bl50", "log.lead.slope", "z.frail", "lambda.r", "lambda.s", "lambda.m",
                "r.p.psi", "r.p.sE", "r.p.sN", "r.p.dE", "r.p.dN", "r.p.dep", "r.bA", "r.bN", "r.bR",
                "r.sd.yr", "r.z.yr", "r.b.psi.age", "r.b.psi.age2", "r.b.psi.bl", "r.b.psi.bb", "r.b.psi.wc",
                "r.b.s.bl", "r.b.s.bllag", "r.b.s.bb", "r.b.s.wc", "r.b.chel.E", "r.b.chel.N", "r.b.par",
                "r.b.d.bb", "r.b.dF")
saved <- function(n) any(grepl(paste0("^", gsub(".", "\\.", n, fixed = TRUE), "(\\[|$)"), colnames(draws)))
par.nodes <- Filter(saved, candidates)
if (!"mu.bl" %in% par.nodes) stop("The fit must monitor mu.bl")
# REPS fits: the reproduction year effect is eps[5, ] (loaded with eps), no r.z.yr node
sim_rz <- repro.model && !"r.z.yr" %in% par.nodes &&
  any(grepl("r.z.yr", deparse(mycode), fixed = TRUE))
if (sim_rz) cat("Note: r.z.yr (reproduction year effects) not saved in this fit;",
                "drawn from their distribution for each draw. Saved in fits from fit-model.R.\n")

chunks <- if (cpus == 1) list(1:n.draws) else split(1:n.draws, cut(1:n.draws, cpus, labels = FALSE))
t0 <- Sys.time()
cl <- makeCluster(cpus)
clusterCall(cl, setwd, getwd())
clusterExport(cl, c("draw_cat", "ffbs_mort", "repro_obs", "repro_trans", "ffbs_repro",
                    "tally_mort", "tally_repro", "fate_of", "mort_cols", "rep_cols"))
res <- parLapply(cl, chunks, latent_worker, draws = draws, mycode = mycode, constl = constl,
                 datl = datl, inits = inits, par.nodes = par.nodes, sim_rz = sim_rz,
                 px_alias = px_alias, repro.model = repro.model)
stopCluster(cl)
cat("Latent histories done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

abind_1 <- function(...) { l <- list(...); d <- dim(l[[1]])
array(unlist(lapply(l, function(a) aperm(a, c(2, 3, 1)))), c(d[2], d[3], sum(sapply(l, function(a) dim(a)[1])))) }
M <- do.call(abind_1, lapply(res, `[[`, "M"))      # [year, quantity, draw]
dimnames(M) <- list(yrs, mort_cols, NULL)
if (repro.model) { R <- do.call(abind_1, lapply(res, `[[`, "R")); dimnames(R) <- list(yrs, rep_cols, NULL) }
fate <- Reduce(`+`, lapply(res, `[[`, "fate")) / n.draws

#############################################################################
# Detected numbers (data), year by year
#############################################################################
y.obs <- datl$y
y.obs[outer(1:nind, 1:nyr, function(i, t) t <= constl$first[i])] <- NA
cnt <- function(codes) colSums(matrix(y.obs %in% codes, nind, nyr))
obs_mort <- data.frame(year = yrs, dead_hpai = cnt(5), dead_lead = cnt(6:7),
                       dead_other = cnt(8:11), dead_undiagnosed = cnt(12),
                       dead_all = cnt(5:12))
if (repro.model) {
  ry <- datl$r.y10; rt <- constl$r.t
  obs_rep <- data.frame(year = yrs,
                        found = tabulate(rt[!ry %in% 10:11], nyr),
                        fledged = tabulate(rt[ry %in% c(4:9, 12:14)], nyr))
}

#############################################################################
# Tables
#############################################################################
summ <- function(A, q = c(0.025, 0.25, 0.5, 0.75, 0.975)) {
  do.call(rbind, lapply(dimnames(A)[[2]], function(v) {
    s <- t(apply(A[, v, , drop = FALSE], 1, quantile, q))
    data.frame(year = yrs, quantity = v, mean = apply(A[, v, , drop = FALSE], 1, mean),
               lo95 = s[, 1], lo50 = s[, 2], median = s[, 3], hi50 = s[, 4], hi95 = s[, 5])
  }))
}
ann_m <- summ(M)
ann_m <- ann_m[ann_m$year != yrs[1], ]             # no transitions into the first year
write.csv(ann_m, file.path(out_dir, paste0("latent-mortality-annual-", label, ".csv")), row.names = FALSE)
write.csv(obs_mort, file.path(out_dir, paste0("observed-mortality-annual-", label, ".csv")), row.names = FALSE)

# Whole-period totals: deaths by cause, share of deaths, share recovered
tot <- apply(M[-1, c("dead_hpai", "dead_lead", "dead_other", "dead_all"), , drop = FALSE], c(2, 3), sum)
q3 <- function(x) quantile(x, c(0.025, 0.5, 0.975))
tot_tab <- data.frame(
  cause = c("hpai", "lead", "other", "all"),
  deaths = t(apply(tot, 1, q3)),
  share = rbind(t(apply(sweep(tot[1:3, ], 2, tot[4, ], "/"), 1, q3)), c(1, 1, 1)),
  detected_diagnosed = c(sum(obs_mort$dead_hpai), sum(obs_mort$dead_lead),
                         sum(obs_mort$dead_other), sum(obs_mort$dead_all)))
names(tot_tab) <- c("cause", "deaths_lo95", "deaths_median", "deaths_hi95",
                    "share_lo95", "share_median", "share_hi95", "recovered")
tot_tab[2:4] <- round(tot_tab[2:4]); tot_tab[5:7] <- round(tot_tab[5:7], 3)
tot_tab$recovered[4] <- paste0(sum(obs_mort$dead_all), " (", sum(obs_mort$dead_undiagnosed),
                               " cause undiagnosed)")
cat("\nDeaths over the whole period (all modelled birds):\n"); print(tot_tab, row.names = FALSE)
write.csv(tot_tab, file.path(out_dir, paste0("latent-mortality-totals-", label, ".csv")), row.names = FALSE)

# Each bird's probability of each final fate (birds whose fate is uncertain first)
bird_id <- if (is.null(rownames(datl$y))) seq_len(nind) else rownames(datl$y)
fate_tab <- data.frame(bird = bird_id, round(fate, 3))
fate_tab <- fate_tab[order(-apply(fate, 1, function(p) 1 - max(p))), ]
write.csv(fate_tab, file.path(out_dir, paste0("latent-fate-by-bird-", label, ".csv")), row.names = FALSE)

if (repro.model) {
  ann_r <- summ(R)
  ann_r <- ann_r[ann_r$year %in% yrs[sort(unique(constl$r.t))], ]
  write.csv(ann_r, file.path(out_dir, paste0("latent-reproduction-annual-", label, ".csv")), row.names = FALSE)
  write.csv(obs_rep, file.path(out_dir, paste0("observed-reproduction-annual-", label, ".csv")), row.names = FALSE)
  rt_tot <- apply(R[, c("attempts", "fledged"), , drop = FALSE], c(2, 3), sum)
  cat("\nNesting attempts over the whole period: estimated", paste(round(q3(rt_tot[1, ])), collapse = " / "),
      "(2.5% / median / 97.5%), found", sum(obs_rep$found), "\n")
  cat("Nests that fledged young: estimated", paste(round(q3(rt_tot[2, ])), collapse = " / "),
      ", detected", sum(obs_rep$fledged), "\n")
}

#############################################################################
# Figures
#############################################################################
theme_set(theme_bw(base_size = 11))
band_plot <- function(d, o, labs, ncol, ylab) {
  d$panel <- factor(labs[d$quantity], labs)
  p <- ggplot(d, aes(year)) +
    geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = "grey80") +
    # geom_ribbon(aes(ymin = lo50, ymax = hi50), fill = "grey60") +   # 50% band off (busy); in the CSV
    geom_line(aes(y = median)) +
    facet_wrap(~ panel, ncol = ncol, scales = "free_y") +
    labs(x = NULL, y = ylab) + expand_limits(y = 0)
  if (!is.null(o)) {
    o$panel <- factor(labs[o$quantity], labs)
    p <- p + geom_point(data = o, aes(y = value, shape = "Detected"), colour = "firebrick") +
      scale_shape_manual(NULL, values = 16) + theme(legend.position = "bottom")
  }
  p
}
long_obs <- function(o, cols, as = cols)
  do.call(rbind, Map(function(c, a) data.frame(year = o$year, quantity = a, value = o[[c]]), cols, as))

# 1. Deaths by cause per year: estimated (band) vs recovered with that diagnosis (points)
dl <- c(dead_hpai = "HPAI", dead_lead = "Lead", dead_other = "Other causes", dead_all = "All causes")
p1 <- band_plot(ann_m[ann_m$quantity %in% names(dl), ],
                long_obs(obs_mort[-1, ], names(dl)), dl, 2, "Deaths per year") +
  labs(caption = paste0("Band: estimated deaths of modelled birds (median and 95% CrI), detected or not.\n",
                        "Points: recovered carcasses with that diagnosis ",
                        "(All causes includes carcasses with cause undiagnosed)."))
ggsave(file.path(fig_dir, "latent_deaths_by_cause.png"), p1, width = 9, height = 6.5, dpi = 300)

# 2. Share of deaths by cause, whole period
sh <- data.frame(cause = factor(c("HPAI", "Lead", "Other causes"), c("HPAI", "Lead", "Other causes")),
                 med = tot_tab$share_median[1:3], lo = tot_tab$share_lo95[1:3], hi = tot_tab$share_hi95[1:3])
p2 <- ggplot(sh, aes(cause, med)) + geom_col(fill = "grey60", width = 0.6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = NULL, y = "Share of all deaths (median, 95% CrI)")
ggsave(file.path(fig_dir, "latent_death_shares.png"), p2, width = 5, height = 4, dpi = 300)

# 3. Birds alive and lead-exposed birds per year
al <- c(alive = "Alive (modelled birds)", lead_exposed = "Lead exposed (BLL above threshold)")
if (lead_curve) al <- al[1]
p3 <- band_plot(ann_m[ann_m$quantity %in% names(al), ], NULL, al, 1, "Birds")
ggsave(file.path(fig_dir, "latent_alive_exposed.png"), p3, width = 7, height = 3 + 2.5 * length(al), dpi = 300)

# 4. Nest outcomes per year (females of breeding age in the reproduction data)
if (repro.model) {
  rl <- c(attempts = "Nesting attempts", failed_egg = "Failed at egg stage",
          failed_nestling = "Failed at nestling stage", fledged = "Fledged young",
          young_alive_next = "Young alive at next season")
  ob <- long_obs(obs_rep[obs_rep$year %in% unique(ann_r$year), ], c("found", "fledged"),
                 c("attempts", "fledged"))
  p4 <- band_plot(ann_r[ann_r$quantity %in% names(rl), ], ob, rl, 2, "Number per year") +
    labs(caption = paste0("Band: estimated number (median and 95% CrI), detected or not.\n",
                          "Points: nests found (attempts) and nests detected to fledge."))
  ggsave(file.path(fig_dir, "latent_nest_outcomes.png"), p4, width = 9, height = 8, dpi = 300)
}
cat("\nFigures in", fig_dir, "(latent_*.png); tables in", out_dir, "\n")