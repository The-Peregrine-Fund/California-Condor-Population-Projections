#############################################################################
# Postprocessing: covariate effects for each fit, then a comparison of fits
#
# For each fit listed in `fits`: management-oriented plots of how blood lead
# (BLL), chelation, cumulative lead, age, free-flying time and HPAI affect
# survival, cause of death and reproduction. Every curve is computed from
# joint posterior draws, with covariates not on the x-axis held at a
# reference female (a typical breeding female: unexposed, untreated, no
# HPAI, average year). Lines: posterior median; ribbons: 80% and 95% CrIs.
# Then the main curves of all fits are overlaid for comparison.
#
# Works with the current fits: the step model with or without the
# untreated x BLL interactions, and the dose-response (lead-curve) model.
# The lead hazard's form is read from each fit (constl$lead.curve,
# constl$lead.int.dropped). BLL above bll_support is shaded: few tested
# birds there, so predictions are extrapolation.
#
# Outputs: figs/<fit label>/*.png, figs/compare/*.png,
#          outputs/postprocess/covariate-effects-<label>-<date>.pdf,
#          outputs/postprocess/covariate-effects-<table>-<label>-<date>.csv,
#          outputs/postprocess/compare-fits-<date>.pdf
#############################################################################
library(ggplot2)

#############################################################################
# 1. SETTINGS
#############################################################################
fits <- c(
  main         = "outputs/integrated-mort-repro-factor1-nexp-2026-12-04.rdata",
  interactions = "outputs/integrated-mort-repro-factor1-nexp-interactions-2026-12-04.rdata",
  lcurve       = "outputs/integrated-mort-repro-factor1-lcurve-2026-12-03.rdata"
)
fig_root <- "figs"
out_dir  <- "outputs/postprocess"
n_keep   <- 2000         # posterior draws used per fit (thinned evenly)
FEMALE   <- 0            # sex code for females in datl$sex
bll_bg   <- 5            # background BLL (ug/dL), baseline of the relative plots
min_breed_age <- 5       # youngest breeding age: reproduction-by-age plots start here
bll_support <- 200       # BLL plots: shade above this
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(fits))

#############################################################################
# 2. EACH FIT (sections 2-9 run once per fit, in their own environment)
#############################################################################
curves <- list()
for (fit_label in names(fits)) {
  cat("\n==== ", fit_label, ": ", fits[[fit_label]], " ====\n", sep = "")
  curves[[fit_label]] <- local({
  model_file <- fits[[fit_label]]
  fig_dir <- file.path(fig_root, fit_label)
  run_tag <- paste0(fit_label, "-", format(Sys.Date()))
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

  fit <- new.env()
  load(model_file, envir = fit)
  constl <- fit$constl; datl <- fit$datl; repro.meta <- fit$repro.meta
  nyr <- constl$nyr
  cn  <- colnames(fit$post[[1]]$samples)

  has_factor <- all(c("lambda.r", "lambda.s") %in% cn)     # shared factor on reproduction
  # no exposure state, logistic lead curve: from the saved flag, or from the
  # curve's parameters being in the posterior (fits saved without the flag)
  lead_curve <- isTRUE(constl$lead.curve == 1) || all(c("log.bl50", "lead.slope") %in% cn)
  cat("Lead hazard:", if (lead_curve) "dose-response curve" else "exposure step + log-linear BLL", "\n")
  alt_int <- function(a, p) if (all(a %in% cn)) a else p   # logit-scale or probability-scale intercepts
  psi_cols <- alt_int(paste0("r.a.psi[", 1:5, "]"), paste0("r.p.psi[", 1:5, "]"))
  int_cols <- c(sE = alt_int("r.a.sE", "r.p.sE"), sN = alt_int("r.a.sN", "r.p.sN"),
                dE = alt_int("r.a.dE", "r.p.dE"), dN = alt_int("r.a.dN", "r.p.dN"),
                dep = alt_int("r.a.dep", "r.p.dep"))
  need <- c(paste0("l.mus[", 1:4, "]"), paste0("kappas[", 1:16, "]"),
            paste0("eps[1, ", 1:(nyr - 1), "]"), paste0("eps[2, ", 1:(nyr - 1), "]"),
            if (has_factor) c("lambda.r", "lambda.s"),
            if (lead_curve) c("log.bl50", "lead.slope"),
            psi_cols, int_cols,
            "r.b.psi.age", "r.b.psi.age2", "r.b.psi.bl", "r.b.psi.bb",
            "r.b.psi.wc", "r.b.s.bl", "r.b.s.bb", "r.b.s.wc",
            "r.b.chel.E", "r.b.chel.N", "r.b.par", "r.b.d.bb")
  miss <- setdiff(need, cn)
  if (length(miss)) stop("Not monitored: ", paste(miss, collapse = ", "))
  D <- do.call(rbind, lapply(fit$post, function(x) as.matrix(x$samples[, need, drop = FALSE])))
  D <- D[round(seq(1, nrow(D), length.out = min(n_keep, nrow(D)))), ]
  # put all reproduction intercepts on the logit scale, named r.a.*
  to_logit <- function(cols, a_names) {
    for (k in seq_along(cols)) if (cols[k] != a_names[k]) {
      D[, cols[k]] <<- qlogis(D[, cols[k]]); colnames(D)[colnames(D) == cols[k]] <<- a_names[k]
    }
  }
  to_logit(psi_cols, paste0("r.a.psi[", 1:5, "]"))
  to_logit(int_cols, c("r.a.sE", "r.a.sN", "r.a.dE", "r.a.dN", "r.a.dep"))
  rm(fit); invisible(gc())
  g <- function(nm) D[, nm]
  # kappas dropped from the fit (prior-only draws) are set to 0
  k_dropped <- c(if (isTRUE(constl$lead.int.dropped == 1) || lead_curve) c(14, 15))   # not in the lead hazard
  cat("Lead hazard chelation interactions (kappas[14], [15]):",
      if (length(k_dropped)) "dropped in this fit" else "estimated", "\n")
  k <- function(i) if (i %in% k_dropped) rep(0, nrow(D)) else D[, paste0("kappas[", i, "]")]
  # lead hazard: past exposure and cumulative BLL centred on exposed birds (LREF fits)
  nref_L <- if (is.null(constl$nexp.ref.L)) 0 else constl$nexp.ref.L
  cref_L <- if (is.null(constl$cum.ref.L))  0 else constl$cum.ref.L

  # Covariate transformations, exactly as in the model
  cc       <- function(x) 2 * x - 1                                   # centered.cat: -1/+1
  soft_cap <- function(x) 0.5 * (x + log(2000) - sqrt((x - log(2000))^2 + 0.01))
  bl_sc    <- function(bll) (soft_cap(log(bll)) - constl$bl.center) / constl$bl.scale
  cum_sc   <- function(cum) (log(1 + cum) - constl$cum.center) / constl$cum.scale
  cum_raw  <- function(sc) exp(sc * constl$cum.scale + constl$cum.center) - 1
  nexp_sc  <- function(n) (n - constl$nexp.center) / constl$nexp.scale
  p_exp    <- function(bll) 1e-4 + (1 - 2e-4) * plogis(1.702 * (log(bll) - constl$log.thresh) / constl$s.exp)

  # age.sc and r.age.sc are linear in age: recover the scaling from the data
  if (is.null(constl$agec)) stop("constl$agec (age in years) is needed to scale age")
  ok <- is.finite(constl$agec) & is.finite(constl$age.sc)
  # agec = age + 1 (calendar-year age class), so age in years = agec - 1
  fa <- coef(lm(constl$age.sc[ok] ~ I(constl$agec[ok] - 1)))
  age_sc <- function(age) fa[1] + fa[2] * age
  fr <- coef(lm(constl$r.age.sc ~ repro.meta$age))
  r_age_sc <- function(age) fr[1] + fr[2] * age
  age_rng   <- range(constl$agec - 1, na.rm = TRUE)      # ages observed (mortality)
  breed_rng <- range(repro.meta$age, na.rm = TRUE)       # ages observed (reproduction)

  # free-flying time: ffd runs from full captivity (min) to fully free (max)
  ffd_rng  <- range(constl$ffd, na.rm = TRUE)
  ffd_free <- median(constl$ffd[constl$chel == 0], na.rm = TRUE)
  ffd_chel <- median(constl$ffd[constl$chel == 1], na.rm = TRUE)

  # year labels from the columns of y (e.g. "Y2023" -> 2023)
  yr_lab <- suppressWarnings(as.numeric(gsub("[^0-9]", "", colnames(datl$y))))
  if (anyNA(yr_lab)) yr_lab <- seq_len(nyr)

  # Observed BLLs (lab, else field x 1.8) and cumulative lead through last year
  # (sum of annual peak BLLs, untested years filled with the median observed
  # BLL, as in the model's centring)
  obs_bll <- matrix(NA_real_, constl$nind, nyr)
  fld <- if (!is.null(datl$log.field)) exp(datl$log.field) else datl$field.blood.lead.long
  obs_bll[cbind(constl$f.indiv.ind, constl$f.time.ind)] <- fld * 1.8
  obs_bll[cbind(constl$l.indiv.ind, constl$l.time.ind)] <- datl$lab.blood.lead.long
  fill_bll <- obs_bll; fill_bll[is.na(fill_bll)] <- median(obs_bll, na.rm = TRUE)
  cum_obs <- matrix(NA_real_, constl$nind, nyr)
  for (i in seq_len(constl$nind)) {
    f1 <- constl$first[i]; cum_obs[i, f1] <- 0
    if (f1 < nyr) for (t in (f1 + 1):nyr) cum_obs[i, t] <- cum_obs[i, t - 1] + fill_bll[i, t - 1]
  }
  # cumulative lead of a typical breeding female (mean over the female-seasons)
  ref_cum_sc <- mean(cum_sc(cum_obs[cbind(constl$r.i, constl$r.t)]), na.rm = TRUE)

  #############################################################################
  # 3. REFERENCE FEMALE
  # Covariates not on the x-axis are held here. Current BLL is low (unexposed);
  # cumulative lead is that of a typical breeding female (ref_cum_sc); past
  # exposure years at the data mean; average year (eps = 0); factor score 0.
  #############################################################################
  ref <- list(sex = FEMALE, age = 15, wc = round(mean(constl$r.wc)), bll = 10,
              chel = 0, ffd = ffd_free, cum.sc = ref_cum_sc, nexp.sc = 0,
              z = 0, hpai = 0, eps1 = 0, eps2 = 0,
              prev = 1, bb = 1, chel_nest = 0, parnest = 0, reps = 0)

  #############################################################################
  # 4. PREDICTION FUNCTIONS (vectors over posterior draws)
  #############################################################################
  # log of the logistic lead dose-response curve (lcurve fits), per draw
  lcurve <- function(bll) -log1p(exp(-g("lead.slope") * (soft_cap(log(bll)) - g("log.bl50"))))
  # lead-hazard ratio, chelated / untreated, per draw (the same at every BLL for lcurve fits)
  chel_hr <- function(b) if (lead_curve) exp(-k(10)) else exp(-(k(10) + k(14) * bl_sc(b) + k(15) * ref$cum.sc))

  # Annual survival and probabilities of dying of each cause (calc_px)
  mort <- function(x) {
    sx <- cc(x$sex); unt <- 1 - x$chel; bl <- bl_sc(x$bll)
    mO <- exp(g("l.mus[1]") + k(1) * x$ffd + k(2) * sx + k(3) * age_sc(x$age) +
              k(5) * cc(x$chel) + k(6) * x$nexp.sc + k(7) * x$cum.sc + x$eps1)
    mH <- exp(g("l.mus[2]"))
    mL <- if (lead_curve)
            exp(g("l.mus[3]") + lcurve(x$bll) + k(9) * sx + k(10) * unt + k(12) * (x$nexp.sc - nref_L) +
                k(13) * (x$cum.sc - cref_L) + x$eps2)
          else
            exp(g("l.mus[3]") + k(9) * sx + k(10) * unt + k(11) * bl + k(12) * (x$nexp.sc - nref_L) +
                k(13) * (x$cum.sc - cref_L) + k(14) * unt * bl + k(15) * unt * x$cum.sc + x$eps2)
    eH <- (1 - exp(-exp(g("l.mus[4]") + k(16) * x$ffd))) * x$hpai
    eL <- if (lead_curve) 1 else p_exp(x$bll)        # lcurve: lead hazard acts on every bird
    sO <- exp(-mO); sHO <- exp(-(mH + mO)); sLO <- exp(-(mL + mO)); sHLO <- exp(-(mH + mL + mO))
    aH <- 1 - eH; aL <- 1 - eL
    list(survival = aH * aL * sO + eH * aL * sHO + aH * eL * sLO + eH * eL * sHLO,
         p_lead  = aH * eL * (1 - sLO) * mL / (mO + mL) + eH * eL * (1 - sHLO) * mL / (mO + mL + mH),
         p_hpai  = eH * aL * (1 - sHO) * mH / (mO + mH) + eH * eL * (1 - sHLO) * mH / (mO + mL + mH),
         p_other = aH * aL * (1 - sO) + eH * aL * (1 - sHO) * mO / (mO + mH) +
                   aH * eL * (1 - sLO) * mO / (mO + mL) + eH * eL * (1 - sHLO) * mO / (mO + mL + mH),
         p_hpai_exposed = eH,
         h_lead = mL,                                        # lead hazard (given exposure)
         p_lead_given_exposed = (1 - sLO) * mL / (mO + mL))  # no HPAI, exposed to lead
  }

  # Attempt, egg and nestling survival, nest success, fledglings per female
  repro <- function(x) {
    lr <- if (has_factor) g("lambda.r") else 0
    ls <- if (has_factor) g("lambda.s") else 0
    ra <- r_age_sc(x$age); blc <- bl_sc(x$bll) - constl$r.bl.ref
    psi <- plogis(g(paste0("r.a.psi[", x$prev, "]")) + g("r.b.psi.age") * ra + g("r.b.psi.age2") * ra^2 +
                  g("r.b.psi.bl") * blc + g("r.b.psi.bb") * cc(x$bb) +
                  g("r.b.psi.wc") * cc(x$wc) + lr * x$z)
    s_cov <- g("r.b.par") * x$parnest + g("r.b.s.bl") * blc +
             g("r.b.s.bb") * cc(x$bb) + g("r.b.s.wc") * cc(x$wc) + ls * x$z + x$reps
    sE <- plogis(g("r.a.sE") + g("r.b.chel.E") * x$chel_nest + s_cov)
    sN <- plogis(g("r.a.sN") + g("r.b.chel.N") * x$chel_nest + s_cov)
    list(attempt = psi, egg_survival = sE, nestling_survival = sN,
         nest_success = sE * sN, fledglings_per_female = psi * sE * sN)
  }

  # Sweep one covariate over `values` (other covariates from `base`); returns a
  # long data frame of posterior summaries for the quantities in `what`
  summ <- function(v) setNames(c(median(v), quantile(v, c(0.025, 0.975, 0.1, 0.9), names = FALSE)),
                               c("med", "lo95", "hi95", "lo80", "hi80"))
  sweep_cov <- function(f, var, values, what, base = ref, xval = values, ...) {
    lab <- list(...)
    do.call(rbind, lapply(seq_along(values), function(i) {
      x <- base; x[[var]] <- values[i]; res <- f(x)
      do.call(rbind, lapply(what, function(w) {
        s <- summ(res[[w]])
        out <- data.frame(x = xval[i], quantity = w, med = s[1], lo95 = s[2], hi95 = s[3],
                          lo80 = s[4], hi80 = s[5], row.names = NULL)
        for (nm in names(lab)) out[[nm]] <- lab[[nm]]      # labels, e.g. group = "Chelated"
        out
      }))
    }))
  }

  #############################################################################
  # 5. PLOTTING HELPERS
  #############################################################################
  plots <- list()
  save_plot <- function(p, name, w = 7, h = 4.5) {
    plots[[name]] <<- p
    ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
    invisible(p)
  }
  ribbons <- function(group = NULL) {     # 95% and 80% ribbons plus median line
    if (is.null(group))
      list(geom_ribbon(aes(ymin = lo95, ymax = hi95), alpha = 0.15),
           geom_ribbon(aes(ymin = lo80, ymax = hi80), alpha = 0.25),
           geom_line(aes(y = med), linewidth = 0.8))
    else
      list(geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = .data[[group]]), alpha = 0.15),
           geom_ribbon(aes(ymin = lo80, ymax = hi80, fill = .data[[group]]), alpha = 0.25),
           geom_line(aes(y = med, colour = .data[[group]]), linewidth = 0.8))
  }
  thm <- theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.title = element_blank())
  pal <- c(Untreated = "#D55E00", Chelated = "#0072B2", Female = "#CC79A7", Male = "#009E73",
           "Other causes" = "#7F7F7F", Lead = "#D55E00", HPAI = "#E69F00",
           "Lead, untreated" = "#D55E00", "Lead, chelated" = "#0072B2",
           "Annual survival" = "#1F3A5F", "Fledglings per female" = "#009E73")
  bll_breaks <- c(1, 3, 10, 27, 100, 300, 1000)
  # shaded band above the BLL range the data support (added to every BLL-axis plot)
  beyond_support <- annotate("rect", xmin = bll_support, xmax = Inf, ymin = -Inf, ymax = Inf,
                             fill = "grey50", alpha = 0.12)
  key <- list()    # numbers for the text, written to CSV at the end

  # Observed BLLs by treatment, to show data support
  chel_mat <- constl$chel
  support <- data.frame(bll = obs_bll[!is.na(obs_bll) & !is.na(chel_mat)],
                        group = ifelse(chel_mat[!is.na(obs_bll) & !is.na(chel_mat)] == 1,
                                       "Chelated", "Untreated"))
  support <- support[support$bll > 27, ]          # exposed bird-years only
  rug_untreated <- geom_rug(data = support[support$group == "Untreated", ], aes(x = bll),
                            inherit.aes = FALSE, sides = "b", alpha = 0.5, colour = pal["Untreated"])

  #############################################################################
  # 6. MORTALITY
  #############################################################################
  bll_grid <- exp(seq(log(1), log(1000), length.out = 80))
  treat <- list(Untreated = list(chel = 0, ffd = ffd_free, chel_nest = 0),
                Chelated  = list(chel = 1, ffd = ffd_chel, chel_nest = 1))
  # A chelated bird is also held, so it gets the chelated bird-years' median
  # free-flying time. Chelated curves start at 27 ug/dL (treatment threshold);
  # the rug marks observed BLLs (>27) in untreated bird-years.
  treated_only_above <- function(d, col = "group") d[!(d[[col]] == "Chelated" & d$x < 27), ]

  ## M1. Annual survival vs current BLL, by treatment, with and without HPAI
  d <- do.call(rbind, lapply(names(treat), function(tr) do.call(rbind, lapply(0:1, function(h)
    sweep_cov(mort, "bll", bll_grid, "survival", base = modifyList(ref, c(treat[[tr]], hpai = h)),
              group = tr, hpai = c("No HPAI", "HPAI outbreak year")[h + 1])))))
  d$hpai <- factor(d$hpai, c("No HPAI", "HPAI outbreak year"))
  d <- treated_only_above(d)
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + rug_untreated +
    geom_vline(xintercept = 27, linetype = "dashed") + facet_wrap(~hpai) +
    beyond_support + scale_x_log10(breaks = bll_breaks) + scale_colour_manual(values = pal) +
    scale_fill_manual(values = pal) + coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Current blood lead (ug/dL)", y = "Annual survival") + thm, "M1_survival_by_BLL")
  key$curve_survival <- d          # for the comparison across fits

  ## M2. Cause of death vs current BLL, by treatment (no HPAI)
  d <- do.call(rbind, lapply(names(treat), function(tr)
    sweep_cov(mort, "bll", bll_grid, c("p_lead", "p_other"),
              base = modifyList(ref, treat[[tr]]), treatment = tr)))
  d$group <- c(p_lead = "Lead", p_other = "Other causes")[d$quantity]
  d <- treated_only_above(d, "treatment")
  d$treatment <- factor(d$treatment, names(treat))
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") +
    geom_vline(xintercept = 27, linetype = "dashed") + facet_wrap(~treatment) +
    beyond_support + scale_x_log10(breaks = bll_breaks) + scale_colour_manual(values = pal) +
    scale_fill_manual(values = pal) +
    labs(x = "Current blood lead (ug/dL)", y = "Probability of dying within the year") + thm,
    "M2_cause_of_death_by_BLL")
  key$curve_cause <- d             # for the comparison across fits

  ## M3. Chelation: lead-hazard ratio, chelated vs untreated (chel.lhr)
  bl_hr <- exp(seq(log(27), log(1000), length.out = 60))
  hr <- sapply(bl_hr, chel_hr)
  d <- data.frame(x = bl_hr, t(apply(hr, 2, summ))); names(d)[2:6] <- c("med", "lo95", "hi95", "lo80", "hi80")
  key$curve_chel_hr <- d           # for the comparison across fits
  save_plot(ggplot(d, aes(x = x)) + ribbons() + rug_untreated +
    geom_hline(yintercept = 1, linetype = "dashed") +
    beyond_support + scale_x_log10(breaks = bll_breaks[bll_breaks >= 27]) + scale_y_log10() +
    labs(x = "Current blood lead (ug/dL)",
         y = "Lead mortality hazard ratio\n(chelated / untreated)",
         caption = "Below 1: chelation lowers the lead hazard. Rug: observed untreated exposed bird-years.") +
    thm, "M3_chelation_hazard_ratio")
  key$chel_hr <- data.frame(bll = c(27, 50, 100, 200, 500),
    t(sapply(c(27, 50, 100, 200, 500), function(b) summ(chel_hr(b)))))

  #############################################################################
  # 6b. LEAD MORTALITY: BLOOD LEAD x CHELATION
  # In the lead hazard, kappas[11] is the BLL slope for CHELATED birds (the
  # reference) and kappas[11] + kappas[14] the slope for untreated birds. Lead
  # deaths also need lead exposure (BLL above 27 ug/dL), so most of the BLL
  # effect on lead mortality is the exposure step, not kappas[11]. These plots
  # separate the two and show which bird-years inform each slope.
  #############################################################################
  ## Data support: exposed bird-years and lead deaths by treatment that year.
  ## A lead death (y = 6 or 7) in column t + 1 happened during year t.
  yy <- datl$y; nt_ <- min(ncol(chel_mat), nyr - 1)
  sup <- do.call(rbind, lapply(seq_len(nt_), function(t) data.frame(
    bird = seq_len(nrow(yy)), t = t, chel = chel_mat[, t], bll = obs_bll[, t],
    alive = yy[, t] %in% 1:2, lead_death = yy[, t + 1] %in% 6:7)))
  sup <- sup[sup$alive & !is.na(sup$chel), ]
  sup$treatment <- ifelse(sup$chel == 1, "Chelated", "Untreated")
  key$lead_support <- do.call(rbind, lapply(c("Chelated", "Untreated"), function(tr) {
    s <- sup[sup$treatment == tr, ]
    data.frame(treatment = tr,
               bird_years = nrow(s),
               with_bll = sum(!is.na(s$bll)),
               exposed_observed = sum(s$bll > 27, na.rm = TRUE),
               lead_deaths = sum(s$lead_death),
               lead_deaths_with_bll = sum(s$lead_death & !is.na(s$bll)),
               lead_deaths_bll_below_27 = sum(s$lead_death & s$bll <= 27, na.rm = TRUE),
               median_bll_lead_deaths = median(s$bll[s$lead_death], na.rm = TRUE),
               median_bll_exposed = median(s$bll[s$bll > 27], na.rm = TRUE))
  }))
  cat("\nData behind the lead-mortality slopes (treatment in the year of death):\n")
  print(key$lead_support, row.names = FALSE)
  if (any(key$lead_support$lead_deaths_with_bll < 0.5 * key$lead_support$lead_deaths))
    cat("Most lead deaths in some group have no BLL from that year: their BLL is imputed\n",
        "(AR(1) + individual effect), which flattens the estimated slope.\n")

  ## L1. P(lead death | exposed) vs current BLL, chelated and untreated together.
  ## Rugs: bottom = observed exposed bird-years; top = lead deaths with a BLL that year.
  bl_exp <- exp(seq(log(if (lead_curve) 1 else 27), log(1000), length.out = 60))   # lcurve: no threshold
  d <- do.call(rbind, lapply(names(treat), function(tr)
    sweep_cov(mort, "bll", bl_exp, "p_lead_given_exposed",
              base = modifyList(ref, treat[[tr]]), group = tr)))
  lo_rug <- if (lead_curve) 0 else 27
  rug_exp  <- sup[!is.na(sup$bll) & sup$bll > lo_rug, ]
  rug_dead <- sup[!is.na(sup$bll) & sup$lead_death & sup$bll > lo_rug, ]
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") +
    geom_rug(data = rug_exp, aes(x = bll, colour = treatment), inherit.aes = FALSE,
             sides = "b", alpha = 0.4) +
    geom_rug(data = rug_dead, aes(x = bll, colour = treatment), inherit.aes = FALSE,
             sides = "t", linewidth = 0.8) +
    beyond_support + scale_x_log10(breaks = bll_breaks[bll_breaks >= lo_rug]) +
    scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
    labs(x = "Current blood lead (ug/dL)",
         y = if (lead_curve) "Probability of dying of lead\nwithin the year" else
               "Probability of dying of lead\nwithin the year, if exposed",
         caption = paste("Bottom rug: observed bird-years. Top rug: lead deaths with a BLL that year.",
                         "\nNo HPAI; cumulative lead of a typical breeding female.")) + thm,
    "L1_lead_death_given_exposure")

  ## L2. BLL effect on the lead hazard. Step fits: hazard multiplier per
  ## doubling of BLL. Curve fits: the curve's parameters (L2b below).
  if (lead_curve) {
    cp <- rbind("BLL at half the ceiling, bl50 (ug/dL)"   = summ(exp(g("log.bl50"))),
                "Slope per unit log BLL"                    = summ(g("lead.slope")),
                "Ceiling: annual P(lead death), chelated"   = summ(1 - exp(-exp(g("l.mus[3]")))),
                "Ceiling: annual P(lead death), untreated"  = summ(1 - exp(-exp(g("l.mus[3]") + k(10)))),
                "Hazard ratio, untreated / chelated"        = summ(exp(k(10))))
    key$lead_curve <- cp
    print(round(cp, 3))
    # prior vs posterior for the curve (wide priors: little overlap = data-informed)
    pr <- list(bl50 = exp(rnorm(1e5, log(100), 1)), slope = exp(rnorm(1e5, log(2), 0.75)),
               hmax = exp(rnorm(1e5, 0, 1)))
    po <- list(bl50 = exp(g("log.bl50")), slope = g("lead.slope"), hmax = exp(g("l.mus[3]")))
    ov <- sapply(names(pr), function(nm) {
      br <- quantile(c(pr[[nm]], po[[nm]]), c(0.001, 0.999)); b <- seq(log(br[1]), log(br[2]), length.out = 60)
      h1 <- hist(log(pmin(pmax(pr[[nm]], br[1]), br[2])), b, plot = FALSE)$density
      h2 <- hist(log(pmin(pmax(po[[nm]], br[1]), br[2])), b, plot = FALSE)$density
      sum(pmin(h1, h2) * diff(b))
    })
    key$lead_curve_prior_overlap <- ov
    cat("Prior-posterior overlap (lead curve; > 0.35 = mostly prior):\n"); print(round(ov, 2))
    d <- rbind(data.frame(par = "bl50 (ug/dL)", src = "Prior", v = pr$bl50),
               data.frame(par = "bl50 (ug/dL)", src = "Posterior", v = po$bl50),
               data.frame(par = "slope", src = "Prior", v = pr$slope),
               data.frame(par = "slope", src = "Posterior", v = po$slope),
               data.frame(par = "ceiling h.max (chelated)", src = "Prior", v = pr$hmax),
               data.frame(par = "ceiling h.max (chelated)", src = "Posterior", v = po$hmax))
    save_plot(ggplot(d, aes(x = v, fill = src)) + geom_density(alpha = 0.4, colour = NA) +
      facet_wrap(~par, scales = "free") + scale_x_log10() +
      scale_fill_manual(values = c(Prior = "grey60", Posterior = "#0072B2")) +
      labs(x = NULL, y = "Density") + thm, "L2_lead_curve_prior_posterior", w = 9, h = 3.5)
  } else {
  dbl <- function(b) exp(b * log(2) / constl$bl.scale)
  sl <- rbind("Chelated: kappas[11]"              = summ(dbl(k(11))),
              "Untreated: kappas[11] + kappas[14]" = summ(dbl(k(11) + k(14))),
              "Untreated / chelated: kappas[14]"   = summ(dbl(k(14))))
  if (14 %in% k_dropped) sl <- sl[1, , drop = FALSE]   # one slope for both (interaction dropped)
  d <- data.frame(term = factor(rownames(sl), rev(rownames(sl))), sl)
  names(d)[2:6] <- c("med", "lo95", "hi95", "lo80", "hi80")
  save_plot(ggplot(d, aes(y = term, x = med)) + geom_vline(xintercept = 1, linetype = "dashed") +
    geom_linerange(aes(xmin = lo95, xmax = hi95)) + geom_linerange(aes(xmin = lo80, xmax = hi80), linewidth = 1.5) +
    geom_point(size = 2.5) + scale_x_log10() +
    labs(y = NULL, x = "Lead hazard multiplier per doubling of BLL") + thm, "L2_lead_BLL_slopes", w = 7, h = 3)
  key$lead_bll_slopes <- sl
  key$lead_bll_slope_p_positive <- c(chelated = mean(k(11) > 0), untreated = mean(k(11) + k(14) > 0),
                                     difference = mean(k(14) > 0))
  }

  ## L3. Posterior correlations among the lead-hazard parameters: strong
  ## correlations show which terms the data cannot separate.
  if (lead_curve) {
    lc  <- c("l.mus[3]", "log.bl50", "lead.slope", paste0("kappas[", c(9, 10, 12, 13), "]"))
    lab <- c("ceiling", "bl50", "slope", "sex", "untreated", "past exp.", "cum. BLL")
  } else {
    keep <- setdiff(9:15, k_dropped)
    lc <- c("l.mus[3]", paste0("kappas[", keep, "]"))
    lab <- c("intercept", c("sex", "untreated", "BLL", "past exp.", "cum. BLL",
             "untr. x BLL", "untr. x cum.")[keep - 8])
  }
  cr <- cor(D[, lc]); dimnames(cr) <- list(lab, lab)
  key$lead_correlations <- round(cr, 2)
  d <- data.frame(expand.grid(a = factor(lab, lab), b = factor(lab, rev(lab))), r = as.vector(cr))
  save_plot(ggplot(d, aes(a, b, fill = r)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
    scale_fill_gradient2(low = "#2166AC", high = "#B2182B", limits = c(-1, 1)) +
    labs(x = NULL, y = NULL, fill = "r", caption = "Lead hazard: posterior correlations") + thm +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right"),
    "L3_lead_correlations", w = 7, h = 6)

  ## M4. Repeated exposure: hazard multipliers by number of past exposure years
  n_grid <- 0:15
  hm <- function(kk) sapply(n_grid, function(n) exp(kk * (nexp_sc(n) - nexp_sc(0))))
  d <- rbind(data.frame(x = n_grid, group = "Other causes", t(apply(hm(k(6)), 2, summ))),
             data.frame(x = n_grid, group = "Lead", t(apply(hm(k(12)), 2, summ))))
  names(d)[3:7] <- c("med", "lo95", "hi95", "lo80", "hi80")
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + geom_hline(yintercept = 1, linetype = "dashed") +
    scale_colour_manual(values = pal) + scale_fill_manual(values = pal) + scale_y_log10() +
    labs(x = "Past years above 27 ug/dL", y = "Hazard multiplier\n(relative to no past exposure)") + thm,
    "M4_repeated_exposure")
  key$per_exposure_year <- rbind(other = summ(exp(k(6) / constl$nexp.scale)),
                                 lead  = summ(exp(k(12) / constl$nexp.scale)))

  ## M5. Cumulative lead: hazard multipliers relative to a typical breeding female
  cs_grid <- ref$cum.sc + seq(-2, 2, length.out = 50)
  hc <- function(kk) sapply(cs_grid, function(cs) exp(kk * (cs - ref$cum.sc)))
  # separate chelated / untreated lead curves only when kappas[15] is estimated;
  # otherwise they are identical and one "Lead" curve is drawn
  cum_int <- !lead_curve && !(15 %in% k_dropped)
  d <- rbind(data.frame(x = cum_raw(cs_grid), group = "Other causes", t(apply(hc(k(7)), 2, summ))),
             if (cum_int) rbind(
               data.frame(x = cum_raw(cs_grid), group = "Lead, chelated",  t(apply(hc(k(13)), 2, summ))),
               data.frame(x = cum_raw(cs_grid), group = "Lead, untreated", t(apply(hc(k(13) + k(15)), 2, summ))))
             else data.frame(x = cum_raw(cs_grid), group = "Lead", t(apply(hc(k(13)), 2, summ))))
  names(d)[3:7] <- c("med", "lo95", "hi95", "lo80", "hi80")
  d$group <- factor(d$group, c("Other causes", "Lead", "Lead, chelated", "Lead, untreated"))
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + geom_hline(yintercept = 1, linetype = "dashed") +
    geom_vline(xintercept = cum_raw(ref$cum.sc), linetype = "dotted") +
    scale_x_log10() + scale_y_log10() + scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
    labs(x = "Cumulative blood lead through last year (ug/dL x years)",
         y = "Hazard multiplier\n(relative to a typical breeding female)",
         caption = paste0("Dotted line: typical breeding female.",
                          if (!cum_int) " Chelated and untreated birds share the lead effect in this fit." else "")) + thm,
    "M5_cumulative_lead")

  ## M5b. Cumulative lead and the probability of dying of lead within the year,
  ## chelated vs untreated, at two current BLLs within the data's support
  bll_m5b <- c(50, 150)
  d <- do.call(rbind, lapply(bll_m5b, function(b) do.call(rbind, lapply(names(treat), function(tr)
    sweep_cov(mort, "cum.sc", cs_grid, "p_lead", xval = cum_raw(cs_grid),
              base = modifyList(modifyList(ref, treat[[tr]]), list(bll = b)),
              group = tr, panel = paste("Current BLL", b, "ug/dL"))))))
  d$panel <- factor(d$panel, paste("Current BLL", bll_m5b, "ug/dL"))
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + facet_wrap(~panel) +
    geom_vline(xintercept = cum_raw(ref$cum.sc), linetype = "dotted") +
    scale_x_log10() + scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
    labs(x = "Cumulative blood lead through last year (ug/dL x years)",
         y = "Probability of dying of lead\nwithin the year",
         caption = "No HPAI; other covariates at a typical breeding female. Dotted line: typical breeding female.") +
    thm, "M5b_lead_death_by_cumulative_lead", w = 8.5, h = 4.5)
  key$lead_death_by_cumulative <- d[, c("panel", "group", "x", "med", "lo95", "hi95")]

  ## M5c. Annual survival vs cumulative lead, by current BLL and treatment.
  ## Cumulative lead = sum of annual peak BLLs through last year (as in the
  ## model; unmonitored years filled with the median observed BLL). Rug:
  ## observed cumulative lead of bird-years alive at the start of the year.
  alive_bt <- !is.na(datl$y) & datl$y %in% 1:2
  cum_rug <- data.frame(x = cum_obs[alive_bt & !is.na(cum_obs) & cum_obs > 0])
  cq <- quantile(cum_rug$x, c(0.01, 0.99))
  cum_x <- exp(seq(log(cq[1] + 1), log(cq[2] + 1), length.out = 50)) - 1
  cum_s <- (log(1 + cum_x) - constl$cum.center) / constl$cum.scale
  bll_m5c <- c(10, 50, 150)
  pan <- function(b) if (b < 27) paste0("Current BLL ", b, " ug/dL (not exposed)") else paste("Current BLL", b, "ug/dL")
  d <- do.call(rbind, lapply(bll_m5c, function(b) do.call(rbind, lapply(names(treat), function(tr) {
    if (tr == "Chelated" && b < 27) return(NULL)               # chelation only above the threshold
    sweep_cov(mort, "cum.sc", cum_s, "survival", xval = cum_x,
              base = modifyList(modifyList(ref, treat[[tr]]), list(bll = b)),
              group = tr, panel = pan(b))
  }))))
  d$panel <- factor(d$panel, sapply(bll_m5c, pan))
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + facet_wrap(~panel) +
    geom_rug(data = cum_rug[sample(nrow(cum_rug), min(2000, nrow(cum_rug))), , drop = FALSE],
             aes(x = x), inherit.aes = FALSE, sides = "b", alpha = 0.15) +
    geom_vline(xintercept = cum_raw(ref$cum.sc), linetype = "dotted") +
    scale_x_log10() + scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
    labs(x = "Cumulative blood lead through last year (ug/dL x years)", y = "Annual survival",
         caption = paste0("No HPAI; other covariates at a typical breeding female. Dotted line: typical breeding female.\n",
                          "Rug: observed bird-years; curves span their 1st-99th percentiles.")) +
    thm, "M5c_survival_by_cumulative_lead", w = 10, h = 4.5)
  key$curve_cum_survival <- d      # for the comparison across fits

  ## M6. Annual survival by age and sex (unexposed, no HPAI)
  ages <- seq(max(1, age_rng[1]), age_rng[2])
  d <- do.call(rbind, lapply(c(Female = FEMALE, Male = 1 - FEMALE), function(sx)
    sweep_cov(mort, "age", ages, "survival", base = modifyList(ref, list(sex = sx)),
              group = c("Female", "Male")[1 + (sx != FEMALE)])))
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + scale_colour_manual(values = pal) +
    scale_fill_manual(values = pal) +
    labs(x = "Age (years)", y = "Annual survival", caption = "Unexposed bird (10 ug/dL), no HPAI.") + thm,
    "M6_survival_by_age_sex")

  ## M7. Free-flying time: HPAI death risk in an outbreak year and other-cause mortality
  pf <- seq(0, 1, length.out = 41)
  ffd_vals <- ffd_rng[1] + pf * diff(ffd_rng)
  d <- sweep_cov(mort, "ffd", ffd_vals, c("p_hpai", "p_other"),
                 base = modifyList(ref, list(hpai = 1)), xval = pf)
  d$group <- c(p_hpai = "HPAI", p_other = "Other causes")[d$quantity]
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + scale_colour_manual(values = pal) +
    scale_fill_manual(values = pal) +
    labs(x = "Proportion of the year free-flying", y = "Probability of dying within the year",
         caption = "HPAI outbreak year; unexposed to lead. Captivity shortens exposure to HPAI.") + thm,
    "M7_free_flying_time")

  ## M8. HPAI toll in an outbreak year (typical free-flying female)
  h <- mort(modifyList(ref, list(hpai = 1)))
  hp <- rbind("P(HPAI exposure)" = summ(h$p_hpai_exposed),
              "P(death | exposure)" = summ(1 - exp(-exp(g("l.mus[2]")))),
              "P(HPAI death)" = summ(h$p_hpai))
  d <- data.frame(quantity = factor(rownames(hp), rownames(hp)), hp)
  names(d)[2:6] <- c("med", "lo95", "hi95", "lo80", "hi80")
  save_plot(ggplot(d, aes(x = quantity, y = med)) +
    geom_linerange(aes(ymin = lo95, ymax = hi95)) + geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.5) +
    geom_point(size = 2.5) + coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = "Probability in an outbreak year",
         caption = "P(death | exposure) treats the HPAI hazard alone; components are weakly identified, their product is not.") +
    thm, "M8_HPAI_outbreak", w = 6)
  key$hpai <- hp

  ## M9. Year effects on the other-cause and lead hazards
  yrs <- seq_len(nyr - 1)
  ye <- function(r) t(sapply(yrs, function(t) summ(exp(D[, paste0("eps[", r, ", ", t, "]")]))))
  d <- rbind(data.frame(x = yr_lab[yrs], group = "Other causes", ye(1)),
             data.frame(x = yr_lab[yrs], group = "Lead", ye(2)))
  names(d)[3:7] <- c("med", "lo95", "hi95", "lo80", "hi80")
  save_plot(ggplot(d, aes(x = x, y = med, colour = group)) + geom_hline(yintercept = 1, linetype = "dashed") +
    geom_linerange(aes(ymin = lo95, ymax = hi95)) + geom_point() + facet_wrap(~group, ncol = 1) +
    scale_colour_manual(values = pal) + scale_y_log10() +
    labs(x = "Year", y = "Hazard multiplier (year effect)") + thm + theme(legend.position = "none"),
    "M9_year_effects", h = 6)

  #############################################################################
  # 7. REPRODUCTION
  #############################################################################
  rq <- c(attempt = "Attempt", nest_success = "Nest success (egg to fledging)",
          fledglings_per_female = "Fledglings per female")

  ## R1. Reproduction vs current BLL, chelated during nesting or not
  d <- do.call(rbind, lapply(names(treat), function(tr)
    sweep_cov(repro, "bll", bll_grid, names(rq), base = modifyList(ref, treat[[tr]]), group = tr)))
  d <- treated_only_above(d)
  d$quantity <- factor(rq[d$quantity], rq)
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + geom_vline(xintercept = 27, linetype = "dashed") +
    facet_wrap(~quantity, scales = "free_y") + beyond_support + scale_x_log10(breaks = c(1, 10, 100, 1000)) +
    scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
    labs(x = "Current blood lead (ug/dL)", y = "Probability per breeding season",
         caption = "Previous season: nonbreeder. Chelated = chelated during the nesting season.") + thm,
    "R1_reproduction_by_BLL", w = 9)

  ## R2. Attempt probability by last season's state (the rearing cycle)
  st_lab <- c("Nonbreeder", "Failed nest", "Fledged, young died", "Rearing young", "Post-rearing")
  d <- do.call(rbind, lapply(1:5, function(s) {
    v <- summ(repro(modifyList(ref, list(prev = s)))$attempt)
    data.frame(state = factor(st_lab[s], st_lab), med = v[1], lo95 = v[2], hi95 = v[3], lo80 = v[4], hi80 = v[5])
  }))
  save_plot(ggplot(d, aes(x = state, y = med)) +
    geom_linerange(aes(ymin = lo95, ymax = hi95)) + geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.5) +
    geom_point(size = 2.5) + coord_cartesian(ylim = c(0, 1)) +
    labs(x = "State last season", y = "Probability of a nesting attempt") + thm, "R2_attempt_by_state")

  ## R3. Reproduction by age
  d <- sweep_cov(repro, "age", seq(max(min_breed_age, breed_rng[1]), breed_rng[2]),
                 c("attempt", "fledglings_per_female"))
  d$quantity <- factor(rq[d$quantity], rq)
  save_plot(ggplot(d, aes(x = x)) + ribbons() + facet_wrap(~quantity, scales = "free_y") +
    labs(x = "Female age (years)", y = "Probability per breeding season") + thm, "R3_reproduction_by_age")

  ## R4. Experience and hatch origin
  grid4 <- expand.grid(bb = 0:1, wc = 0:1)
  d <- do.call(rbind, lapply(seq_len(nrow(grid4)), function(i) {
    r <- repro(modifyList(ref, as.list(grid4[i, ])))
    do.call(rbind, lapply(c("attempt", "nest_success"), function(w) {
      v <- summ(r[[w]])
      data.frame(experience = c("First-time breeder", "Bred before")[grid4$bb[i] + 1],
                 origin = paste0("wc = ", grid4$wc[i]), quantity = rq[w],
                 med = v[1], lo95 = v[2], hi95 = v[3], lo80 = v[4], hi80 = v[5])
    }))
  }))
  save_plot(ggplot(d, aes(x = experience, y = med, colour = origin)) +
    geom_linerange(aes(ymin = lo95, ymax = hi95), position = position_dodge(0.4)) +
    geom_point(size = 2.5, position = position_dodge(0.4)) + facet_wrap(~quantity, scales = "free_y") +
    labs(x = NULL, y = "Probability", caption = "wc: hatch origin as coded in constl$wc.") + thm,
    "R4_experience_origin")

  #############################################################################
  # 8. COMBINED: DEMOGRAPHIC COST OF LEAD
  # Survival and fledglings per female relative to an untreated female at
  # background BLL (bll_bg). Untreated: lead at the given level, no treatment.
  # Chelated: lead at the given level (>= 27 ug/dL), treated and held.
  #############################################################################
  b0 <- modifyList(modifyList(ref, treat$Untreated), list(bll = bll_bg))
  s0 <- mort(b0)$survival; f0 <- repro(b0)$fledglings_per_female
  rel <- function(tr) {
    lo <- if (tr == "Chelated") 27 else bll_bg
    do.call(rbind, lapply(bll_grid[bll_grid >= lo], function(b) {
      x <- modifyList(modifyList(ref, treat[[tr]]), list(bll = b))
      rbind(data.frame(x = b, group = "Annual survival", t(summ(mort(x)$survival / s0))),
            data.frame(x = b, group = "Fledglings per female", t(summ(repro(x)$fledglings_per_female / f0))))
    }))
  }
  d <- do.call(rbind, lapply(names(treat), function(tr) cbind(rel(tr), treatment = tr)))
  names(d)[3:7] <- c("med", "lo95", "hi95", "lo80", "hi80")
  d$treatment <- factor(d$treatment, names(treat))
  save_plot(ggplot(d, aes(x = x)) + ribbons("group") + geom_hline(yintercept = 1, linetype = "dashed") +
    geom_vline(xintercept = 27, linetype = "dashed") + facet_wrap(~treatment) +
    beyond_support + scale_x_log10(breaks = bll_breaks[bll_breaks >= bll_bg]) +
    scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
    labs(x = "Current blood lead (ug/dL)",
         y = paste0("Relative to an untreated female\nat ", bll_bg, " ug/dL")) + thm,
    "C1_demographic_cost_of_lead", w = 8)

  #############################################################################
  # 9. KEY NUMBERS AND OUTPUT
  #############################################################################
  lv <- c(bll_bg, 10, 27, 50, 100, 200, 500)
  key$by_bll <- do.call(rbind, lapply(names(treat), function(tr) do.call(rbind, lapply(lv, function(b) {
    x <- modifyList(modifyList(ref, treat[[tr]]), list(bll = b))
    data.frame(treatment = tr, bll = b,
               survival = t(summ(mort(x)$survival)),
               p_lead_death = t(summ(mort(x)$p_lead)),
               fledglings_per_female = t(summ(repro(x)$fledglings_per_female)))
  }))))

  # one CSV per table: med, 95% (lo95-hi95) and 80% (lo80-hi80) intervals
  for (nm in names(key)) {
    x <- as.data.frame(key[[nm]])
    if (!is.null(rownames(key[[nm]])) && is.matrix(key[[nm]])) x <- data.frame(item = rownames(key[[nm]]), x)
    write.csv(x, file.path(out_dir, paste0("covariate-effects-", nm, "-", run_tag, ".csv")), row.names = FALSE)
  }

  pdf(file.path(out_dir, paste0("covariate-effects-", run_tag, ".pdf")), width = 9, height = 5.5)
  for (p in plots) print(p)
  dev.off()
  cat("Wrote", length(plots), "figures to", fig_dir, "and the PDF/CSV to", out_dir, "\n")

  key[c("curve_survival", "curve_cause", "curve_chel_hr", "curve_cum_survival")]
  })
}

#############################################################################
# 10. COMPARISON OF FITS (figs/compare)
#############################################################################
cmp_dir <- file.path(fig_root, "compare")
dir.create(cmp_dir, showWarnings = FALSE, recursive = TRUE)
getc <- function(tab) do.call(rbind, lapply(names(curves), function(l) {
  d <- curves[[l]][[tab]]; if (is.null(d)) return(NULL); d$fit <- l; d }))
surv  <- getc("curve_survival")
cause <- getc("curve_cause")
hr    <- getc("curve_chel_hr")
cums  <- getc("curve_cum_survival")
labels <- names(curves)

fit_pal <- setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")[seq_along(labels)], labels)
beyond <- annotate("rect", xmin = bll_support, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey50", alpha = 0.12)
thm <- theme_bw(base_size = 13) + theme(legend.position = "bottom")
bands <- list(geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = fit), alpha = 0.15, colour = NA),
              geom_line(aes(y = med, colour = fit), linewidth = 0.9),
              scale_colour_manual(values = fit_pal, name = "Fit"),
              scale_fill_manual(values = fit_pal, name = "Fit"))
xax <- scale_x_log10(breaks = c(1, 3, 10, 27, 100, 300, 1000))
plots <- list()

## 1. Annual survival vs BLL, by treatment (no HPAI)
d <- surv[surv$hpai == "No HPAI", ]
d$group <- factor(d$group, c("Untreated", "Chelated"))
plots$survival <- ggplot(d, aes(x = x)) + beyond + bands + facet_wrap(~group) + xax +
  geom_vline(xintercept = 27, linetype = "dashed") + coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Current blood lead (ug/dL)", y = "Annual survival",
       caption = "No HPAI; typical breeding female. 95% intervals.") + thm

## 2. Probability of dying of lead vs BLL, by treatment (no HPAI)
d <- cause[cause$quantity == "p_lead", ]
d$treatment <- factor(d$treatment, c("Untreated", "Chelated"))
plots$lead_death <- ggplot(d, aes(x = x)) + beyond + bands + facet_wrap(~treatment) + xax +
  geom_vline(xintercept = 27, linetype = "dashed") +
  labs(x = "Current blood lead (ug/dL)", y = "Probability of dying of lead\nwithin the year",
       caption = "No HPAI; typical breeding female. 95% intervals.") + thm

## 3. Same, chelated and untreated together for each fit
d$fit <- factor(d$fit, labels)
plots$lead_death_by_fit <- ggplot(d, aes(x = x, colour = treatment, fill = treatment)) + beyond +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), alpha = 0.15, colour = NA) +
  geom_line(aes(y = med), linewidth = 0.9) + facet_wrap(~fit) + xax +
  scale_colour_manual(values = c(Untreated = "#D55E00", Chelated = "#0072B2"), name = NULL) +
  scale_fill_manual(values = c(Untreated = "#D55E00", Chelated = "#0072B2"), name = NULL) +
  geom_vline(xintercept = 27, linetype = "dashed") +
  labs(x = "Current blood lead (ug/dL)", y = "Probability of dying of lead\nwithin the year") + thm

## 4. Chelation hazard ratio (lead), chelated / untreated
plots$chelation_hr <- ggplot(hr, aes(x = x)) + beyond + bands + xax + scale_y_log10() +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(x = "Current blood lead (ug/dL)", y = "Lead hazard ratio,\nchelated / untreated",
       caption = "Below 1: chelation lowers the lead hazard. 95% intervals.") + thm

## 5. Annual survival vs cumulative lead, by current BLL (rows: treatment)
if (!is.null(cums)) {
  cums$panel <- factor(cums$panel, unique(cums$panel))
  cums$group <- factor(cums$group, c("Untreated", "Chelated"))
  plots$survival_by_cumulative <- ggplot(cums, aes(x = x)) + bands +
    facet_grid(group ~ panel) + scale_x_log10() +
    labs(x = "Cumulative blood lead through last year (ug/dL x years)", y = "Annual survival",
         caption = "No HPAI; typical breeding female. 95% intervals.") + thm
}

for (nm in names(plots))
  ggsave(file.path(cmp_dir, paste0(nm, ".png")), plots[[nm]],
         width = if (nm %in% c("lead_death_by_fit", "survival_by_cumulative")) 10 else 8,
         height = if (nm == "survival_by_cumulative") 6 else 4.5, dpi = 300)
pdf(file.path(out_dir, paste0("compare-fits-", format(Sys.Date()), ".pdf")), width = 10, height = 5)
for (p in plots) print(p)
invisible(dev.off())
cat("Wrote", length(plots), "comparison figures to", cmp_dir, "\n")
