#############################################################################
# Postprocessing: covariate effects for each fit, then a comparison of fits
#
# For each fit listed in `fits`: management-oriented plots of how blood lead
# (BLL), chelation, cumulative lead, age, free-flying time and HPAI affect
# survival, cause of death and reproduction. Every curve is computed from
# joint posterior draws, with covariates not on the x-axis held at a
# reference female (a typical breeding female: unexposed, untreated, no
# HPAI, average year). Lines: posterior median; ribbons: 95% CrIs (80% in the CSVs).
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
  main = "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-2026-12-10.rdata"
)
fig_root <- "figs"
out_dir  <- "outputs/postprocess"
n_keep   <- 2000         # posterior draws used per fit (thinned evenly)
FEMALE   <- 0            # sex code for females in datl$sex
bll_bg   <- 5            # background BLL (ug/dL): reference female in C1, start of the BLL axis
min_breed_age <- 5       # youngest breeding age: reproduction-by-age plots start here
bll_support <- 200       # BLL plots: shade above this
pd_plot  <- 0.90         # plot an effect only if its probability of direction >= this
# (pd >= 0.975 is called significant in the text)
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
    has_slag   <- "r.b.s.bllag" %in% cn                       # nest survival on last year's BLL (SBLLAG)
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
              "r.b.chel.E", "r.b.chel.N", "r.b.par", "r.b.d.bb", if (has_slag) "r.b.s.bllag")
    # reproduction year effects (REPS: eps[5, t]; older fits: r.eps[t]), if monitored
    r_yr_cols <- paste0("eps[5, ", seq_len(nyr), "]")
    if (!all(r_yr_cols %in% cn)) r_yr_cols <- paste0("r.eps[", seq_len(nyr), "]")
    if (!all(r_yr_cols %in% cn)) r_yr_cols <- character(0)
    need <- c(need, r_yr_cols)
    miss <- setdiff(need, cn)
    if (length(miss)) stop("Not monitored: ", paste(miss, collapse = ", "))
    D <- do.call(rbind, lapply(fit$post, function(x) as.matrix(x$samples[, need, drop = FALSE])))
    keep_rows <- round(seq(1, nrow(D), length.out = min(n_keep, nrow(D))))
    D <- D[keep_rows, ]
    # BLL submodel parameters (same draws): covariate effects and field calibration
    bl_need <- intersect(c("mu.blood.lead", grep("^deltas\\[", cn, value = TRUE),
                           "log.bias", "beta.f", "gamma.f", "d.one",
                           "sd.tot", "sd.ind", "sd.marg"), cn)
    DB <- do.call(rbind, lapply(fit$post, function(x) as.matrix(x$samples[, bl_need, drop = FALSE])))[keep_rows, , drop = FALSE]
    # latent peak BLL (exp(mu.bl)) of every bird-year in the study, first year to
    # the last year detected alive (same draws), for figures B2 and B6
    alive_y <- !is.na(datl$y) & datl$y %in% 1:2
    alive_y[cbind(seq_len(constl$nind), constl$first)] <- TRUE
    by_idx <- which(alive_y & col(datl$y) >= constl$first[row(datl$y)], arr.ind = TRUE)
    mubl_cols <- paste0("mu.bl[", by_idx[, 1], ", ", by_idx[, 2], "]")
    ok_cols <- mubl_cols %in% cn
    MB <- NULL
    if (any(ok_cols)) {
      by_idx <- by_idx[ok_cols, , drop = FALSE]; mubl_cols <- mubl_cols[ok_cols]
      MB <- exp(do.call(rbind, lapply(fit$post, function(x)
        as.matrix(x$samples[, mubl_cols, drop = FALSE])))[keep_rows, , drop = FALSE])
    }
    # put all reproduction intercepts on the logit scale, named r.a.*
    to_logit <- function(cols, a_names) {
      for (k in seq_along(cols)) if (cols[k] != a_names[k]) {
        D[, cols[k]] <<- qlogis(D[, cols[k]]); colnames(D)[colnames(D) == cols[k]] <<- a_names[k]
      }
    }
    to_logit(psi_cols, paste0("r.a.psi[", 1:5, "]"))
    to_logit(int_cols, c("r.a.sE", "r.a.sN", "r.a.dE", "r.a.dN", "r.a.dep"))
    # kappas[14], [15] in the lead hazard? Read from the saved model code
    # (commented-out terms are not in it); the flag only if the code is missing
    code_txt <- if (!is.null(fit$run.deets$model.code)) deparse(fit$run.deets$model.code) else character(0)
    int_used <- if (length(code_txt)) any(grepl("kappas\\[14\\]\\s*\\*|\\*\\s*kappas\\[14\\]", code_txt)) else
      !isTRUE(constl$lead.int.dropped == 1)
    rm(fit); invisible(gc())
    # Coefficients not in the fitted model (prior-only draws) are set to 0: any
    # kappas[j] or reproduction slope r.b.* the saved model code does not
    # multiply by something (e.g. kappas[1], [5], [6], [12])
    used_in <- function(term) {
      e <- gsub("([.\\[\\]])", "\\\\\\1", term, perl = TRUE)
      any(grepl(paste0(e, "\\s*\\*|\\*\\s*", e), code_txt, perl = TRUE))
    }
    k_dropped <- c(if (!int_used || lead_curve) c(14, 15),
                   if (length(code_txt)) setdiff(which(!vapply(1:16, function(j)
                     used_in(paste0("kappas[", j, "]")), TRUE)), c(14, 15)))
    rb_dropped <- if (length(code_txt))
      Filter(function(nm) !used_in(nm), grep("^r\\.b\\.", colnames(D), value = TRUE)) else character(0)
    g <- function(nm) if (nm %in% rb_dropped) rep(0, nrow(D)) else D[, nm]
    cat("Set to 0 (not in the fitted model):",
        paste(c(paste0("kappas[", sort(k_dropped), "]"), rb_dropped), collapse = ", "), "\n")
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
    # reproduction ages are constl$agec too (age + 1): convert to years
    fr <- coef(lm(constl$r.age.sc ~ I(repro.meta$age - 1)))
    r_age_sc <- function(age) fr[1] + fr[2] * age
    age_rng   <- range(constl$agec - 1, na.rm = TRUE)      # ages observed (mortality)
    breed_rng <- range(repro.meta$age - 1, na.rm = TRUE)   # ages observed (reproduction)
    
    # free-flying time: ffd runs from full captivity (min) to fully free (max)
    ffd_rng  <- range(constl$ffd, na.rm = TRUE)
    # Reference free-flying time: median of untreated bird-years of birds alive
    # in the wild in the last 5 data years (as in pva.R). All bird-years would
    # include captive and pre-release years with almost no free-flying time.
    # Chelated and untreated birds get the SAME value, so treatment contrasts
    # show chelation alone (HPAI exposure depends on ffd, kappas[16]; earlier
    # versions gave chelated birds more free-flying time, and so more HPAI risk).
    ffd_years <- 5
    yr_ok_ <- col(datl$y) > ncol(datl$y) - ffd_years & col(datl$y) >= constl$first[row(datl$y)]
    wild_  <- yr_ok_ & !is.na(datl$y) & datl$y %in% 1:4 & is.finite(constl$ffd) & constl$chel %in% 0
    ffd_free <- if (sum(wild_) >= 20) median(constl$ffd[wild_]) else median(constl$ffd[constl$chel %in% 0], na.rm = TRUE)
    ffd_chel <- ffd_free
    cat("Reference free-flying time (scaled), recent wild untreated bird-years:", round(ffd_free, 2),
        "(used for chelated and untreated birds)\n")
    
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
    # reference age: median age (years) of females in the nesting records
    # (one row per female-season; 8 years in the final data). A fixed 15 was
    # older than most breeding females.
    ref_age <- median(repro.meta$age - 1, na.rm = TRUE)
    cat("Reference female: age ", ref_age, " (median breeding age), ",
        c("wild", "captive")[round(mean(constl$r.wc)) + 1], "-hatched\n", sep = "")
    ref <- list(sex = FEMALE, age = ref_age, wc = round(mean(constl$r.wc)), bll = 10,
                chel = 0, ffd = ffd_free, cum.sc = ref_cum_sc, nexp.sc = 0,
                z = 0, hpai = 0, eps1 = 0, eps2 = 0,
                bll_prev = NA,       # last year's BLL (SBLLAG fits); NA = same as this year's
                prev = 1, bb = 1, chel_nest = 0, parnest = 0, reps = 0)
    
    #############################################################################
    # 4. PREDICTION FUNCTIONS (vectors over posterior draws)
    #############################################################################
    # log of the logistic lead dose-response curve (lcurve fits), per draw
    lcurve <- function(bll) -log1p(exp(-g("lead.slope") * (soft_cap(log(bll)) - g("log.bl50"))))
    # lead-hazard ratio, chelated / untreated, per draw (the same at every BLL for lcurve fits)
    chel_hr <- function(b) if (lead_curve) exp(-k(10)) else exp(-(k(10) + k(14) * bl_sc(b) + k(15) * ref$cum.sc))
    
    # Annual survival and cause-specific mortality probabilities (calc_px)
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
      blp <- if (is.null(x$bll_prev) || is.na(x$bll_prev)) x$bll else x$bll_prev
      lag <- if (has_slag) g("r.b.s.bllag") * (bl_sc(blp) - constl$r.bllag.ref) else 0
      s_cov <- g("r.b.par") * x$parnest + g("r.b.s.bl") * blc + lag +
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
    # Probability of direction of a coefficient (from the draws), and whether
    # it is plotted (pd >= pd_plot). Coefficients not in the fit count as 0.
    pdir <- function(nm) {
      # coefficients not in the fitted model's code (monitored or not) count as 0
      if (grepl("^kappas\\[", nm) && as.integer(gsub("\\D", "", nm)) %in% k_dropped) return(0)
      if (nm %in% rb_dropped) return(0)
      if (grepl("^deltas\\[", nm) && length(code_txt) && !used_in(nm)) return(0)
      v <- if (nm %in% colnames(D)) D[, nm] else if (nm %in% colnames(DB)) DB[, nm] else return(0)
      if (all(v == 0)) return(0)
      max(mean(v > 0), mean(v < 0))
    }
    shown <- function(...) any(vapply(c(...), pdir, 0) >= pd_plot)
    # whole figures that show one effect: left out if no effect reaches pd_plot
    fig_gate <- list(M5b_lead_death_by_cumulative_lead = "kappas[13]",
                     M5c_survival_by_cumulative_lead   = "kappas[13]",
                     M7_free_flying_time               = "kappas[16]",
                     B3_bll_by_year                    = c("deltas[6]", "deltas[7]"),
                     B4_bll_by_free_flying_time        = "deltas[8]")
    gate_tab <- data.frame(parameter = unique(c(unlist(fig_gate), "kappas[2]", "kappas[10]", "deltas[9]",
                                                "r.b.psi.bl", "r.b.psi.bb", "r.b.psi.wc", "r.b.s.bb", "r.b.s.wc")))
    gate_tab$pd <- round(vapply(gate_tab$parameter, pdir, 0), 3)
    gate_tab$plotted <- gate_tab$pd >= pd_plot
    cat("Effects plotted only if pd >=", pd_plot, ":\n"); print(gate_tab, row.names = FALSE)
    save_plot <- function(p, name, w = 7, h = 4.5) {
      if (!is.null(fig_gate[[name]]) && !shown(fig_gate[[name]])) {
        cat(name, "not drawn: pd <", pd_plot, "for", paste(fig_gate[[name]], collapse = ", "), "\n")
        return(invisible(NULL))
      }
      plots[[name]] <<- p
      ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
      invisible(p)
    }
    # 95% ribbon plus median line. 80% ribbons are commented out (figures were
    # too busy); the 80% intervals are still in the CSV tables.
    ribbons <- function(group = NULL) {
      if (is.null(group))
        list(geom_ribbon(aes(ymin = lo95, ymax = hi95), alpha = 0.25),
             # geom_ribbon(aes(ymin = lo80, ymax = hi80), alpha = 0.25),
             geom_line(aes(y = med), linewidth = 0.8))
      else
        list(geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = .data[[group]]), alpha = 0.25),
             # geom_ribbon(aes(ymin = lo80, ymax = hi80, fill = .data[[group]]), alpha = 0.25),
             geom_line(aes(y = med, colour = .data[[group]]), linewidth = 0.8))
    }
    thm <- theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.title = element_blank())
    pal <- c(Untreated = "#D55E00", Chelated = "#0072B2", Female = "#332288", Male = "#44AA99",          # Paul Tol, colour-blind safe
             "Other causes" = "#7F7F7F", Lead = "#D55E00", HPAI = "#E69F00",
             "Lead, untreated" = "#D55E00", "Lead, chelated" = "#0072B2",
             "Annual survival" = "#1F3A5F", "Fledglings per female" = "#009E73",
             "Wild-hatched" = "#117733", "Captive-hatched" = "#AA4499")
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
    
    # Survival rugs: bird-years with a BLL measured that year and a known fate,
    # coloured by treatment that year. Top = survived the year (seen alive in
    # a later year); bottom = died that year (carcass recovered, any cause).
    # Bird-years with unknown fate are left out.
    yy_ <- datl$y; nt_r <- min(ncol(constl$chel), nyr - 1)
    hp_on <- if (is.null(constl$hpai.on)) rep(0, nyr) else constl$hpai.on
    fate_rug <- do.call(rbind, lapply(seq_len(nt_r), function(t) {
      later_alive <- if (t + 1 <= nyr) apply(matrix(yy_[, (t + 1):nyr] %in% 1:2, nrow(yy_)), 1, any) else FALSE
      data.frame(bll = obs_bll[, t], chel = constl$chel[, t],
                 alive = yy_[, t] %in% 1:2, died = yy_[, t + 1] %in% 5:12, survived = later_alive,
                 hpai = c("No HPAI", "HPAI outbreak year")[1 + (hp_on[t] %in% 1)])
    }))
    fate_rug <- fate_rug[fate_rug$alive & !is.na(fate_rug$bll) & !is.na(fate_rug$chel) &
                           (fate_rug$died | fate_rug$survived), ]
    fate_rug$group <- factor(ifelse(fate_rug$chel == 1, "Chelated", "Untreated"), c("Untreated", "Chelated"))
    surv_rugs <- function(dat = fate_rug) list(
      geom_rug(data = dat[!dat$died, ], aes(x = bll, colour = group), inherit.aes = FALSE,
               sides = "t", alpha = 0.35),
      geom_rug(data = dat[dat$died, ], aes(x = bll, colour = group), inherit.aes = FALSE,
               sides = "b", alpha = 0.8, linewidth = 0.7))
    rug_note <- paste("Rugs: bird-years with a BLL measured that year, coloured by treatment;",
                      "top = survived the year, bottom = died (any cause).")
    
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
    
    # Does current BLL act on mortality beyond the exposure step? Only if the
    # lead hazard has a BLL slope (kappas[11]) or a BLL curve. If not, curves
    # against current BLL are flat apart from the step at 27 ug/dL, so the
    # mortality figures show exposure classes instead (points and intervals):
    # unexposed (evaluated at 10 ug/dL) and lead-exposed (50 ug/dL), untreated
    # and chelated (chelated only when exposed).
    bll_cont <- lead_curve || !(11 %in% k_dropped)
    cls3 <- data.frame(cls = c("Unexposed", "Exposed", "Exposed"), tr = c("Untreated", "Untreated", "Chelated"),
                       bll = c(10, 50, 50))
    cls3$label <- c("Not lead\nexposed", "Lead exposed,\nuntreated", "Lead exposed,\nchelated")
    by_class <- function(f, what, base = ref) do.call(rbind, lapply(seq_len(nrow(cls3)), function(j) {
      x <- modifyList(modifyList(base, treat[[cls3$tr[j]]]), list(bll = cls3$bll[j])); res <- f(x)
      do.call(rbind, lapply(what, function(w) { s_ <- summ(res[[w]])
      data.frame(label = cls3$label[j], quantity = w, med = s_[1], lo95 = s_[2], hi95 = s_[3],
                 lo80 = s_[4], hi80 = s_[5], row.names = NULL) }))
    }))
    class_note <- paste0("Not lead exposed: current BLL < 27 \u03bcg/dL; lead exposed: \u2265 27 (chelation is given only above it).\n",
                         "Typical breeding female; posterior median and 95% interval.")
    
    ## M1. Annual survival vs current BLL, by treatment, with and without HPAI
    d <- do.call(rbind, lapply(names(treat), function(tr) do.call(rbind, lapply(0:1, function(h)
      sweep_cov(mort, "bll", bll_grid, "survival", base = modifyList(ref, c(treat[[tr]], hpai = h)),
                group = tr, hpai = c("No HPAI", "HPAI outbreak year")[h + 1])))))
    d$hpai <- factor(d$hpai, c("No HPAI", "HPAI outbreak year"))
    d <- treated_only_above(d)
    d$group <- factor(d$group, c("Untreated", "Chelated"))
    fr1 <- fate_rug; fr1$hpai <- factor(fr1$hpai, levels(d$hpai))
    if (!bll_cont) {                 # survival by exposure class (current BLL acts only through exposure)
      dc <- do.call(rbind, lapply(0:1, function(h)
        cbind(by_class(mort, "survival", base = modifyList(ref, list(hpai = h))),
              hpai = c("No HPAI", "HPAI outbreak year")[h + 1])))
      dc$hpai <- factor(dc$hpai, c("No HPAI", "HPAI outbreak year"))
      dc$label <- factor(dc$label, cls3$label)
      key$survival_by_exposure <- dc
      key$cause_by_exposure <- by_class(mort, c("p_lead", "p_other"))    # no HPAI; for the fit comparison
      save_plot(ggplot(dc, aes(x = label, y = med)) +
                  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.7) +
                  geom_point(size = 3) + facet_wrap(~hpai) + coord_cartesian(ylim = c(0, 1)) +
                  labs(x = NULL, y = "Annual survival", caption = class_note) + thm,
                "M1_survival_by_exposure", w = 8, h = 4.8)
    } else
      save_plot(ggplot(d, aes(x = x)) + ribbons("group") + surv_rugs(fr1) +
                  geom_vline(xintercept = 27, linetype = "dashed") + facet_wrap(~hpai) +
                  beyond_support + scale_x_log10(breaks = bll_breaks) + scale_colour_manual(values = pal) +
                  scale_fill_manual(values = pal) + coord_cartesian(ylim = c(0, 1)) +
                  labs(x = "Current blood lead (\u03bcg/dL)", y = "Annual survival", caption = rug_note) + thm,
                "M1_survival_by_BLL", w = 8.5)
    key$curve_survival <- d          # for the comparison across fits
    
    ## M2. Annual lead mortality of exposed birds (BLL >= 27 ug/dL), untreated
    ## vs chelated (no HPAI). Lead mortality depends on current BLL only through
    ## exposure, and is ~0 for unexposed birds, so only exposed birds are shown,
    ## evaluated at a representative exposed BLL (50 ug/dL).
    # full BLL sweep kept for the table and the comparison across fits
    d <- do.call(rbind, lapply(names(treat), function(tr)
      sweep_cov(mort, "bll", bll_grid, c("p_lead", "p_other"),
                base = modifyList(ref, treat[[tr]]), treatment = tr)))
    d$group <- c(p_lead = "Lead", p_other = "Other causes")[d$quantity]
    d <- treated_only_above(d, "treatment")
    d$treatment <- factor(d$treatment, names(treat))
    key$curve_cause <- d             # for the comparison across fits
    bll_exp <- 50                    # representative BLL of an exposed bird
    dp <- do.call(rbind, lapply(names(treat), function(tr)
      sweep_cov(mort, "bll", bll_exp, "p_lead", base = modifyList(ref, treat[[tr]]), treatment = tr)))
    dp$treatment <- factor(dp$treatment, names(treat))
    key$lead_mortality_exposed <- dp
    save_plot(ggplot(dp, aes(x = treatment, y = med)) +
                geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.7, colour = "black") +
                geom_point(size = 3.2, colour = "black") +
                expand_limits(y = 0) +
                labs(x = NULL, y = "Annual lead mortality probability",
                     caption = paste0("Lead exposed birds (BLL \u2265 27 \u03bcg/dL);\n",
                                      "typical breeding female, no HPAI.\n",
                                      "Posterior median and 95% interval.")) + thm,
              "M2_lead_mortality_exposed", w = 4.5, h = 4.5)
    
    ## M3. Chelation: chelated vs untreated birds at the same current BLL
    ## (27 ug/dL and above), as annual survival and mortality probability of
    ## lead. The lead-hazard ratio itself is kept in the CSV (chel_hr).
    # skipped when current BLL acts only through exposure (flat; M1 and M2
    # show the chelated-untreated comparison for exposed birds)
    if (bll_cont) {
      bl_hr <- exp(seq(log(27), log(1000), length.out = 60))
      d <- do.call(rbind, lapply(names(treat), function(tr)
        sweep_cov(mort, "bll", bl_hr, c("survival", "p_lead"),
                  base = modifyList(ref, treat[[tr]]), group = tr)))
      d$panel <- factor(c(survival = "Annual survival", p_lead = "Lead mortality probability")[d$quantity],
                        c("Annual survival", "Lead mortality probability"))
      d$group <- factor(d$group, names(treat))
      fr3 <- fate_rug[fate_rug$bll >= 27, ]
      fr3$panel <- factor("Annual survival", levels(d$panel))
      save_plot(ggplot(d, aes(x = x)) + ribbons("group") + surv_rugs(fr3) +
                  facet_wrap(~panel, scales = "free_y") + expand_limits(y = 0) +
                  beyond_support + scale_x_log10(breaks = bll_breaks[bll_breaks >= 27]) +
                  scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
                  labs(x = "Current blood lead (\u03bcg/dL)", y = "Probability within the year",
                       caption = paste0("Birds above the treatment threshold, chelated or not; no HPAI; typical breeding female.\n",
                                        rug_note)) +
                  thm, "M3_chelation_vs_untreated", w = 8.5)
    } else cat("M3 skipped: current BLL acts on mortality only through exposure (see M1, M2)\n")
    key$chel_hr <- data.frame(bll = c(27, 50, 100, 200, 500),     # lead-hazard ratio, chelated / untreated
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
    # skipped when the lead hazard has no BLL slope (flat curve; M2 shows the values)
    if (bll_cont) {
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
                  labs(x = "Current blood lead (\u03bcg/dL)",
                       y = if (lead_curve) "Annual lead mortality\nprobability" else
                         "Annual lead mortality\nprobability, if lead exposed",
                       caption = paste("Bottom rug: observed bird-years. Top rug: lead deaths with a BLL that year.",
                                       "\nNo HPAI; cumulative lead of a typical breeding female.")) + thm,
                "L1_lead_death_given_exposure")
    } else cat("L1 skipped: no BLL slope in the lead hazard (see M2)\n")
    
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
      d <- rbind(data.frame(par = "bl50 (\u03bcg/dL)", src = "Prior", v = pr$bl50),
                 data.frame(par = "bl50 (\u03bcg/dL)", src = "Posterior", v = po$bl50),
                 data.frame(par = "slope", src = "Prior", v = pr$slope),
                 data.frame(par = "slope", src = "Posterior", v = po$slope),
                 data.frame(par = "ceiling h.max (chelated)", src = "Prior", v = pr$hmax),
                 data.frame(par = "ceiling h.max (chelated)", src = "Posterior", v = po$hmax))
      save_plot(ggplot(d, aes(x = v, fill = src)) + geom_density(alpha = 0.4, colour = NA) +
                  facet_wrap(~par, scales = "free") + scale_x_log10() +
                  scale_fill_manual(values = c(Prior = "grey60", Posterior = "#0072B2")) +
                  labs(x = NULL, y = "Density") + thm, "L2_lead_curve_prior_posterior", w = 9, h = 3.5)
    } else if (!11 %in% k_dropped) {                      # skipped when kappas[11] is dropped
      dbl <- function(b) exp(b * log(2) / constl$bl.scale)
      sl <- rbind("Chelated: kappas[11]"              = summ(dbl(k(11))),
                  "Untreated: kappas[11] + kappas[14]" = summ(dbl(k(11) + k(14))),
                  "Untreated / chelated: kappas[14]"   = summ(dbl(k(14))))
      if (14 %in% k_dropped) sl <- sl[1, , drop = FALSE]   # one slope for both (interaction dropped)
      key$lead_bll_slopes <- sl     # hazard multiplier per doubling of BLL (CSV only; L1 shows the effect)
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
    
    ## M4. Repeated exposure: annual mortality probability, by cause,
    ## by the number of past years above 27 ug/dL. Current BLL 50 ug/dL
    ## (exposed this year), untreated and chelated; no HPAI.
    # skipped when past exposure is in neither hazard (kappas[6], [12] dropped)
    if (!all(c(6, 12) %in% k_dropped)) {
      n_grid <- 0:15
      d <- do.call(rbind, lapply(names(treat), function(tr)
        sweep_cov(mort, "nexp.sc", nexp_sc(n_grid), c("p_lead", "p_other"), xval = n_grid,
                  base = modifyList(modifyList(ref, treat[[tr]]), list(bll = 50)), treatment = tr)))
      d$group <- c(p_lead = "Lead", p_other = "Other causes")[d$quantity]
      d$treatment <- factor(d$treatment, names(treat))
      save_plot(ggplot(d, aes(x = x)) + ribbons("group") + facet_wrap(~treatment) + expand_limits(y = 0) +
                  scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
                  labs(x = "Past years above 27 \u03bcg/dL", y = "Annual mortality probability",
                       caption = "Current BLL 50 \u03bcg/dL; no HPAI; other covariates at a typical breeding female.") + thm,
                "M4_repeated_exposure", w = 8.5)
    } else cat("M4 (past exposure) skipped: past exposure is not in this fit\n")
    
    ## M5. Cumulative lead: annual mortality probability, by cause.
    ## Current BLL 50 ug/dL (exposed this year), untreated and chelated; no HPAI.
    cs_grid <- ref$cum.sc + seq(-2, 2, length.out = 50)
    # M5 is skipped: M5b (lead mortality of exposed birds) and M5c (survival)
    # show cumulative lead more clearly. Set to TRUE to draw it.
    if (FALSE) {
      d <- do.call(rbind, lapply(names(treat), function(tr)
        sweep_cov(mort, "cum.sc", cs_grid, c("p_lead", "p_other"), xval = cum_raw(cs_grid),
                  base = modifyList(modifyList(ref, treat[[tr]]), list(bll = 50)), treatment = tr)))
      d$group <- c(p_lead = "Lead", p_other = "Other causes")[d$quantity]
      d$treatment <- factor(d$treatment, names(treat))
      save_plot(ggplot(d, aes(x = x)) + ribbons("group") + facet_wrap(~treatment) + expand_limits(y = 0) +
                  geom_vline(xintercept = cum_raw(ref$cum.sc), linetype = "dotted") +
                  scale_x_log10() + scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
                  labs(x = "Cumulative blood lead through last year\n(sum of annual peak BLLs, \u03bcg/dL)",
                       y = "Annual mortality probability",
                       caption = paste0("Current BLL 50 \u03bcg/dL; no HPAI; other covariates at a typical breeding female. ",
                                        "Dotted line: typical breeding female.")) + thm,
                "M5_cumulative_lead", w = 8.5)
    }
    key$per_exposure_year <- rbind(other = summ(exp(k(6) / constl$nexp.scale)),      # hazard ratios (CSV only)
                                   lead  = summ(exp(k(12) / constl$nexp.scale)))
    
    ## M5b. Cumulative lead and the annual lead mortality probability of a
    ## lead-exposed bird, chelated vs untreated. The lead hazard applies only
    ## to exposed birds (current BLL >= 27 ug/dL), and current BLL enters only
    ## through exposure, so one panel at a representative exposed BLL
    ## (50 ug/dL) covers all exposed birds; unexposed birds have ~0 lead
    ## mortality whatever their cumulative lead.
    ## grid of cumulative lead (M5b and M5c): central 98% of the observed
    ## cumulative lead of bird-years alive at the start of the year
    alive_bt <- !is.na(datl$y) & datl$y %in% 1:2
    cum_rug <- data.frame(x = cum_obs[alive_bt & !is.na(cum_obs) & cum_obs > 0])
    cq <- quantile(cum_rug$x, c(0.01, 0.99))
    cum_x <- exp(seq(log(cq[1] + 1), log(cq[2] + 1), length.out = 50)) - 1
    cum_s <- (log(1 + cum_x) - constl$cum.center) / constl$cum.scale
    d <- do.call(rbind, lapply(names(treat), function(tr)
      sweep_cov(mort, "cum.sc", cum_s, "p_lead", xval = cum_x,
                base = modifyList(modifyList(ref, treat[[tr]]), list(bll = 50)),
                group = tr, panel = "Lead exposed")))
    d$group <- factor(d$group, names(treat))
    save_plot(ggplot(d, aes(x = x)) + ribbons("group") +
                geom_vline(xintercept = cum_raw(ref$cum.sc), linetype = "dotted") +
                scale_x_log10() + scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
                expand_limits(y = 0) +
                labs(x = "Cumulative blood lead through last year\n(sum of annual peak BLLs, \u03bcg/dL)",
                     y = "Annual lead mortality\nprobability", colour = NULL, fill = NULL,
                     caption = paste0("Lead exposed birds (current BLL \u2265 27 \u03bcg/dL); typical breeding female, no HPAI.\n",
                                      "Posterior median and 95% interval. Dotted line: typical breeding female.")) +
                thm, "M5b_lead_death_by_cumulative_lead", w = 6, h = 4.8)
    key$lead_death_by_cumulative <- d[, c("panel", "group", "x", "med", "lo95", "hi95")]
    
    ## M5c. Annual survival vs cumulative lead, unexposed vs lead-exposed birds
    ## (current BLL < or >= 27 ug/dL; current BLL matters only through
    ## exposure, so one representative BLL per class), and treatment.
    ## Cumulative lead = sum of annual peak BLLs through last year (as in the
    ## model; unmonitored years filled with the median observed BLL). Rug:
    # Lead-exposed birds only (50 ug/dL). Cumulative lead reaches not-exposed
    # birds only through other-cause mortality (kappas[7]), which is not
    # significant, so that panel was a flat line and was dropped. Use
    # c(10, 50) to show both classes again.
    bll_m5c <- 50
    pan <- function(b) if (b < 27) "Not lead exposed (< 27 \u03bcg/dL)" else "Lead exposed (\u2265 27 \u03bcg/dL)"
    d <- do.call(rbind, lapply(bll_m5c, function(b) do.call(rbind, lapply(names(treat), function(tr) {
      if (tr == "Chelated" && b < 27) return(NULL)               # chelation only above the threshold
      sweep_cov(mort, "cum.sc", cum_s, "survival", xval = cum_x,
                base = modifyList(modifyList(ref, treat[[tr]]), list(bll = b)),
                group = tr, panel = pan(b))
    }))))
    d$panel <- factor(d$panel, sapply(bll_m5c, pan))
    d$group <- factor(d$group, names(treat))                 # legend: Untreated, Chelated
    # Survival rugs, as in M1: bird-years with a BLL measured that year and a
    # known fate, in the panel of their exposure class (measured BLL < or >= 27)
    # and coloured by treatment that year. Top = survived the year; bottom =
    # died that year (carcass recovered, any cause).
    cum_fate <- do.call(rbind, lapply(seq_len(nt_r), function(t) {
      later_alive <- if (t + 1 <= nyr) apply(matrix(yy_[, (t + 1):nyr] %in% 1:2, nrow(yy_)), 1, any) else FALSE
      data.frame(x = cum_obs[, t], bll = obs_bll[, t], chel = constl$chel[, t],
                 alive = yy_[, t] %in% 1:2, died = yy_[, t + 1] %in% 5:12, survived = later_alive)
    }))
    cum_fate <- cum_fate[cum_fate$alive & !is.na(cum_fate$bll) & !is.na(cum_fate$chel) &
                           !is.na(cum_fate$x) & cum_fate$x > 0 & (cum_fate$died | cum_fate$survived), ]
    cum_fate <- cum_fate[cum_fate$bll >= 27 | any(bll_m5c < 27), ]
    cum_fate$panel <- factor(ifelse(cum_fate$bll < 27, pan(10), pan(50)), levels(d$panel))
    cum_fate$group <- factor(ifelse(cum_fate$chel == 1, "Chelated", "Untreated"), names(treat))
    save_plot(ggplot(d, aes(x = x)) + ribbons("group") + facet_wrap(~panel) +
                geom_rug(data = cum_fate[!cum_fate$died, ], aes(x = x, colour = group), inherit.aes = FALSE,
                         sides = "t", alpha = 0.35) +
                geom_rug(data = cum_fate[cum_fate$died, ], aes(x = x, colour = group), inherit.aes = FALSE,
                         sides = "b", alpha = 0.8, linewidth = 0.7) +
                geom_vline(xintercept = cum_raw(ref$cum.sc), linetype = "dotted") +
                scale_x_log10() + scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
                labs(x = "Cumulative blood lead through last year\n(sum of annual peak BLLs, \u03bcg/dL)", y = "Annual survival",
                     colour = NULL, fill = NULL,
                     caption = paste0("Typical breeding female, no HPAI; posterior median and 95% interval.\n",
                                      "Chelated birds shown only when lead exposed (treatment threshold). Dotted line: typical breeding female.\n",
                                      "Rugs: lead-exposed bird-years (BLL measured that year \u2265 27 \u03bcg/dL), by treatment;\n",
                                      "top = survived the year, bottom = died (any cause). Curves span the 1st-99th percentiles\n",
                                      "of observed cumulative lead.")) +
                thm, "M5c_survival_by_cumulative_lead", w = 3.5 + 3 * length(bll_m5c), h = 5.2)
    key$curve_cum_survival <- d      # for the comparison across fits
    
    ## M6. Annual survival by age and sex (unexposed, no HPAI)
    ages <- seq(max(1, age_rng[1]), age_rng[2])
    ages_m6 <- ages                                 # kept for M6c (the BLL section reuses `ages`)
    sexes_m6 <- if (shown("kappas[2]")) c(Female = FEMALE, Male = 1 - FEMALE) else c(Female = FEMALE)
    d <- do.call(rbind, lapply(sexes_m6, function(sx)
      sweep_cov(mort, "age", ages, c("survival", "p_other"), base = modifyList(ref, list(sex = sx)),
                group = c("Female", "Male")[1 + (sx != FEMALE)])))
    sex_scales <- list(scale_colour_manual(values = pal), scale_fill_manual(values = pal),
                       scale_linetype_manual(values = c(Female = "solid", Male = "solid")),
                       geom_line(aes(y = med, colour = group, linetype = group), linewidth = 0.8))
    save_plot(ggplot(d[d$quantity == "survival", ], aes(x = x)) + geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = group), alpha = 0.25) + sex_scales +
                labs(x = "Age (years)", y = "Annual survival\n(other-cause mortality only)", caption = "Not lead exposed (10 \u03bcg/dL), no HPAI.") + thm,
              "M6_survival_by_age_sex")
    ## M6b. Other-cause mortality by age and sex (the hazard behind M6)
    save_plot(ggplot(d[d$quantity == "p_other", ], aes(x = x)) + geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = group), alpha = 0.25) + sex_scales +
                expand_limits(y = 0) +
                labs(x = "Age (years)", y = "Annual mortality probability\n(other causes)",
                     caption = "Not lead exposed (10 \u03bcg/dL), no HPAI.") + thm,
              "M6b_other_mortality_by_age_sex")
    
    ## M7. Free-flying time: HPAI death risk in an outbreak year and other-cause mortality
    pf <- seq(0, 1, length.out = 41)
    ffd_vals <- ffd_rng[1] + pf * diff(ffd_rng)
    # Other causes only if free-flying time is in the other-cause hazard
    # (kappas[1]) with pd >= pd_plot; otherwise its curve only bends through
    # competition with HPAI deaths and is left out.
    m7_q <- c("p_hpai", if (shown("kappas[1]")) "p_other")
    d <- sweep_cov(mort, "ffd", ffd_vals, m7_q,
                   base = modifyList(ref, list(hpai = 1)), xval = pf)
    d$group <- c(p_hpai = "HPAI", p_other = "Other causes")[d$quantity]
    save_plot(ggplot(d, aes(x = x)) + ribbons("group") + scale_colour_manual(values = pal) +
                scale_fill_manual(values = pal) + expand_limits(y = 0) +
                labs(x = "Proportion of the year free-flying",
                     y = if (length(m7_q) == 1) "Annual HPAI mortality probability" else "Annual mortality probability",
                     caption = "HPAI outbreak year; not lead exposed. Captivity shortens exposure to HPAI.") + thm +
                if (length(m7_q) == 1) theme(legend.position = "none"),
              "M7_free_flying_time")
    
    ## M8. HPAI toll in an outbreak year (typical free-flying female)
    h <- mort(modifyList(ref, list(hpai = 1)))
    hp <- rbind("P(HPAI\nexposure)" = summ(h$p_hpai_exposed),
                "P(death |\nexposure)" = summ(1 - exp(-exp(g("l.mus[2]")))),
                "P(HPAI\ndeath)" = summ(h$p_hpai))
    d <- data.frame(quantity = factor(rownames(hp), rownames(hp)), hp)
    names(d)[2:6] <- c("med", "lo95", "hi95", "lo80", "hi80")
    save_plot(ggplot(d, aes(x = quantity, y = med)) +
                geom_linerange(aes(ymin = lo95, ymax = hi95)) + # geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.5) +
                
                geom_point(size = 2.5) + coord_cartesian(ylim = c(0, 1)) +
                labs(x = NULL, y = "Probability in an outbreak year",
                     caption = "P(death | exposure) treats the HPAI hazard alone; components are weakly identified, their product is not.") +
                thm, "M8_HPAI_outbreak", w = 6)
    key$hpai <- hp
    
    ## M9. Year-to-year variation: annual mortality probability in each year.
    ## Other causes: typical breeding female, not exposed (10 ug/dL).
    ## Lead: typical breeding female at 50 ug/dL, untreated. No HPAI.
    yrs <- seq_len(nyr - 1)
    ey <- function(t, r) D[, paste0("eps[", r, ", ", t, "]")]
    d <- rbind(
      data.frame(x = yr_lab[yrs], group = "Other causes",
                 t(sapply(yrs, function(t) summ(mort(modifyList(ref, list(eps1 = ey(t, 1))))$p_other)))),
      data.frame(x = yr_lab[yrs], group = "Lead",
                 t(sapply(yrs, function(t) summ(mort(modifyList(modifyList(ref, treat$Untreated),
                                                                list(bll = 50, eps2 = ey(t, 2))))$p_lead)))))
    names(d)[3:7] <- c("med", "lo95", "hi95", "lo80", "hi80")
    save_plot(ggplot(d, aes(x = x, y = med, colour = group)) +
                geom_linerange(aes(ymin = lo95, ymax = hi95)) + geom_point() +
                facet_wrap(~group, ncol = 1, scales = "free_y") + expand_limits(y = 0) +
                scale_colour_manual(values = pal) +
                labs(x = "Year", y = "Annual mortality probability",
                     caption = paste("Other causes: typical breeding female, not lead exposed (10 \u03bcg/dL).",
                                     "\nLead: untreated typical breeding female at 50 \u03bcg/dL. No HPAI.")) +
                thm + theme(legend.position = "none"),
              "M9_year_effects", h = 6)
    key$year_effects_hazard <- rbind(                    # hazard multipliers (CSV only)
      data.frame(year = yr_lab[yrs], cause = "other", t(sapply(yrs, function(t) summ(exp(ey(t, 1)))))),
      data.frame(year = yr_lab[yrs], cause = "lead",  t(sapply(yrs, function(t) summ(exp(ey(t, 2)))))))
    
    #############################################################################
    # 6c. BLOOD LEAD SUBMODEL: field-test calibration and covariate effects
    # The latent BLL is the annual peak on the lab scale (log ug/dL). Covariate
    # plots show the expected latent BLL of a typical bird (no individual or
    # year-to-year deviation), so the median across birds with those
    # covariates; other covariates at the reference values. Deltas not in the
    # fitted model's code are left out.
    #############################################################################
    nD <- sum(grepl("^deltas\\[", colnames(DB)))
    d_on <- vapply(seq_len(nD), function(j) !length(code_txt) || used_in(paste0("deltas[", j, "]")), TRUE)
    dl <- function(j) if (j <= nD && d_on[j]) DB[, paste0("deltas[", j, "]")] else rep(0, nrow(DB))
    cat("BLL covariates in the fit:", paste0("deltas[", which(d_on), "]", collapse = ", "), "\n")
    
    ## B1. Field-test calibration: expected field reading vs latent lab-scale BLL
    if (all(c("log.bias", "beta.f", "gamma.f") %in% colnames(DB))) {
      lab_grid <- exp(seq(log(1), log(1000), length.out = 80))
      fcal <- function(lab) {
        m <- log(lab) - constl$log.thresh; gm <- DB[, "gamma.f"]
        # straight line when gamma.f = 0 (LINCAL fits)
        cm <- ifelse(gm < 1e-8, DB[, "beta.f"] * m, DB[, "beta.f"] * (1 - exp(-gm * m)) / pmax(gm, 1e-8))
        exp(constl$log.thresh - DB[, "log.bias"] + cm)
      }
      d <- do.call(rbind, lapply(lab_grid, function(b) data.frame(x = b, t(summ(fcal(b))))))
      names(d)[2:6] <- c("med", "lo95", "hi95", "lo80", "hi80")
      # bird-years with a lab test and a field test (each the year's highest, so
      # not always the same blood sample); censored field tests at their limit
      lab_m <- matrix(NA_real_, constl$nind, nyr)
      lab_m[cbind(constl$l.indiv.ind, constl$l.time.ind)] <- datl$lab.blood.lead.long
      fl <- data.frame(i = constl$f.indiv.ind, t = constl$f.time.ind, f = fld, type = "Field value")
      if (length(constl$indiv.ind.h))
        fl <- rbind(fl, data.frame(i = constl$indiv.ind.h, t = constl$time.ind.h,
                                   f = rep_len(constl$T.high, length(constl$indiv.ind.h)), type = "Above field range"))
      if (length(constl$indiv.ind.l))
        fl <- rbind(fl, data.frame(i = constl$indiv.ind.l, t = constl$time.ind.l,
                                   f = rep_len(constl$T.low, length(constl$indiv.ind.l)), type = "Below field range"))
      fl$lab <- lab_m[cbind(fl$i, fl$t)]
      fl <- fl[is.finite(fl$lab) & is.finite(fl$f), ]
      lv_cal <- c(10, 27, 50, 100, 200, 500)
      fr_tab <- t(sapply(lv_cal, function(b) summ(fcal(b))))
      rownames(fr_tab) <- paste0("field reading at ", lv_cal, " ug/dL lab")
      key$field_calibration <- rbind(
        "lab/field ratio at 27 ug/dL lab" = summ(exp(DB[, "log.bias"])),
        "slope at threshold (beta.f)"     = summ(DB[, "beta.f"]),
        "curvature (gamma.f; 0 = straight line)" = summ(DB[, "gamma.f"]),
        fr_tab)
      save_plot(ggplot(d, aes(x = x)) +
                  geom_point(data = fl, aes(x = lab, y = f, shape = type), colour = "grey35", alpha = 0.35, size = 1.3) +
                  ribbons() + geom_abline(slope = 1, intercept = -log10(1.8), linetype = "dotted") +
                  geom_vline(xintercept = 27, linetype = "dashed") +
                  scale_x_log10(breaks = bll_breaks) +
                  scale_y_log10(breaks = c(1, 3, 10, 30, 100), labels = function(v) format(v, trim = TRUE)) +
                  # y limited to the field readings observed: the lower band runs toward 0
                  # where the curve is extrapolated below the lowest tests
                  coord_cartesian(ylim = c(max(0.5, 0.8 * min(fl$f)), 1.25 * max(fl$f))) +
                  scale_shape_manual(values = c("Field value" = 16, "Above field range" = 17, "Below field range" = 6)) +
                  labs(x = "Blood lead, lab scale (\u03bcg/dL)", y = "Field test reading (\u03bcg/dL)",
                       caption = paste0("Line and bands: expected field reading (median and 95% interval).\n",
                                        if (!is.null(constl$field.pair.days))
                                          paste0("Points: bird-years with a lab test and a field test within ",
                                                 constl$field.pair.days, " days of the lab peak (as in the model).\n")
                                        else paste0("Points: bird-years with both a lab and a field test (highest of each that year;\n",
                                                    "not always the same blood sample).\n"),
                                        "Dotted: field = lab / 1.8.")) + thm,
                "B1_field_lab_calibration", w = 7, h = 5.5)
    }
    
    ## B2-B5. Expected latent BLL vs covariates (typical bird)
    if ("mu.blood.lead" %in% colnames(DB)) {
      ref_t <- nyr                                     # most recent year
      yr_sc  <- constl$year; yr_sc2 <- constl$year2
      # BLL figures use the same typical female as the demographic figures:
      # reference age and hatch origin, reference free-flying time
      bl_wc <- ref$wc
      wc_lab <- c("wild-hatched", "captive-hatched")[ref$wc + 1]
      bll_typ <- function(sex = ref$sex, age = ref$age, t = ref_t, ffd = ffd_free, wc = bl_wc,
                          pchel = 0, pexp_prev = 0) {
        a <- age_sc(age); sx <- 2 * sex - 1
        exp(DB[, "mu.blood.lead"] + dl(1) * sx + dl(2) * a + dl(3) * sx * a + dl(4) * a^2 + dl(5) * a^3 +
              dl(6) * yr_sc[t] + dl(7) * yr_sc2[t] + dl(8) * ffd + dl(9) * cc(wc) +
              dl(10) * cc(pchel) + dl(11) * pexp_prev)
      }
      sm <- function(v) { s <- summ(v); data.frame(med = s[1], lo95 = s[2], hi95 = s[3], lo80 = s[4], hi80 = s[5]) }
      ref_note <- paste0("Typical female (no individual or yearly deviation): age ", ref$age,
                         " (median breeding age),\n", yr_lab[ref_t], ", free-flying time of recent wild birds, ", wc_lab,
                         ", not lead exposed the year before.")
      # variance among individuals and bird-years (log scale), for the
      # population-average line: mean = median x exp(var / 2)
      bl_var <- if ("sd.tot" %in% colnames(DB)) DB[, "sd.tot"]^2 else
        if (all(c("sd.ind", "sd.marg") %in% colnames(DB))) DB[, "sd.ind"]^2 + DB[, "sd.marg"]^2 else NULL
      
      # Latent peak BLL of every bird-year in the study (posterior median of
      # exp(mu.bl)), first year to the last year detected alive: the full set
      # of birds the model fits, not just the (selectively) lab-tested ones
      lat <- NULL
      if (!is.null(MB)) {
        lat <- data.frame(i = by_idx[, 1], t = by_idx[, 2], b = apply(MB, 2, median))
        lat$age <- constl$agec[cbind(lat$i, lat$t)] - 1
        lat$sex <- if (is.null(datl$sex)) NA else datl$sex[lat$i]
        lat$grp <- ifelse(is.na(lat$sex), NA, ifelse(lat$sex == FEMALE, "Female", "Male"))
        lat$lab <- !is.na(match(paste(lat$i, lat$t), paste(constl$l.indiv.ind, constl$l.time.ind)))
        # proportion of the year free-flying (0-1, from the scaled covariate's range, as in B4)
        lat$pff <- pmin(1, pmax(0, (constl$ffd[cbind(lat$i, lat$t)] - ffd_rng[1]) / diff(ffd_rng)))
        lat$wild <- if (!is.null(constl$wc)) constl$wc[lat$i] == 0 else NA
        # population summaries per draw: mean, median and share >= 27 across bird-years
        pop <- function(M) rbind(mean = summ(rowMeans(M)), median = summ(apply(M, 1, median)),
                                 share_ge27 = summ(rowMeans(M >= 27)))
        # Two sets of bird-years: free-flying (at least ff_min of the year at
        # liberty; exposure in the wild, used for B6) and all bird-years in the
        # study (includes captive time, kept in the CSVs). Early years are mostly
        # captive birds, whose predicted BLL is near zero.
        ff_min <- 0.5
        ff_ok  <- lat$pff >= ff_min
        by_year <- function(sel) {
          out <- do.call(rbind, lapply(sort(unique(lat$t[sel])), function(tt) {
            M <- MB[, sel & lat$t == tt, drop = FALSE]
            data.frame(year = yr_lab[tt], n_bird_years = ncol(M),
                       t(summ(rowMeans(M))), share_ge27 = median(rowMeans(M >= 27)), row.names = NULL)
          }))
          names(out)[3:7] <- c("mean_med", "mean_lo95", "mean_hi95", "mean_lo80", "mean_hi80")
          out
        }
        key$bll_population <- rbind(
          data.frame(bird_years = paste0("free-flying (>= ", ff_min * 100, "% of year)"),
                     quantity = rownames(pop(MB[, ff_ok, drop = FALSE])), pop(MB[, ff_ok, drop = FALSE]), row.names = NULL),
          data.frame(bird_years = "all in study", quantity = rownames(pop(MB)), pop(MB), row.names = NULL))
        key$bll_population_by_year     <- by_year(ff_ok)                 # free-flying (B6)
        key$bll_population_by_year_all <- by_year(rep(TRUE, nrow(lat)))  # all bird-years
        cat("\nLatent peak BLL across bird-years (ug/dL; median [95% CrI] over draws):\n")
        print(key$bll_population, row.names = FALSE)
      } else cat("mu.bl not monitored: B2 shows observed lab BLLs instead of latent BLLs\n")
      # y-axis breaks for BLL plots: at most 6, chosen from round values within
      # the axis limits, always keeping the 27 ug/dL threshold when in range
      bl_br <- function(lim) {
        ladders <- list(                                     # finest first
          sort(unique(c(seq(5, 100, by = 5), 27))),
          c(1, 2, 3, 5, 10, 15, 20, 27, 30, 40, 50, 70, 100, 150, 200, 300, 500, 1000),
          c(1, 2, 5, 10, 20, 27, 50, 100, 200, 500, 1000),
          c(1, 3, 10, 27, 100, 300, 1000),
          c(1, 10, 27, 100, 1000))
        # in range; drop round values crowding the 27 line (25, 30)
        inr <- function(v) { v <- v[v >= lim[1] * 0.999 & v <= lim[2] * 1.001]; v[v == 27 | abs(log(v / 27)) > 0.15] }
        for (L in ladders) { b <- inr(L); if (length(b) <= 6) return(b) }
        inr(c(1, 10, 100, 1000))
      }
      bl_lim <- coord_cartesian(ylim = c(1, 1000))
      # observed lab BLLs (annual highest) for context
      obs_lab <- data.frame(i = constl$l.indiv.ind, t = constl$l.time.ind, b = datl$lab.blood.lead.long)
      obs_lab <- obs_lab[is.finite(obs_lab$b) & obs_lab$b > 0, ]   # log axis: drop zero/missing values
      obs_lab$age <- constl$agec[cbind(obs_lab$i, obs_lab$t)] - 1
      obs_lab$sex <- if (is.null(datl$sex)) NA else datl$sex[obs_lab$i]   # NA: unknown sex
      obs_lab$grp <- ifelse(is.na(obs_lab$sex), NA, ifelse(obs_lab$sex == FEMALE, "Female", "Male"))
      obs_note <- "Points: observed lab BLLs (highest that year), which include individual and yearly variation."
      
      # B2. age, by sex
      if (any(d_on[intersect(1:5, seq_len(nD))])) {
        # ages with blood tests (central 99%): the cubic age curve is not
        # meaningful beyond them
        age_lab <- quantile(if (!is.null(lat)) lat$age else obs_lab$age, c(0.005, 0.995), na.rm = TRUE)
        ages <- seq(floor(age_lab[1]), ceiling(age_lab[2]), by = 0.25)
        # the line is for a wild-hatched bird: stop it at the oldest age of
        # wild-hatched birds in the data (older ages are captive-hatched only)
        wild_max <- if (!is.null(lat) && any(lat$wild %in% TRUE)) max(lat$age[lat$wild %in% TRUE]) else Inf
        # females only; wild-hatched (to the oldest wild-hatched age) and
        # captive-hatched (all ages)
        # both origins only if hatch origin reaches pd_plot; otherwise the
        # reference female's origin only
        show_wild <- shown("deltas[9]") || ref$wc == 0
        show_capt <- shown("deltas[9]") || ref$wc == 1
        if (!show_wild) wild_max <- Inf
        d <- rbind(
          if (show_wild) do.call(rbind, lapply(ages[ages <= wild_max], function(a)
            cbind(x = a, group = "Wild-hatched", sm(bll_typ(sex = FEMALE, age = a, wc = 0))))),
          if (show_capt)
            do.call(rbind, lapply(ages, function(a)
              cbind(x = a, group = "Captive-hatched", sm(bll_typ(sex = FEMALE, age = a, wc = 1))))))
        pts <- if (!is.null(lat)) lat else obs_lab
        pts <- pts[pts$age >= age_lab[1] & pts$age <= age_lab[2], ]
        if (any(!(pts$b > 0))) cat("B2:", sum(!(pts$b > 0)), "bird-years with latent BLL of 0 (underflow) left off the log axis\n")
        pts <- pts[is.finite(pts$b) & pts$b > 0, ]
        pt_note <- if (!is.null(lat))
          paste0("Grey points: estimated (latent) peak BLL of each bird-year in the study (posterior median;\n",
                 "all years, ages, sexes and origins); darker = more of the year free-flying.") else obs_note
        # binned medians of the points (2-year age bins): the age pattern in the
        # population, next to the model's age effect with other covariates fixed
        bin_w <- 2
        if (!is.null(lat)) {
          # posterior of each bin's median (per draw, the median latent BLL of
          # the bird-years in the bin): point = posterior median, bars = 95% CrI
          in_rng <- lat$age >= age_lab[1] & lat$age <= age_lab[2]
          lat_bin <- floor(lat$age / bin_w) * bin_w + bin_w / 2
          bins <- do.call(rbind, lapply(sort(unique(lat_bin[in_rng])), function(bb) {
            idx <- which(in_rng & lat_bin == bb)
            if (length(idx) < 10) return(NULL)                # skip sparse bins
            v <- summ(apply(MB[, idx, drop = FALSE], 1, median))
            data.frame(bin = bb, b = v[1], lo95 = v[2], hi95 = v[3], b_n = length(idx))
          }))
          bin_note <- paste0("\nBlack: estimated median BLL of bird-years in ", bin_w, "-year age bins (posterior median, 95% CrI;\n",
                             "bins with >= 10 bird-years). These include differences among ages in free-flying time,\n",
                             "year, origin and previous exposure; the lines hold those fixed.")
        } else {
          pts$bin <- floor(pts$age / bin_w) * bin_w + bin_w / 2
          bins <- aggregate(b ~ bin, data = pts, FUN = median)
          bins <- merge(bins, aggregate(b ~ bin, data = pts, FUN = length), by = "bin", suffixes = c("", "_n"))
          bins <- bins[bins$b_n >= 10, ]
          bin_note <- paste0("\nBlack: median of the points in ", bin_w, "-year age bins (bins with >= 10 bird-years).")
        }
        save_plot(ggplot(d, aes(x = x)) +
                    (if (!is.null(pts$pff))
                      geom_jitter(data = pts, aes(x = age, y = b, alpha = pff), colour = "grey20",
                                  width = 0.3, height = 0, size = 0.7)
                     else geom_jitter(data = pts, aes(x = age, y = b), colour = "grey45",
                                      width = 0.3, height = 0, alpha = 0.2, size = 0.7)) +
                    (if (!is.null(pts$pff)) scale_alpha_continuous(range = c(0.04, 0.35), limits = c(0, 1),
                                                                   name = "Proportion of year\nfree-flying")) +
                    ribbons("group") +
                    (if (!is.null(bins$lo95)) geom_errorbar(data = bins, aes(x = bin, ymin = lo95, ymax = hi95),
                                                            inherit.aes = FALSE, colour = "black", width = 0.7, linewidth = 0.8)) +
                    geom_point(data = bins, aes(x = bin, y = b), inherit.aes = FALSE, colour = "black", size = 3.2, shape = 18) +
                    geom_hline(yintercept = 27, linetype = "dashed", colour = "grey40") +
                    scale_y_log10(breaks = bl_br) + bl_lim + scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
                    guides(fill = "none") +
                    labs(x = "Age (years)", y = "Latent peak blood lead (\u03bcg/dL)", colour = NULL,
                         caption = paste0("Line", if (show_wild && show_capt) "s", ": median BLL for a typical female",
                                          if (show_wild && show_capt) " by hatch origin" else paste0(" (", wc_lab, ")"),
                                          " (", yr_lab[ref_t], ", free-flying time of recent wild birds,\nnot lead exposed the year before)",
                                          if (is.finite(wild_max)) paste0("; wild-hatched line ends at the oldest wild-hatched bird (age ",
                                                                          floor(wild_max), ")") else "", ".\n",
                                          pt_note, bin_note)) + thm +
                    theme(legend.title = element_text(size = 10), legend.box = "vertical"),
                  "B2_bll_by_age_sex", w = 7.5, h = 5.8)
        key$bll_by_age_sex <- do.call(rbind, lapply(c(1, 2, 5, 10, 15, 20), function(a)
          rbind(cbind(age = a, sex = "Female", sm(bll_typ(sex = FEMALE, age = a))),
                cbind(age = a, sex = "Male",   sm(bll_typ(sex = 1 - FEMALE, age = a))))))
      }
      
      # B3. year trend
      if (any(d_on[intersect(6:7, seq_len(nD))])) {
        d <- do.call(rbind, lapply(seq_len(nyr), function(t) cbind(x = yr_lab[t], sm(bll_typ(t = t)))))
        save_plot(ggplot(d, aes(x = x)) +
                    geom_jitter(data = obs_lab, aes(x = yr_lab[t], y = b), width = 0.25, height = 0,
                                alpha = 0.12, size = 0.8, colour = "grey30") +
                    ribbons() + geom_hline(yintercept = 27, linetype = "dashed") + scale_y_log10(breaks = bl_br) + bl_lim +
                    labs(x = "Year", y = "Latent peak blood lead (\u03bcg/dL)",
                         caption = paste0(sub(paste0(", ", yr_lab[ref_t]), "", ref_note), "\n", obs_note,
                                          "\nYears before regular testing share the first well-sampled year's value.")) + thm,
                  "B3_bll_by_year", w = 7.5, h = 5)
        key$bll_by_year <- d
      }
      
      # B4. free-flying time
      if (nD >= 8 && d_on[8]) {
        pf <- seq(0, 1, length.out = 41)
        d <- do.call(rbind, lapply(pf, function(p) cbind(x = p, sm(bll_typ(ffd = ffd_rng[1] + p * diff(ffd_rng))))))
        save_plot(ggplot(d, aes(x = x)) + ribbons() + geom_hline(yintercept = 27, linetype = "dashed") +
                    scale_y_log10(breaks = bl_br) +
                    labs(x = "Proportion of the year free-flying", y = "Latent peak blood lead (\u03bcg/dL)",
                         caption = sub(", mean free-flying time", "", ref_note)) + thm,
                  "B4_bll_by_free_flying_time")
      }
      
      # B5. categorical covariates: hatch origin, last year's exposure / chelation
      cat_rows <- list()
      if (nD >= 9 && d_on[9] && shown("deltas[9]"))
        cat_rows <- c(cat_rows, list(cbind(covariate = "Hatch origin", level = "Wild-hatched", sm(bll_typ(wc = 0))),
                                     cbind(covariate = "Hatch origin", level = "Captive-hatched", sm(bll_typ(wc = 1)))))
      if (nD >= 10 && d_on[10] && shown("deltas[10]"))
        cat_rows <- c(cat_rows, list(cbind(covariate = "Chelated last year", level = "No",  sm(bll_typ(pchel = 0))),
                                     cbind(covariate = "Chelated last year", level = "Yes", sm(bll_typ(pchel = 1)))))
      if (nD >= 11 && d_on[11] && shown("deltas[11]"))
        cat_rows <- c(cat_rows, list(cbind(covariate = "Above 27 \u03bcg/dL last year", level = "No",  sm(bll_typ(pexp_prev = 0))),
                                     cbind(covariate = "Above 27 \u03bcg/dL last year", level = "Yes", sm(bll_typ(pexp_prev = 1)))))
      if (length(cat_rows)) {
        d <- do.call(rbind, cat_rows)
        d$level <- factor(d$level, unique(d$level))      # keep wild before captive, No before Yes
        save_plot(ggplot(d, aes(x = level, y = med)) +
                    geom_linerange(aes(ymin = lo95, ymax = hi95)) + # geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.5) +
                    
                    geom_point(size = 2.5) + geom_hline(yintercept = 27, linetype = "dashed") +
                    facet_wrap(~covariate, scales = "free_x") + scale_y_log10(breaks = bl_br) +
                    labs(x = NULL, y = "Latent peak blood lead (\u03bcg/dL)", caption = ref_note) + thm,
                  "B5_bll_by_category", w = 7.5, h = 4.5)
        key$bll_by_category <- d
      }
      
      # B6. Mean latent BLL by year among FREE-FLYING birds (exposure in the
      # wild). Years with fewer than 5 free-flying bird-years are left out;
      # years before blood testing (bll.from.year) are shaded: model predictions.
      if (!is.null(lat) && !is.null(key$bll_population_by_year)) {
        d <- key$bll_population_by_year
        d$x <- suppressWarnings(as.numeric(gsub("[^0-9]", "", d$year)))
        d <- d[d$n_bird_years >= 5, ]
        d <- transform(d, med = mean_med, lo95 = mean_lo95, hi95 = mean_hi95, lo80 = mean_lo80, hi80 = mean_hi80)
        yrs_num <- suppressWarnings(as.numeric(gsub("[^0-9]", "", yr_lab)))
        bll_from <- if (!is.null(constl$bll.from.year)) constl$bll.from.year else {
          n_t <- tabulate(c(constl$l.time.ind, constl$f.time.ind, constl$time.ind.h, constl$time.ind.l), length(yr_lab))
          yrs_num[min(which(n_t >= 10))] }
        shade <- is.finite(bll_from) && bll_from > min(d$x)
        suppressWarnings(save_plot(ggplot(d, aes(x = x)) +       # (log of the rectangle's 0 edge warns)
                                     (if (shade) annotate("rect", xmin = min(d$x) - 0.5, xmax = bll_from - 0.5, ymin = 0, ymax = Inf,   # 0 -> panel edge on the log axis
                                                          fill = "grey85", alpha = 0.6)) +
                                     (if (shade) annotate("text", x = (min(d$x) + bll_from - 1) / 2, y = 150, vjust = 0.5, size = 4.2,   # below the panel letter
                                                          label = "no blood tests\n(model predictions)")) +
                                     ribbons() + geom_hline(yintercept = 27, linetype = "dashed") +
                                     scale_y_log10(breaks = bl_br) +
                                     labs(x = "Year", y = "Mean latent peak blood lead (\u03bcg/dL)",
                                          caption = paste0("Mean over free-flying bird-years (at least ", ff_min * 100,
                                                           "% of the year at liberty; years with >= 5) each year\n",
                                                           "(posterior median and 95% interval). Includes individual and yearly variation.",
                                                           if (shade) paste0("\nShaded: before ", bll_from, ", BLL values are model predictions (no blood tests used).") else "")) + thm,
                                   "B6_population_bll_by_year", w = 7.5, h = 4.6))
      }
      
      ## M6c. Survival by age and sex including lead: the full age effect.
      ## At each age, survival averages over lead exposure:
      ##   S = (1 - pE) S_not_exposed + pE [(1 - pC) S_exposed_untreated + pC S_exposed_chelated]
      ## pE: probability that latent BLL >= 27 at that age (BLL model's age
      ##     curve for the typical female, spread among individuals and years
      ##     from sd.tot); pC: share of observed lead-exposed bird-years chelated;
      ## cumulative BLL: median observed cumulative BLL of birds alive at that
      ## age (non-decreasing), so lead builds up with age as in the data.
      ## Free-flying time, year and hatch origin as for the typical female; no HPAI.
      if (!is.null(bl_var) && exists("ages_m6")) {
        p_chel_exp <- mean(constl$chel[!is.na(obs_bll) & obs_bll >= 27] == 1, na.rm = TRUE)
        age_y  <- constl$agec - 1
        alive_ <- !is.na(datl$y) & datl$y %in% 1:2 & !is.na(cum_obs)
        cum_age <- tapply(cum_obs[alive_], age_y[alive_], median)
        n_age   <- tapply(cum_obs[alive_], age_y[alive_], length)
        cum_age <- cum_age[n_age >= 10]
        cum_at  <- function(a) {                     # median cumulative BLL at age a (carried beyond the data)
          ag <- as.numeric(names(cum_age)); v <- cummax(cum_age)
          approx(ag, v, xout = a, rule = 2)$y
        }
        cum_sc_at <- function(a) (log(1 + cum_at(a)) - constl$cum.center) / constl$cum.scale
        sd_tot <- sqrt(bl_var)
        d <- do.call(rbind, lapply(sexes_m6, function(sx) do.call(rbind, lapply(ages_m6, function(a) {
          base <- modifyList(ref, list(sex = sx, age = a, cum.sc = cum_sc_at(a)))
          pE <- 1 - pnorm((log(27) - log(bll_typ(sex = sx, age = a))) / sd_tot)
          sU <- mort(modifyList(base, list(bll = 10)))$survival
          sEU <- mort(modifyList(modifyList(base, treat$Untreated), list(bll = 50)))$survival
          sEC <- mort(modifyList(modifyList(base, treat$Chelated), list(bll = 50)))$survival
          sv <- (1 - pE) * sU + pE * ((1 - p_chel_exp) * sEU + p_chel_exp * sEC)
          cbind(x = a, group = c("Female", "Male")[1 + (sx != FEMALE)], sm(sv), p_exposed = median(pE))
        }))))
        key$survival_by_age_with_lead <- d
        save_plot(ggplot(d, aes(x = x)) + geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = group), alpha = 0.25) + sex_scales +
                    labs(x = "Age (years)", y = "Annual survival\n(all causes, including lead)",
                         caption = paste0("Averaged over lead exposure at each age (P(BLL \u2265 27 \u03bcg/dL) from the BLL model);\n",
                                          round(100 * p_chel_exp), "% of lead-exposed birds chelated (observed); cumulative BLL: median of\n",
                                          "birds alive at that age. No HPAI.")) + thm,
                  "M6c_survival_by_age_sex_with_lead")
      }
      
      # coefficient table (log scale, per unit of each scaled covariate)
      dnames <- c("sex (male vs female, x2)", "age (linear)", "sex x age", "age^2", "age^3",
                  "year (linear)", "year^2", "free-flying time", "hatch origin (x2)",
                  "chelated last year (x2)", "lead exposed last year")
      key$bll_coefficients <- do.call(rbind, lapply(which(d_on), function(j)
        cbind(term = paste0("deltas[", j, "]"), covariate = dnames[j], sm(dl(j)))))
    }
    
    #############################################################################
    # 7. REPRODUCTION
    #############################################################################
    bll_lab <- if (has_slag) "Blood lead, this year and last (\u03bcg/dL)" else "Current blood lead (\u03bcg/dL)"
    rq <- c(attempt = "Attempt", nest_success = "Nest success (egg to fledging)",
            fledglings_per_female = "Fledglings per female")
    
    ## R1. Reproduction vs current BLL, chelated during nesting or not.
    ## Nest success is left out when it has no BLL term in the fit (r.b.s.bl
    ## dropped, no lagged BLL): its curve would be flat.
    r1_q <- names(rq)
    if ("r.b.s.bl" %in% rb_dropped && !has_slag) r1_q <- setdiff(r1_q, "nest_success")
    if (!shown("r.b.psi.bl")) r1_q <- setdiff(r1_q, "attempt")
    d <- do.call(rbind, lapply(names(treat), function(tr)
      sweep_cov(repro, "bll", bll_grid, r1_q, base = modifyList(ref, treat[[tr]]), group = tr)))
    d <- treated_only_above(d)
    d$quantity <- factor(rq[d$quantity], rq[r1_q])
    save_plot(ggplot(d, aes(x = x)) + ribbons("group") + geom_vline(xintercept = 27, linetype = "dashed") +
                facet_wrap(~quantity, scales = "free_y") + beyond_support + scale_x_log10(breaks = c(1, 10, 100, 1000)) +
                scale_colour_manual(values = pal, breaks = names(treat)) + scale_fill_manual(values = pal, breaks = names(treat)) +
                labs(x = bll_lab, y = "Probability per breeding season",
                     caption = paste0("Previous season: nonbreeder. Chelated = chelated during the nesting season.",
                                      if (has_slag) "\nThe female's BLL is at this level this year and last (nest survival uses last year's)." else "")) + thm,
              "R1_reproduction_by_BLL", w = 3 * length(r1_q))
    
    ## R1b. Nest success and fledglings per female vs LAST year's BLL (SBLLAG
    ## fits), this year's BLL at the reference female's, untreated
    if (has_slag) {
      d <- sweep_cov(repro, "bll_prev", bll_grid, c("nest_success", "fledglings_per_female"),
                     base = modifyList(ref, treat$Untreated))
      d$quantity <- factor(rq[d$quantity], rq)
      save_plot(ggplot(d, aes(x = x)) + ribbons() + geom_vline(xintercept = 27, linetype = "dashed") +
                  facet_wrap(~quantity, scales = "free_y") + expand_limits(y = 0) + beyond_support +
                  scale_x_log10(breaks = c(1, 10, 100, 1000)) +
                  labs(x = "Blood lead LAST year (\u03bcg/dL)", y = "Probability per breeding season",
                       caption = paste0("Untreated female; this year's BLL ", ref$bll, " \u03bcg/dL; previous season: nonbreeder.")) + thm,
                "R1b_nest_success_by_last_year_BLL", w = 8)
      key$repro_by_last_year_bll <- do.call(rbind, lapply(c(10, 27, 50, 100, 200), function(b)
        data.frame(bll_last_year = b,
                   nest_success = t(summ(repro(modifyList(ref, list(bll_prev = b)))$nest_success)))))
    }
    
    ## R2. Attempt probability by last season's state (the rearing cycle)
    st_lab <- c("Nonbreeder", "Failed nest", "Fledged, young died", "Rearing young", "Post-rearing")
    d <- do.call(rbind, lapply(1:5, function(s) {
      v <- summ(repro(modifyList(ref, list(prev = s)))$attempt)
      data.frame(state = factor(st_lab[s], st_lab), med = v[1], lo95 = v[2], hi95 = v[3], lo80 = v[4], hi80 = v[5])
    }))
    save_plot(ggplot(d, aes(x = state, y = med)) +
                geom_linerange(aes(ymin = lo95, ymax = hi95)) + # geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.5) +
                
                geom_point(size = 2.5) + coord_cartesian(ylim = c(0, 1)) +
                scale_x_discrete(labels = function(x) vapply(x, function(z) paste(strwrap(z, 10), collapse = "\n"), "")) +
                labs(x = "State last season", y = "Probability of a nesting attempt") + thm, "R2_attempt_by_state")
    
    ## R3. Reproduction by age
    d <- sweep_cov(repro, "age", seq(max(min_breed_age, breed_rng[1]), breed_rng[2]),
                   c("attempt", "fledglings_per_female"))
    d$quantity <- factor(rq[d$quantity], rq)
    save_plot(ggplot(d, aes(x = x)) + ribbons() + facet_wrap(~quantity, scales = "free_y") +
                labs(x = "Female age (years)", y = "Probability per breeding season") + thm, "R3_reproduction_by_age")
    
    ## R4. Experience and hatch origin: a rate is shown only if experience or
    ## origin reaches pd_plot for it; origin is shown only if it does.
    r4_q <- c(attempt = shown("r.b.psi.bb", "r.b.psi.wc"), nest_success = shown("r.b.s.bb", "r.b.s.wc"))
    r4_q <- names(r4_q)[r4_q]
    r4_wc <- shown(c(attempt = "r.b.psi.wc", nest_success = "r.b.s.wc")[r4_q])
    grid4 <- expand.grid(bb = 0:1, wc = if (r4_wc) 0:1 else 0)
    if (length(r4_q)) {
      d <- do.call(rbind, lapply(seq_len(nrow(grid4)), function(i) {
        r <- repro(modifyList(ref, as.list(grid4[i, ])))
        do.call(rbind, lapply(r4_q, function(w) {
          v <- summ(r[[w]])
          data.frame(experience = c("First-time breeder", "Bred before")[grid4$bb[i] + 1],
                     origin = c("Wild-hatched", "Captive-hatched")[grid4$wc[i] + 1], quantity = rq[w],
                     med = v[1], lo95 = v[2], hi95 = v[3], lo80 = v[4], hi80 = v[5])
        }))
      }))
      d$origin <- factor(d$origin, c("Wild-hatched", "Captive-hatched"))
      d$experience <- factor(d$experience, c("First-time breeder", "Bred before"))
      if (r4_wc)
        save_plot(ggplot(d, aes(x = experience, y = med, colour = origin)) +
                    geom_linerange(aes(ymin = lo95, ymax = hi95), position = position_dodge(0.4)) +
                    geom_point(size = 2.5, position = position_dodge(0.4)) + facet_wrap(~quantity, scales = "free_y") +
                    scale_colour_manual(values = pal) +
                    labs(x = NULL, y = "Probability", colour = "Hatch origin") + thm,
                  "R4_experience_origin", w = 3 + 2.5 * length(r4_q))
      else                                       # experience only (reference female's origin)
        save_plot(ggplot(d, aes(x = experience, y = med)) +
                    geom_linerange(aes(ymin = lo95, ymax = hi95)) + geom_point(size = 2.5) +
                    facet_wrap(~quantity, scales = "free_y") + expand_limits(y = 0) +
                    labs(x = NULL, y = "Probability", caption = paste0(c("Wild", "Captive")[ref$wc + 1], "-hatched female; previous season nonbreeder.")) + thm,
                  "R4_experience_origin", w = 2 + 2.5 * length(r4_q))
    } else cat("R4 not drawn: no experience or origin effect with pd >=", pd_plot, "\n")
    
    #############################################################################
    # 8. COMBINED: DEMOGRAPHIC COST OF LEAD
    # Annual survival and fledglings per female (expected young fledged per
    # female per year, attempt x egg x nestling survival; at most 1) against
    # current BLL, on their own probability scales. Untreated: lead at the
    # given level, no treatment. Chelated: lead at the given level
    # (>= 27 ug/dL), treated and held. Dashed lines: an untreated female at
    # background BLL (bll_bg), for comparison.
    #############################################################################
    b0 <- modifyList(modifyList(ref, treat$Untreated), list(bll = bll_bg))
    ref_lines <- data.frame(group = c("Annual survival", "Fledglings per female"),
                            y = c(median(mort(b0)$survival), median(repro(b0)$fledglings_per_female)))
    dem <- function(tr) {
      lo <- if (tr == "Chelated") 27 else bll_bg
      do.call(rbind, lapply(bll_grid[bll_grid >= lo], function(b) {
        x <- modifyList(modifyList(ref, treat[[tr]]), list(bll = b))
        rbind(data.frame(x = b, group = "Annual survival", t(summ(mort(x)$survival))),
              data.frame(x = b, group = "Fledglings per female", t(summ(repro(x)$fledglings_per_female))))
      }))
    }
    if (!bll_cont) {                 # exposure classes (survival depends on current BLL only through exposure)
      dc <- rbind(cbind(by_class(mort, "survival"), group = "Annual survival"),
                  cbind(by_class(repro, "fledglings_per_female"), group = "Fledglings per female"))
      dc$label <- factor(dc$label, cls3$label)
      key$demographic_cost_by_exposure <- dc
      save_plot(ggplot(dc, aes(x = label, y = med)) +
                  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.7) +
                  geom_point(size = 3) + facet_wrap(~group, scales = "free_y") + expand_limits(y = 0) +
                  labs(x = NULL, y = "Per female per year",
                       caption = paste0("No HPAI. Evaluated at 10 (not lead exposed) and 50 \u03bcg/dL (lead exposed); fledglings per female also\n",
                                        "decline with current BLL through attempt probability (see R1).\n", class_note)) + thm,
                "C1_demographic_cost_of_lead", w = 8, h = 4.8)
    } else {
      d <- do.call(rbind, lapply(names(treat), function(tr) cbind(dem(tr), treatment = tr)))
      names(d)[3:7] <- c("med", "lo95", "hi95", "lo80", "hi80")
      d$treatment <- factor(d$treatment, names(treat))
      save_plot(ggplot(d, aes(x = x)) + ribbons("group") +
                  geom_hline(data = ref_lines, aes(yintercept = y), linetype = "dashed", colour = "grey40") +
                  geom_vline(xintercept = 27, linetype = "dashed") +
                  facet_grid(group ~ treatment, scales = "free_y") + expand_limits(y = 0) +
                  beyond_support + scale_x_log10(breaks = bll_breaks[bll_breaks >= bll_bg]) +
                  scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
                  labs(x = bll_lab, y = "Per female per year",
                       caption = paste0("Fledglings per female: expected young fledged per female per year (attempt x egg x nestling survival).\n",
                                        "Dashed horizontal line: untreated female at ", bll_bg, " \u03bcg/dL.")) +
                  thm + theme(legend.position = "none"),
                "C1_demographic_cost_of_lead", w = 8, h = 6.5)
    }
    
    ## R5. Year-to-year variation in nest success (REPS fits: eps[5, t], the
    ## reproduction year effect in the correlated year-effect MVN). Years with
    ## nest data only. Typical female, untreated, previous season nonbreeder.
    if (length(r_yr_cols) && !is.null(constl$r.t)) {
      ryrs <- sort(unique(constl$r.t))
      d <- data.frame(x = yr_lab[ryrs], t(sapply(ryrs, function(t)
        summ(repro(modifyList(ref, list(reps = D[, r_yr_cols[t]])))$nest_success))))
      names(d)[2:6] <- c("med", "lo95", "hi95", "lo80", "hi80")
      key$year_effects_nest_success <- d
      save_plot(ggplot(d, aes(x = x, y = med)) + geom_linerange(aes(ymin = lo95, ymax = hi95), colour = pal[["Fledglings per female"]]) +
                  geom_point(colour = pal[["Fledglings per female"]]) + coord_cartesian(ylim = c(0, 1)) +
                  labs(x = "Year", y = "Nest success (egg to fledging)",
                       caption = "Typical breeding female, untreated; previous season nonbreeder.") + thm,
                "R5_nest_success_by_year", h = 4)
    }
    
    #############################################################################
    # 8b. COMPOSITE FIGURES (patchwork): mortality next to survival for the same
    # explanatory variable, breeding together, blood lead together. Each panel
    # is the stand-alone figure above, minus its caption; the captions are
    # written to composite-captions.txt for the figure legends. The single
    # figures are still saved. Fig 1-3 are built to the same panel size so they
    # can later be stacked into one mortality plate.
    #############################################################################
    if (requireNamespace("patchwork", quietly = TRUE)) {
      library(patchwork)
      comp_dir <- file.path(fig_dir, "composite"); dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)
      cap_file <- file.path(comp_dir, "composite-captions.txt")
      # the typical female behind every prediction, at the top of the file
      cat("TYPICAL BREEDING FEMALE (covariates not on a figure's x-axis are held here)\n",
          "  Age ", ref$age, " years (median age of females in the nesting records); ",
          c("wild", "captive")[ref$wc + 1], "-hatched (the more common origin among them).\n",
          "  Not lead exposed (current BLL ", ref$bll, " \u03bcg/dL; 50 \u03bcg/dL where lead-exposed birds are shown); untreated.\n",
          "  Free-flying time: median of untreated wild bird-years in the last 5 years (scaled value ", round(ffd_free, 2), ").\n",
          "  Cumulative BLL: mean of breeding-female records (", round(cum_raw(ref$cum.sc)), " \u03bcg/dL, sum of annual peaks).\n",
          "  No HPAI outbreak unless shown; average individual (shared factor 0) and average year (year effects 0).\n",
          "  Bred before; nonbreeder last season; not chelated during nesting; both parents survive the attempt.\n",
          "  Blood-lead panels: same female, in ", yr_lab[nyr], ".\n",
          "  Intervals: posterior median and 95% equal-tailed credible interval. Effects drawn only if pd >= ", pd_plot, ".\n\n",
          sep = "", file = cap_file)
      pick <- function(...) { nm <- c(...); nm <- nm[nm %in% names(plots)]; if (length(nm)) nm[1] else NA }
      # Bold capital letter in the top-left corner of every panel, facets
      # included (A, B, C ... across the composite, row by row within a plot)
      label_panels <- function(p, start) {
        b <- ggplot_build(p); lay <- b$layout$layout
        lay <- lay[order(lay$ROW, lay$COL), , drop = FALSE]
        fv <- setdiff(names(lay), c("PANEL", "ROW", "COL", "SCALE_X", "SCALE_Y", "COORD"))
        df <- lay[, fv, drop = FALSE]; df$lab_ <- LETTERS[start - 1 + seq_len(nrow(lay))]
        # left edge of each panel in data units (-Inf is lost on a log axis)
        df$x_ <- vapply(seq_len(nrow(lay)), function(i) {
          sc <- b$layout$panel_scales_x[[lay$SCALE_X[i]]]
          if (sc$is_discrete()) -Inf else sc$trans$inverse(b$layout$panel_params[[as.integer(lay$PANEL[i])]]$x.range[1])
        }, 0)
        list(plot = p + geom_label(data = df, aes(x = x_, y = Inf, label = lab_), inherit.aes = FALSE,
                                   hjust = -0.2, vjust = 1.2, fontface = "bold", size = 5.5,
                                   label.size = 0, fill = scales::alpha("white", 0.8)),
             labs = df$lab_)
      }
      composite <- function(name, layout, panels, w, h, collect = FALSE, hide_legend = integer(0)) {
        panels <- panels[!is.na(panels)]
        if (length(panels) < 2) return(invisible(NULL))
        caps <- vapply(panels, function(n) { cp <- plots[[n]]$labels$caption; if (is.null(cp)) "" else gsub("\n", " ", cp) }, "")
        ps <- list(); lab_txt <- character(0); nxt <- 1
        for (n in panels) {
          lp <- label_panels(plots[[n]] + labs(caption = NULL), nxt)
          ps[[n]] <- lp$plot; nxt <- nxt + length(lp$labs)
          lab_txt <- c(lab_txt, if (length(lp$labs) > 1) paste0(lp$labs[1], "\u2013", tail(lp$labs, 1)) else lp$labs)
        }
        ps <- unname(ps)
        for (j in hide_legend)                                   # duplicate legend (survives guide collection)
          ps[[j]] <- ps[[j]] + guides(colour = "none", fill = "none", linetype = "none", alpha = "none") +
          theme(legend.position = "none")
        p <- layout(ps)
        if (collect) p <- p + plot_layout(guides = "collect") & theme(legend.position = "bottom")
        ggsave(file.path(comp_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
        cat(name, "\n", paste0("  (", lab_txt, ") ", panels, ": ", caps, collapse = "\n"),
            "\n\n", sep = "", file = cap_file, append = TRUE)
        comps[[name]] <<- p
        invisible(p)
      }
      comps <- list()
      # Fig 1: cumulative lead (top row: A lead mortality, B survival of
      # lead-exposed birds) over lead exposure and chelation (bottom row:
      # C lead mortality by treatment, D-E survival by exposure class).
      # Blood lead comes before chelation treatment.
      f1 <- c(pick("M5b_lead_death_by_cumulative_lead"), pick("M5c_survival_by_cumulative_lead"),
              pick("M2_lead_mortality_exposed"), pick("M1_survival_by_exposure", "M1_survival_by_BLL"))
      composite("Fig1_lead", function(ps) {
        if (length(ps) == 4) {
          # same cumulative-lead axis in A and B (union of their ranges)
          xr <- range(unlist(lapply(ps[1:2], function(q)
            ggplot_build(q)$layout$panel_scales_x[[1]]$range$range)))
          for (j in 1:2) ps[[j]] <- ps[[j]] + coord_cartesian(xlim = 10^xr)
        }
        if (length(ps) == 4)
          (ps[[1]] + ps[[2]] + plot_layout(widths = c(1, 1))) /    # A and B each half the row
          (ps[[3]] + ps[[4]] + plot_layout(widths = c(1, 2)))
        else wrap_plots(ps, ncol = 2) },
        f1, 12, 10, collect = TRUE, hide_legend = if (all(!is.na(f1))) 2 else integer(0))
      composite("Fig2_age_sex", function(ps) {
        if (length(ps) == 3) {   # B and C on the same survival axis, for comparison
          yr <- range(unlist(lapply(ps[2:3], function(q)
            ggplot_build(q)$layout$panel_scales_y[[1]]$range$range)))
          for (j in 2:3) ps[[j]] <- ps[[j]] + coord_cartesian(ylim = yr)
        }
        wrap_plots(ps, nrow = 1) },
        c(pick("M6b_other_mortality_by_age_sex"), pick("M6_survival_by_age_sex"),
          pick("M6c_survival_by_age_sex_with_lead")), 14, 5, collect = TRUE)
      composite("Fig3_hpai_free_flying", function(ps) wrap_plots(ps, widths = c(1.3, 1)),
                c(pick("M7_free_flying_time"), pick("M8_HPAI_outbreak")), 11, 5)
      composite("Fig4_year_effects", function(ps) wrap_plots(ps, ncol = 1, heights = c(2, 1)) &
                  coord_cartesian(xlim = range(yr_lab)),
                c(pick("M9_year_effects"), pick("R5_nest_success_by_year")), 8, 9)
      composite("Fig5_breeding", function(ps) {
        if (length(ps) == 4) (ps[[1]] + ps[[2]] + plot_layout(widths = c(2, 1))) /
          (ps[[3]] + ps[[4]] + plot_layout(widths = c(2, length(r4_q))))   # one R4 panel = 1/3 of the row
        else wrap_plots(ps, ncol = 2) },
        c(pick("R1_reproduction_by_BLL"), pick("R2_attempt_by_state"),
          pick("R3_reproduction_by_age"), pick("R4_experience_origin")), 13, 10.5, collect = TRUE)
      composite("Fig6_blood_lead", function(ps) wrap_plots(ps, ncol = 2),
                c(pick("B2_bll_by_age_sex"), pick("B4_bll_by_free_flying_time"),
                  pick("B5_bll_by_category"), pick("B6_population_bll_by_year")), 13, 10.5, collect = TRUE)
      cat("Wrote", length(comps), "composite figures to", comp_dir, "\n")
    } else cat("Composite figures skipped: install the patchwork package\n")
    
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
    
    key[intersect(c("curve_survival", "curve_cause", "curve_cum_survival", "survival_by_exposure", "cause_by_exposure"), names(key))]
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

## Threshold-only fits (current BLL acts only through exposure): compare
## exposure classes as points, dodged by fit, instead of flat curves.
sbe <- getc("survival_by_exposure"); cbe <- getc("cause_by_exposure")
cls_fit <- !is.null(sbe) && all(labels %in% sbe$fit)
dodge <- position_dodge(width = 0.5)
pts <- list(geom_errorbar(aes(ymin = lo95, ymax = hi95, colour = fit), width = 0.15, position = dodge),
            geom_point(aes(colour = fit), size = 2.5, position = dodge),
            scale_colour_manual(values = fit_pal, name = "Fit"))
if (cls_fit) {
  sbe$label <- factor(sbe$label, unique(sbe$label)); sbe$hpai <- factor(sbe$hpai, unique(sbe$hpai))
  plots$survival <- ggplot(sbe, aes(x = label, y = med)) + pts + facet_wrap(~hpai) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = "Annual survival", caption = "Typical breeding female. 95% intervals.") + thm
  cbe$label <- factor(cbe$label, unique(cbe$label))
  cbe$quantity <- factor(c(p_lead = "Lead", p_other = "Other causes")[cbe$quantity], c("Lead", "Other causes"))
  plots$mortality_by_cause <- ggplot(cbe, aes(x = label, y = med)) + pts +
    facet_wrap(~quantity, scales = "free_y") + expand_limits(y = 0) +
    labs(x = NULL, y = "Annual mortality probability", caption = "No HPAI; typical breeding female. 95% intervals.") + thm
} else {
  ## 1. Annual survival vs BLL, by treatment (no HPAI)
  d <- surv[surv$hpai == "No HPAI", ]
  d$group <- factor(d$group, c("Untreated", "Chelated"))
  plots$survival <- ggplot(d, aes(x = x)) + beyond + bands + facet_wrap(~group) + xax +
    geom_vline(xintercept = 27, linetype = "dashed") + coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Current blood lead (\u03bcg/dL)", y = "Annual survival",
         caption = "No HPAI; typical breeding female. 95% intervals.") + thm
  
  ## 2. Lead mortality probability vs BLL, by treatment (no HPAI)
  d <- cause[cause$quantity == "p_lead", ]
  d$treatment <- factor(d$treatment, c("Untreated", "Chelated"))
  plots$lead_death <- ggplot(d, aes(x = x)) + beyond + bands + facet_wrap(~treatment) + xax +
    geom_vline(xintercept = 27, linetype = "dashed") +
    labs(x = "Current blood lead (\u03bcg/dL)", y = "Annual lead mortality\nprobability",
         caption = "No HPAI; typical breeding female. 95% intervals.") + thm
  
  ## 3. Same, chelated and untreated together for each fit
  d$fit <- factor(d$fit, labels)
  plots$lead_death_by_fit <- ggplot(d, aes(x = x, colour = treatment, fill = treatment)) + beyond +
    geom_ribbon(aes(ymin = lo95, ymax = hi95), alpha = 0.15, colour = NA) +
    geom_line(aes(y = med), linewidth = 0.9) + facet_wrap(~fit) + xax +
    scale_colour_manual(values = c(Untreated = "#D55E00", Chelated = "#0072B2"), name = NULL) +
    scale_fill_manual(values = c(Untreated = "#D55E00", Chelated = "#0072B2"), name = NULL) +
    geom_vline(xintercept = 27, linetype = "dashed") +
    labs(x = "Current blood lead (\u03bcg/dL)", y = "Annual lead mortality\nprobability") + thm
}


## 4. Annual survival vs cumulative lead, by current BLL (rows: treatment)
if (!is.null(cums)) {
  cums$panel <- factor(cums$panel, unique(cums$panel))
  cums$group <- factor(cums$group, c("Untreated", "Chelated"))
  plots$survival_by_cumulative <- ggplot(cums, aes(x = x)) + bands +
    facet_grid(group ~ panel) + scale_x_log10() +
    labs(x = "Cumulative blood lead through last year\n(sum of annual peak BLLs, \u03bcg/dL)", y = "Annual survival",
         caption = "No HPAI; typical breeding female. 95% intervals.") + thm
}

for (nm in names(plots))
  ggsave(file.path(cmp_dir, paste0(nm, ".png")), plots[[nm]],
         width = if (nm %in% c("lead_death_by_fit", "survival_by_cumulative", "mortality_by_cause")) 10 else 8,
         height = if (nm == "survival_by_cumulative") 6 else 4.5, dpi = 300)
pdf(file.path(out_dir, paste0("compare-fits-", format(Sys.Date()), ".pdf")), width = 10, height = 5)
for (p in plots) print(p)
invisible(dev.off())
cat("Wrote", length(plots), "comparison figures to", cmp_dir, "\n")