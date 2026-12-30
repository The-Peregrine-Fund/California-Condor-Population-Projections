## =====================================================================
## When is it worth chelating a lead-exposed breeding female during the
## breeding season?
##
## Decision for one female who is lead exposed now and has an active nest:
##   chelate   -> lower lead hazard this year (HR = exp(-kappas[10])), but
##                lower nest survival for the rest of this attempt
##                (r.b.chel.E at the egg stage, r.b.chel.N at the nestling stage)
##   leave her -> full nest survival, but the untreated lead hazard; if she
##                dies during the attempt the nest also fails (r.b.par)
##
## Currency: expected number of female offspring she adds to the population
## (female young alive at the next breeding season) over the rest of her
## life, i.e. her reproductive value in female recruits:
##   value(d) = this season's female recruits(d)
##            + S(d) * sum_state P(state | d, survived) * V(age + 1, cum + BLL, state)
## V = expected future female recruits of a surviving female, simulated
## with the PVA (current management in later years, recurring HPAI).
## Net gain from chelating = value(chelate) - value(leave), per posterior draw.
##
## Outputs (outputs/pva/):
##   pva-chel-decision-<date>.csv  per age, cumulative-lead level and nest stage:
##                                 net gain (median, 80% interval), P(chelating is
##                                 better), and its parts (survival gain, season
##                                 cost, future value)
##   pva-chel-decision-<date>.pdf / .jpg (600 dpi)  the figure
## =====================================================================

pva_file <- NULL                        # path to pva.R; NULL = look in the working directory,
# then R/, then the folder above
dec_ages   <- seq(6, 24, by = 2) # ages of the female (years)
dec_cum_q  <- c(0.1, 0.5, 0.9)   # cumulative-lead levels: quantiles among breeding-age females now
bll_now    <- 50                 # her current BLL (lab, ug/dL): lead exposed (>= 27)
dec_draws  <- 300                # posterior draws
dec_K      <- 50                 # simulated females per state and draw (future value)
dec_years  <- 50                 # horizon for her future reproduction
dec_hpai_now <- 0                # 1 = the decision year is an HPAI outbreak year

## --- PVA set-up ----------------------------------------------------------
if (is.null(pva_file)) {
  cand <- c("pva.R", file.path("R", "pva.R"), file.path("..", "pva.R"))
  pva_file <- cand[file.exists(cand)][1]
  if (is.na(pva_file)) stop("pva.R not found; set pva_file at the top of this script")
}
cat("Using", normalizePath(pva_file), "\n")
src <- readLines(pva_file)
stop_at <- grep("^## >>> SETUP END", src)
if (length(stop_at) != 1) stop("marker '## >>> SETUP END' not found in ", pva_file)
eval(parse(text = src[seq_len(stop_at - 1)]), envir = globalenv())
scen <- modifyList(base, scenarios$no_releases)       # current management
n_d  <- min(dec_draws, length(par_list))
wc_ref <- if (!is.null(constl$r.wc)) round(mean(constl$r.wc)) else   # more common origin among breeders
  round(mean(init_pop$wc[init_pop$age >= 6]))
cum_lv <- quantile(init_pop$cum_bl[init_pop$age >= 6], dec_cum_q, names = FALSE)
cum_lab <- sprintf("%s cumulative lead (%.0f)", c("Low", "Median", "High")[seq_along(cum_lv)], cum_lv)
if (length(cum_lv) != 3) cum_lab <- sprintf("Cumulative lead %.0f", cum_lv)

# focal females this year: one row per age x cumulative lead
focal <- expand.grid(age = dec_ages, cum = seq_along(cum_lv))
mk_pop <- function(age, cum_bl, chel, rstate = 2, p) {
  d <- new_birds(length(age), age, wc_ref, p)
  d$ind_eff <- 0; d$e_bl <- 0; d$z <- 0; d$first <- FALSE   # a typical individual
  d$cum_bl <- cum_bl; d$bb <- 1; d$rstate <- rstate
  d$n_exp <- 1; d$pexp_prev <- 1; d$has_prev <- 1
  d$bl_prev <- (log(bll_now) - bl_center) / bl_scale
  d$chel <- chel; d$chel_b <- chel; d$pchel <- chel
  d
}

# nest survival pieces as in reproduce() (no year or individual deviation)
nest_p <- function(p, pop, cv, chR, par) {
  r <- p$r; bbx <- cc[pop$bb + 1]; wcx <- cc[pop$wc + 1]
  bl <- cv$bl - r_bl_ref; lagx <- pop$has_prev * (pop$bl_prev - r_bllag_ref)
  s_cov <- r$b.par * par + r$b.s.bl * bl + r$b.s.lag * lagx + r$b.s.bb * bbx + r$b.s.wc * wcx
  list(E = plogis(r$a.sE + r$b.chel.E * chR * scen$chel_repro + s_cov),
       N = plogis(r$a.sN + r$b.chel.N * chR * scen$chel_repro + s_cov),
       dep = plogis(r$a.dep))
}

# V: expected future female recruits of surviving females, by state, simulated
states <- c(failed = 2, young_died = 4, rearing = 5)
future_value <- function(p) {
  cells <- expand.grid(age = dec_ages + 1, cum = seq_along(cum_lv), state = states)
  idx   <- rep(seq_len(nrow(cells)), each = dec_K)
  pop <- mk_pop(cells$age[idx], cum_lv[cells$cum[idx]] + bll_now, 0, cells$state[idx], p)
  pop$id <- idx
  pop$first <- FALSE; pop$e_bl <- 0
  rec <- numeric(nrow(cells)); hpai_left <- 0
  for (t in seq_len(dec_years)) {
    if (!nrow(pop)) break
    start <- hpai_left == 0 && runif(1) < scen$p_hpai
    if (start) hpai_left <- scen$hpai_years
    hpai_on <- as.numeric(hpai_left > 0); hpai_left <- max(hpai_left - 1, 0)
    pop <- step_bll(p, pop, scen); cv <- covs(pop)
    if (reps_mvn) { e3 <- drop(rnorm(3) %*% p$eps_chol); eps <- e3[1:2]; er <- e3[3] }
    else { er <- rnorm(1, 0, p$r$sd.yr); eps <- drop(rnorm(2) %*% p$eps_chol) }
    rp  <- reproduce(p, pop, cv, scen, er)
    phi <- surv_prob(p, pop, cv, scen, eps, hpai_on)
    alive <- runif(nrow(pop)) < phi
    yg <- rp$young & (alive | !recruit_needs_mother)
    rec <- rec + tabulate(pop$id[yg], nbins = nrow(cells)) * omega   # expected female recruits
    pop$rstate <- rp$state; pop$bb <- rp$bb
    pop <- update_hist(pop)[alive, ]
  }
  cells$V <- rec / dec_K
  cells
}

one_draw <- function(i) {
  p <- par_list[[i]]
  Vt <- future_value(p)
  out <- list()
  for (d in 0:1) {                                    # 0 = leave, 1 = chelate
    pop <- mk_pop(focal$age, cum_lv[focal$cum], d, 2, p)
    pop$mu_bl <- log(bll_now)
    cv <- covs(pop)
    S  <- surv_prob(p, pop, cv, scen, c(0, 0), dec_hpai_now)        # her survival this year
    a  <- nest_p(p, pop, cv, d, 0); dd <- nest_p(p, pop, cv, d, 1)  # parent alive / dies
    for (stage in c("Egg", "Nestling")) {
      s_alive <- if (stage == "Egg") a$E * a$N else a$N             # chance the nest fledges
      s_dead  <- if (stage == "Egg") dd$E * dd$N else dd$N
      this_yr <- omega * a$dep * (S * s_alive + (1 - S) * s_dead * !recruit_needs_mother)
      key <- function(st) match(paste(focal$age + 1, focal$cum, st),
                                paste(Vt$age, Vt$cum, Vt$state))
      fut <- s_alive * a$dep * Vt$V[key(5)] + s_alive * (1 - a$dep) * Vt$V[key(4)] +
        (1 - s_alive) * Vt$V[key(2)]
      out[[paste(d, stage)]] <- data.frame(draw = i, decision = d, stage = stage,
                                           age = focal$age, cum = focal$cum, S = S, this_yr = this_yr, fut = fut,
                                           value = this_yr + S * fut,
                                           y_alive = omega * a$dep * s_alive,                            # season recruits if she lives
                                           y_dead  = omega * a$dep * s_dead * !recruit_needs_mother)     # ... if she dies (0 by default)
    }
  }
  do.call(rbind, out)
}

## --- Run -----------------------------------------------------------------
t0 <- Sys.time()
set.seed(2026)
if (use_cluster)   # Windows socket cluster: workers only have what pva.R exported at set-up
  clusterExport(cl, c("scen", "n_d", "wc_ref", "cum_lv", "focal", "mk_pop", "nest_p", "states",
                      "future_value", "one_draw", "dec_ages", "bll_now", "dec_K", "dec_years",
                      "dec_hpai_now"))
res <- do.call(rbind, par_apply(seq_len(n_d), one_draw))
if (use_cluster) stopCluster(cl)
cat("Run time:", format(Sys.time() - t0), "\n")

L <- res[res$decision == 0, ]; C <- res[res$decision == 1, ]
key <- function(x) paste(x$draw, x$stage, x$age, x$cum)
C <- C[match(key(L), key(C)), ]
# Break-even risk: chelate if her chance of dying this year WITHOUT treatment
# is above D*, where (value if left) = (value if chelated):
#   (1 - D) (Y_left + F_left) + D Y_dead_left = value_chelated
#   D* = (Y_left + F_left - value_chelated) / (Y_left + F_left - Y_dead_left)
# Dying untreated loses both her future and this season's nest (young need
# a surviving mother unless recruit_needs_mother = FALSE). value_chelated uses
# the model's survival of a chelated lead-exposed bird.
whole_L <- L$y_alive + L$fut
d_star  <- pmin(pmax((whole_L - C$value) / (whole_L - L$y_dead), 0), 1)
dd <- data.frame(stage = L$stage, age = L$age, cum = L$cum,
                 d_star = d_star,                        # break-even untreated death risk
                 d_model = 1 - L$S,                      # model's average untreated risk (exposed bird)
                 d_chel  = 1 - C$S,                      # model's risk if chelated
                 gain = C$value - L$value,              # net gain from chelating
                 surv_gain = C$S - L$S,                 # her survival this year
                 season_cost = L$this_yr - C$this_yr,   # this season's female recruits lost
                 fut_value = L$fut)                     # future value if she survives (left)
q <- function(x, pr) quantile(x, pr, names = FALSE)
summ <- do.call(rbind, lapply(split(dd, list(dd$stage, dd$age, dd$cum), drop = TRUE), function(x)
  data.frame(stage = x$stage[1], age = x$age[1], cum_level = cum_lab[x$cum[1]],
             cum_bll = cum_lv[x$cum[1]],
             d_star_med = median(x$d_star), d_star_lo80 = q(x$d_star, 0.1), d_star_hi80 = q(x$d_star, 0.9),
             d_model_med = median(x$d_model), d_chel_med = median(x$d_chel),
             gain_med = median(x$gain), gain_lo80 = q(x$gain, 0.1), gain_hi80 = q(x$gain, 0.9),
             p_chel_better = mean(x$gain > 0),
             surv_gain_med = median(x$surv_gain), season_cost_med = median(x$season_cost),
             fut_value_med = median(x$fut_value))))
summ$cum_level <- factor(summ$cum_level, cum_lab)
summ$stage <- factor(summ$stage, c("Egg", "Nestling"), c("Decision at the egg stage", "Decision at the nestling stage"))
summ <- summ[order(summ$stage, summ$cum_level, summ$age), ]
write.csv(summ, file.path(out_dir, paste0("pva-chel-decision-", run_tag, ".csv")), row.names = FALSE)
cat("\nBreak-even risk of dying this year if NOT chelated (median): chelate above this\n")
print(reshape(transform(summ[, c("stage", "cum_level", "age", "d_star_med")], d_star_med = round(d_star_med, 2)),
              idvar = c("stage", "cum_level"), timevar = "age", direction = "wide"), row.names = FALSE)
cat("\nModel's average risk for a lead-exposed bird: untreated", round(median(summ$d_model_med), 3),
    "| chelated", round(median(summ$d_chel_med), 3), "\n")

## --- Figure ----------------------------------------------------------------
library(ggplot2)
pal_cum <- setNames(c("#56B4E9", "#E69F00", "#B2182B")[seq_along(cum_lab)], cum_lab)
thm_d <- theme_bw(base_size = 13) + theme(panel.grid.minor = element_blank())
max_breed <- max(repro.meta$age - 1, na.rm = TRUE)   # oldest breeding female in the data

pA <- ggplot(summ, aes(age, d_star_med, colour = cum_level, fill = cum_level)) +
  annotate("rect", xmin = max_breed, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
  geom_ribbon(aes(ymin = d_star_lo80, ymax = d_star_hi80), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  geom_line(aes(y = d_model_med), linetype = "dashed", linewidth = 0.7) +   # typical exposed bird
  facet_wrap(~stage) +
  scale_colour_manual(values = pal_cum, name = NULL) + scale_fill_manual(values = pal_cum, name = NULL) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  expand_limits(y = 0) +
  labs(x = "Age of the female (years)",
       y = "Her risk of dying this year if not\nchelated, above which chelating pays") +
  thm_d + theme(legend.position = "bottom")

pB <- ggplot(summ, aes(factor(age), cum_level, fill = d_star_med)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = paste0(round(100 * d_star_med), "%")), size = 3.2) +
  facet_wrap(~stage) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08519C", limits = c(0, NA),
                      labels = function(x) paste0(round(100 * x), "%"), name = "Break-even\nrisk") +
  labs(x = "Age of the female (years)", y = NULL) + thm_d

cap_d <- paste0("A lead-exposed breeding female with an active nest. Chelating during the breeding season pays off when her risk of dying this year ",
                "without treatment is above the break-even risk shown; dying untreated loses both her future reproduction and this season's nest. ",
                "Value = expected female offspring recruited over her remaining life (this season's young plus her future reproduction, simulated ",
                dec_years, " years ahead under current management with recurring HPAI). Chelation lowers nest survival for the rest of the attempt, ",
                "and a chelated bird keeps the model's risk for a chelated lead-exposed bird. ",
                "A: median and 80% interval; dashed lines: the model's average risk for an untreated lead-exposed bird (all BLLs above 27 \u03bcg/dL), for comparison. ",
                "B: median break-even risk. ",
                n_d, " posterior draws. Shading in A: ages beyond the oldest breeding female in the data (age effects held there).")
out_pdf <- file.path(out_dir, paste0("pva-chel-decision-", run_tag, ".pdf"))
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_all <- (pA / pB) + plot_layout(heights = c(1.3, 1)) +
    plot_annotation(tag_levels = "A", caption = paste(strwrap(cap_d, 190), collapse = "\n")) &
    theme(plot.tag = element_text(face = "bold"))
  ggsave(out_pdf, p_all, width = 12, height = 10,
         device = if (capabilities("cairo")) cairo_pdf else "pdf")   # cairo keeps the micro sign
  ggsave(sub("\\.pdf$", ".jpg", out_pdf), p_all, width = 12, height = 10, dpi = 600,
         device = "jpeg", quality = 95)
} else {
  pdf(out_pdf, width = 12, height = 5.5); print(pA); print(pB); dev.off()
}
cat("Wrote", out_pdf, "and a 600-dpi JPEG\n")