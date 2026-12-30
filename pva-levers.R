## =====================================================================
## Two-lever PVA: is it better to cut lead EXPOSURE or lead MORTALITY
## given exposure?
##
## Runs the PVA set-up in pva.R (everything above "## >>> SETUP END"), then a
## grid of scenarios without releases, current management otherwise:
##   x: exposure reduction  = share of bird-years with no lead encounter
##      (background BLL that year: not exposed, no added cumulative lead,
##      not chelated, no BLL effect on breeding)          -> exp_keep = 1 - x
##   y: reduction in P(die of lead | lead exposed)        -> lead_death_keep = 1 - y
## In one year the two levers cut lead deaths by the same proportion; any
## difference in growth comes from what exposure does beyond death:
## cumulative lead (later lead mortality), chelation (captivity, nestling
## losses) and lower breeding attempts at high BLL.
##
## The grid is run with recurring HPAI (as in the main PVA, top row), with
## recurring HPAI plus vaccination (lev_hpai_vax, middle row) and without
## HPAI (lev_hpai_free, bottom row), to show where lambda = 1 would lie as
## HPAI is managed.
##
## Outputs (outputs/pva/):
##   pva-levers-<date>.csv   one row per grid cell and HPAI setting: lambda,
##                           females, P(qe), realised exposure, lead deaths,
##                           chelations
##   pva-levers-<date>.rds   the same plus settings
##   pva-levers-<date>.pdf   Fig: per HPAI setting, (A) lambda over both
##                           levers, (B) each lever alone
##   pva-levers-<date>.jpg   the same figure, 600 dpi
##
## Run like pva.R (same fit_file). Edit the settings below.
## =====================================================================

pva_file <- NULL                        # path to pva.R; NULL = look in the working directory,
# then R/, then the folder above
lev_levels    <- seq(0, 1, by = 0.2)    # reductions tried for each lever (0 = as now)
lev_reps      <- 200                    # replicates per grid cell (main PVA: 1000)
lev_hpai_vax  <- TRUE                   # also run with recurring HPAI + vaccination (middle row)
lev_vax_scen  <- "hpai_vax_high"        # which vaccination scenario from pva.R to use
lev_hpai_free <- TRUE                   # also run the grid without HPAI (bottom row)
# each extra row adds the run time of one grid

## --- PVA set-up (pva.R up to the marker) -------------------------------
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
if (!all(c("exp_keep", "lead_death_keep") %in% names(base)))
  stop("pva.R is an older version without exp_keep / lead_death_keep")
n_rep <- min(lev_reps, length(par_list))   # simulate_scenario() reads n_rep
if (exists("cl") && use_cluster) clusterExport(cl, "n_rep")

## --- Grid --------------------------------------------------------------
grid <- expand.grid(exp_red = lev_levels, death_red = lev_levels)
hpai_sets <- list("Recurring HPAI" = modifyList(base, scenarios$no_releases))
if (lev_hpai_vax) {
  if (is.null(scenarios[[lev_vax_scen]])) stop("scenario '", lev_vax_scen, "' not found in pva.R")
  vs <- modifyList(base, modifyList(scenarios$no_releases, scenarios[[lev_vax_scen]]))
  hpai_sets[["Recurring HPAI + vaccination"]] <- vs
  vax_txt <- sprintf("Vaccination: %.0f%% of birds protected when an outbreak reaches them, %.0f%% efficacy against death (%s).",
                     100 * vs$vax_cov, 100 * vs$vax_ve, lev_vax_scen)
}
if (lev_hpai_free)
  hpai_sets[["No HPAI"]] <- modifyList(base, modifyList(scenarios$no_releases, scenarios$hpai_free))

run_grid <- function(ref, hpai_lab) {
  out <- lapply(seq_len(nrow(grid)), function(i) {
    scen <- modifyList(ref, list(exp_keep = 1 - grid$exp_red[i],
                                 lead_death_keep = 1 - grid$death_red[i]))
    cat(sprintf("%s, cell %d/%d: exposure -%3.0f%%, lead mortality given exposure -%3.0f%%\n",
                hpai_lab, i, nrow(grid), 100 * grid$exp_red[i], 100 * grid$death_red[i]))
    set.seed(2026)    # same random numbers in every cell: differences come from the levers
    R <- simulate_scenario(scen)
    x <- summarise_scenario(R, scen)
    yr <- 2:(n_years + 1)
    bird_yrs <- sum(R[, yr - 1, "N"])                       # alive at the start of each year
    data.frame(hpai = hpai_lab, exp_red = grid$exp_red[i], death_red = grid$death_red[i],
               lambda      = exp(median(x$log_lambda)),
               lambda_lo80 = exp(quantile(x$log_lambda, 0.1, names = FALSE)),
               lambda_hi80 = exp(quantile(x$log_lambda, 0.9, names = FALSE)),
               N_final     = x$N_q[2, n_years + 1],
               P_qe        = x$p_qe[n_years + 1],
               p_exposed   = sum(R[, yr, "exp_sum"]) / bird_yrs,   # per bird-year
               p_lead_death = sum(R[, yr, "d_lead"]) / bird_yrs,
               chel_per_bird_yr = sum(R[, yr, "chelated"]) / bird_yrs)
  })
  out <- do.call(rbind, out)
  # realised reductions relative to current conditions (0, 0) of this HPAI setting
  r0 <- out[out$exp_red == 0 & out$death_red == 0, ]
  out$exp_red_realised        <- 1 - out$p_exposed / r0$p_exposed
  out$lead_death_red_realised <- 1 - out$p_lead_death / r0$p_lead_death
  out
}

t0 <- Sys.time()
lev <- do.call(rbind, lapply(names(hpai_sets), function(h) run_grid(hpai_sets[[h]], h)))
lev$hpai <- factor(lev$hpai, names(hpai_sets))
if (use_cluster) stopCluster(cl)
cat("Run time:", format(Sys.time() - t0), "\n")

## --- What chelation can do on the y-axis --------------------------------
# Current management chelates a share p_chel_high of lead-exposed birds.
# Treating every exposed bird would cut P(die | exposed) by
#   1 - HR / ((1 - p) + p HR),  HR = exp(-kappas[10]) (chelated vs untreated)
k10 <- post[draw_idx[seq_len(n_rep)], "kappas[10]"]
hr  <- exp(-k10); pch <- base$p_chel_high
chel_max  <- 1 - hr / ((1 - pch) + pch * hr)
chel_band <- quantile(chel_max, c(0.025, 0.5, 0.975), names = FALSE)
cat(sprintf("Treating all lead-exposed birds (now %.0f%%) would cut P(die | exposed) by %.0f%% (95%% CrI %.0f%% to %.0f%%)\n",
            100 * pch, 100 * chel_band[2], 100 * chel_band[1], 100 * chel_band[3]))

# Highest lambda per HPAI setting, and whether lambda = 1 is reached
lam_max <- do.call(rbind, lapply(split(lev, lev$hpai), function(d) d[which.max(d$lambda), ]))
lam_max$reaches_1 <- lam_max$lambda >= 1
cat("\nHighest lambda in each grid:\n")
print(lam_max[, c("hpai", "exp_red", "death_red", "lambda", "lambda_lo80", "lambda_hi80")], row.names = FALSE)

write.csv(lev, file.path(out_dir, paste0("pva-levers-", run_tag, ".csv")), row.names = FALSE)
saveRDS(list(levers = lev, chel_band = chel_band, lambda_max = lam_max,
             settings = list(lev_levels = lev_levels, n_rep = n_rep, n_years = n_years,
                             p_chel_high = pch, hpai_sets = names(hpai_sets),
                             fit_file = fit_file)),
        file.path(out_dir, paste0("pva-levers-", run_tag, ".rds")))

## --- Figure --------------------------------------------------------------
library(ggplot2)
pal_lev <- c(Exposure = "#D55E00", "Mortality given exposure" = "#0072B2")
thm_lev <- theme_bw(base_size = 13) + theme(panel.grid.minor = element_blank())
lam_lim <- range(lev$lambda)                       # one colour scale for every panel
step    <- 0.01                                    # contour spacing
brks    <- seq(floor(lam_lim[1] / step) * step, ceiling(lam_lim[2] / step) * step, by = step)
brks    <- brks[abs(brks - 1) > 1e-9]              # lambda = 1 drawn separately (bold)

# labels for the contour lines: one per level, at the middle of its longest piece
contour_labels <- function(p) {
  cd <- suppressWarnings(ggplot_build(p)$data)   # a panel may cross no contour level
  cd <- cd[[which(vapply(cd, function(d) all(c("level", "piece") %in% names(d)), TRUE))[1]]]
  if (is.null(cd) || !nrow(cd)) return(NULL)
  do.call(rbind, lapply(split(cd, cd$level), function(d) {
    pc <- names(which.max(table(d$piece))); d <- d[d$piece == pc, ]
    d[ceiling(nrow(d) / 2), c("x", "y", "level")]
  }))
}

make_panels <- function(d, h) {
  lm_h <- lam_max[lam_max$hpai == h, ]
  pA <- ggplot(d, aes(100 * exp_red, 100 * death_red)) +
    geom_raster(aes(fill = lambda), interpolate = TRUE) +
    geom_contour(aes(z = lambda), colour = "grey30", linewidth = 0.3, breaks = brks)
  lab <- contour_labels(pA)
  if (!is.null(lab))
    pA <- pA + geom_label(data = lab, aes(x, y, label = sprintf("%.2f", level)), inherit.aes = FALSE,
                          size = 3, label.size = 0, label.padding = unit(0.1, "lines"),
                          fill = scales::alpha("white", 0.75))
  if (lm_h$reaches_1)
    pA <- pA + geom_contour(aes(z = lambda), colour = "black", linewidth = 1.1, breaks = 1)
  else                                             # say so on the panel
    pA <- pA + annotate("label", x = 98, y = 97, hjust = 1, vjust = 1, size = 3.2,
                        label.size = 0, fill = scales::alpha("white", 0.8),
                        label = sprintf("lambda = 1 not reached (max %.3f)", lm_h$lambda))
  pA <- pA +
    annotate("segment", x = 0, xend = 100, y = 100 * chel_band[3], yend = 100 * chel_band[3],
             colour = pal_lev[2], linetype = "dashed") +
    annotate("text", x = 98, y = 100 * chel_band[3] + 2, hjust = 1, vjust = 0, size = 3.2,
             colour = pal_lev[2], label = "Treating every lead-exposed bird (upper 95% CrI)") +
    annotate("point", x = 0, y = 0, size = 3.5, shape = 21, fill = "white") +
    annotate("text", x = 2, y = 3, hjust = 0, vjust = 0, size = 3.2, label = "Current") +
    scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 1,
                         limits = lam_lim, name = expression(lambda)) +
    coord_equal(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    labs(x = "Reduction in lead exposure (%)",
         y = "Reduction in lead mortality\ngiven exposure (%)", title = h) + thm_lev
  
  edge <- rbind(transform(d[d$death_red == 0, ], lever = "Exposure", red = exp_red),
                transform(d[d$exp_red == 0, ], lever = "Mortality given exposure", red = death_red))
  pB <- ggplot(edge, aes(100 * red, lambda, colour = lever, fill = lever)) +
    annotate("rect", xmin = 0, xmax = 100 * chel_band[3], ymin = -Inf, ymax = Inf,
             fill = pal_lev[2], alpha = 0.08) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    geom_ribbon(aes(ymin = lambda_lo80, ymax = lambda_hi80), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1) + geom_point(size = 2) +
    scale_colour_manual(values = pal_lev, name = "Lever reduced") +
    scale_fill_manual(values = pal_lev, name = "Lever reduced") +
    coord_cartesian(ylim = range(c(lev$lambda_lo80, lev$lambda_hi80, 1))) +  # same axis in every row
    labs(x = "Reduction (%)", y = expression("Population growth rate ("*lambda*")"), title = h) +
    thm_lev + theme(legend.position = "bottom")
  list(A = pA, B = pB)
}
panels <- lapply(levels(lev$hpai), function(h) make_panels(lev[lev$hpai == h, ], h))

max_txt <- paste(sprintf("%s: highest lambda %.3f%s", lam_max$hpai, lam_max$lambda,
                         ifelse(lam_max$reaches_1, " (lambda = 1 reached, bold contour)", " (lambda = 1 not reached)")),
                 collapse = "\n")
cap_lev <- paste0("No releases, current management otherwise (chelation of ", round(100 * pch),
                  "% of lead-exposed birds). ", n_rep, " replicates per cell, ", n_years,
                  " years; lambda = median growth rate; B: median and 80% interval.\n",
                  "Exposure reduction: that share of bird-years has no lead encounter (background BLL). ",
                  "Dashed line and shaded band: what treating every lead-exposed bird could add.",
                  if (lev_hpai_vax) paste0("\n", vax_txt), "\n", max_txt, ".")

out_pdf <- file.path(out_dir, paste0("pva-levers-", run_tag, ".pdf"))
n_row   <- length(panels)
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  rows  <- lapply(panels, function(p) (p$A | p$B) + plot_layout(widths = c(1.1, 1)))
  p_all <- wrap_plots(rows, ncol = 1) + plot_layout(guides = "collect") +   # one legend per scale
    plot_annotation(tag_levels = "A", caption = cap_lev) &
    theme(plot.tag = element_text(face = "bold"), legend.position = "right")
  ggsave(out_pdf, p_all, width = 13, height = 0.5 + 5.8 * n_row)
  ggsave(sub("\\.pdf$", ".jpg", out_pdf), p_all, width = 13, height = 0.5 + 5.8 * n_row,
         dpi = 600, device = "jpeg", quality = 95)
} else {
  pdf(out_pdf, width = 7, height = 6)
  for (p in panels) { print(p$A); print(p$B) }
  dev.off()
  for (k in seq_along(panels)) for (nm in c("A", "B"))
    ggsave(sub("\\.pdf$", sprintf("-%d%s.jpg", k, nm), out_pdf), panels[[k]][[nm]],
           width = 7, height = 6, dpi = 600, device = "jpeg", quality = 95)
}
cat("Wrote", out_pdf, "and a 600-dpi JPEG\n")

# Plain-language summary for the text
cat("\nLambda, each lever alone:\n")
for (h in levels(lev$hpai)) {
  d <- lev[lev$hpai == h, ]
  e <- rbind(data.frame(lever = "Exposure", red = d$exp_red[d$death_red == 0],
                        lambda = d$lambda[d$death_red == 0]),
             data.frame(lever = "Mortality given exposure", red = d$death_red[d$exp_red == 0],
                        lambda = d$lambda[d$exp_red == 0]))
  cat("\n", h, "\n", sep = ""); print(e, row.names = FALSE)
}