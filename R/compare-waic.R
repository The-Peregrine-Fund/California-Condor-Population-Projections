#############################################################################
# WAIC comparison between fits (e.g. the final model and a null model)
#
# Two versions of WAIC are reported for each fit:
#   1. By submodel, from the monitored log-likelihoods: mortality
#      (logProb_y, one term per bird) and reproduction (logProb_r.y10, one
#      term per female-season). WAIC is computed across all chains, and the
#      difference between fits gets a standard error from the pointwise terms
#      (both fits must use the same birds and female-seasons).
#   2. NIMBLE's WAIC over all data nodes (blood lead tests, mortality and
#      reproduction together), computed by NIMBLE within each chain; shown
#      as the mean across chains, with the range.
#
# Notes for interpreting:
#  - Lower WAIC = better expected out-of-sample fit. A difference smaller
#    than about 2 SE of the difference is not clear support for either fit.
#  - Both are conditional WAIC: the log-likelihoods condition on each bird's
#    latent BLL and factor score (individual random effects), so they
#    measure fit for the same birds, not for new birds.
#  - weight: WAIC weight of each fit within a component, exp(-dWAIC/2)
#    normalised to sum to 1 (dWAIC from the lowest WAIC). The weight for
#    the NIMBLE all-data row ignores its large between-chain noise.
#  - n_pwaic_gt_0.4: terms with p_waic > 0.4, where the WAIC approximation
#    can be unreliable (Vehtari et al. 2017); many such terms -> treat the
#    WAIC values as approximate.
#  - Compare fits that use exactly the same data. The script checks that the
#    pointwise terms match by name and count.
#
# Run from the project folder. Outputs: outputs/checks/waic-comparison-<date>.csv
#############################################################################

fits <- c(
  final = "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-2026-12-10.rdata",
  null  = "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-null-2026-12-15.rdata"
)
ref     <- "final"            # differences are reported relative to this fit
out_dir <- "outputs/checks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# pointwise WAIC terms from a matrix of log-likelihood draws (draws x terms)
waic_terms <- function(ll) {
  m <- apply(ll, 2, max, na.rm = TRUE)
  lppd <- m + log(colMeans(exp(sweep(ll, 2, m)), na.rm = TRUE))   # log mean likelihood, stable
  pw   <- apply(ll, 2, var, na.rm = TRUE)
  data.frame(term = colnames(ll), lppd = lppd, p_waic = pw, waic = -2 * (lppd - pw),
             row.names = NULL)
}

# chains from a saved `post`: either a list of chain results (each with
# $samples and $WAIC, as from parLapply) or a single runMCMC result
get_chains <- function(post) {
  if (!is.null(post$samples)) {
    s <- post$samples
    ch <- if (inherits(s, "mcmc.list") || (is.list(s) && !is.matrix(s))) as.list(s) else list(s)
    return(list(samples = lapply(ch, as.matrix), waic = post$WAIC$WAIC %||% post$WAICdetails$WAIC %||% NA))
  }
  ok <- vapply(post, function(p) is.list(p) && !is.null(p$samples), TRUE)
  if (!any(ok)) stop("can't find posterior samples in `post`")
  list(samples = lapply(post[ok], function(p) as.matrix(p$samples)),
       waic = unlist(lapply(post[ok], function(p) p$WAIC$WAIC %||% p$WAICdetails$WAIC %||% NA)))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
comps <- c(mortality = "^logProb_y\\[", reproduction = "^logProb_r\\.y10\\[")

pointwise <- list(); nimble_waic <- list()
for (nm in names(fits)) {
  e <- new.env(); load(fits[[nm]], envir = e)
  if (is.null(e$post)) stop(fits[[nm]], " has no object `post`")
  ch <- get_chains(e$post); rm(e); invisible(gc())
  pw <- list()
  for (comp in names(comps)) {
    # keep only the log-likelihood columns (saves memory); same columns in every chain
    cols <- Reduce(intersect, lapply(ch$samples, function(m) grep(comps[[comp]], colnames(m), value = TRUE)))
    if (!length(cols)) { message(nm, ": ", comp, " log-likelihood not monitored; skipped"); next }
    ll <- do.call(rbind, lapply(ch$samples, function(m) m[, cols, drop = FALSE]))
    ll <- ll[, colSums(ll != 0, na.rm = TRUE) > 0, drop = FALSE]   # one term per node (others are 0)
    nna <- sum(!is.finite(ll) & !is.infinite(ll))
    if (nna) message(nm, ": ", comp, ": ", nna, " NA/NaN log-likelihood values (",
                     sum(colSums(is.na(ll)) > 0), " terms); those draws are skipped for those terms")
    pw[[comp]] <- waic_terms(ll)
    nf <- sum(!is.finite(pw[[comp]]$waic))
    if (nf) message(nm, ": ", comp, ": ", nf, " terms with non-finite WAIC (e.g. log-likelihood -Inf in all draws)")
  }
  pointwise[[nm]] <- pw
  nimble_waic[[nm]] <- ch$waic                              # NIMBLE's all-data WAIC, per chain
  cat(nm, ": ", sum(vapply(ch$samples, nrow, 1)), " draws from ", length(ch$samples), " chain(s); ",
      paste(names(pw), vapply(pw, nrow, 1), "terms", collapse = ", "), "\n", sep = "")
  rm(ch); invisible(gc())
}

## ---- 1. by submodel ----------------------------------------------------
rows <- list()
for (comp in c("mortality", "reproduction")) {
  r0 <- pointwise[[ref]][[comp]]
  for (nm in names(fits)) {
    r <- pointwise[[nm]][[comp]]
    if (is.null(r)) next
    d_waic <- d_se <- NA
    if (nm != ref && !is.null(r0)) {
      t1 <- as.character(r$term); t0 <- as.character(r0$term)
      common <- intersect(t1, t0)
      if (!identical(t1, t0))
        warning(comp, ": ", nm, " has ", length(t1), " terms and ", ref, " has ", length(t0),
                "; ", length(common), " in common. Difference uses the common terms only.")
      dd <- r$waic[match(common, t1)] - r0$waic[match(common, t0)]
      bad <- !is.finite(dd)
      if (any(bad)) warning(comp, ": ", sum(bad), " terms with non-finite WAIC dropped from the difference")
      dd <- dd[!bad]
      if (length(dd) > 1) { d_waic <- sum(dd); d_se <- sqrt(length(dd) * var(dd)) }
    }
    rows[[length(rows) + 1]] <- data.frame(
      component = comp, fit = nm, n_terms = nrow(r),
      n_pwaic_gt_0.4 = sum(r$p_waic > 0.4, na.rm = TRUE),
      lppd = sum(r$lppd[is.finite(r$waic)]), p_waic = sum(r$p_waic[is.finite(r$waic)]),
      WAIC = sum(r$waic[is.finite(r$waic)]),
      dWAIC_vs_ref = d_waic, se_dWAIC = d_se)
  }
}
tab <- do.call(rbind, rows)
# both submodels together (when both are available for every fit)
both <- do.call(rbind, lapply(names(fits), function(nm) {
  p <- pointwise[[nm]]; if (length(p) < 2) return(NULL)
  r <- rbind(p$mortality, p$reproduction)
  r0 <- rbind(pointwise[[ref]]$mortality, pointwise[[ref]]$reproduction)
  t1 <- paste(c(rep("m", nrow(p$mortality)), rep("r", nrow(p$reproduction))), r$term)
  t0 <- paste(c(rep("m", nrow(pointwise[[ref]]$mortality)), rep("r", nrow(pointwise[[ref]]$reproduction))), r0$term)
  common <- intersect(t1, t0)
  dd <- if (nm != ref) r$waic[match(common, t1)] - r0$waic[match(common, t0)] else NULL
  dd <- dd[is.finite(dd)]
  f <- is.finite(r$waic)
  data.frame(component = "mortality + reproduction", fit = nm, n_terms = nrow(r),
             n_pwaic_gt_0.4 = sum(r$p_waic > 0.4, na.rm = TRUE),
             lppd = sum(r$lppd[f]), p_waic = sum(r$p_waic[f]), WAIC = sum(r$waic[f]),
             dWAIC_vs_ref = if (length(dd)) sum(dd) else NA,
             se_dWAIC = if (length(dd)) sqrt(length(dd) * var(dd)) else NA)
}))
tab <- rbind(tab, both)

## ---- 2. NIMBLE all-data WAIC --------------------------------------------
nw <- do.call(rbind, lapply(names(fits), function(nm) {
  w <- nimble_waic[[nm]]
  data.frame(component = "all data (NIMBLE, mean over chains)", fit = nm, n_terms = NA, n_pwaic_gt_0.4 = NA,
             lppd = NA, p_waic = NA, WAIC = if (all(is.na(w))) NA else mean(w, na.rm = TRUE),
             dWAIC_vs_ref = NA, se_dWAIC = NA,
             chain_range = if (all(is.na(w))) NA else paste(round(range(w, na.rm = TRUE), 1), collapse = " to "))
}))
nw$dWAIC_vs_ref <- nw$WAIC - nw$WAIC[nw$fit == ref]
nw$dWAIC_vs_ref[nw$fit == ref] <- NA
tab$chain_range <- NA
tab <- rbind(tab, nw)

# WAIC weights within each component: exp(-dWAIC/2) / sum, dWAIC from the
# lowest WAIC in that component (as Akaike weights; McElreath 2020)
tab$weight <- ave(tab$WAIC, tab$component, FUN = function(w) {
  if (all(is.na(w))) return(rep(NA, length(w)))
  d <- w - min(w, na.rm = TRUE); x <- exp(-d / 2); x / sum(x, na.rm = TRUE) })
num <- c("lppd", "p_waic", "WAIC", "dWAIC_vs_ref", "se_dWAIC")
tab[num] <- lapply(tab[num], round, 1)
tab$weight <- signif(tab$weight, 3)
options(width = 160)
cat("\nWAIC comparison (differences relative to '", ref, "'; negative = lower WAIC than ", ref, ")\n", sep = "")
print(tab, row.names = FALSE)
write.csv(tab, file.path(out_dir, paste0("waic-comparison-", format(Sys.Date()), ".csv")), row.names = FALSE)
cat("\nSaved to", out_dir, "\n")