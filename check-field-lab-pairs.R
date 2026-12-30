#############################################################################
# Field-test calibration from lab and field tests taken close in time
#
# The model ties each year's highest field test and highest lab test to the
# same latent peak BLL, but the two often come from different events in the
# year, which flattens the fitted calibration curve. This script pairs each
# lab test with the nearest field test of the same bird within a window
# (same day, 7 days, 14 days), fits the model's calibration curve to those
# pairs (censored readings included), and prints priors to use in the model:
#
#   log field = log(27) - log.bias + beta.f * (1 - exp(-gamma.f * (log lab - log(27)))) / gamma.f
#
# Uses the raw data file from prepare-data.R. Run from the project folder.
# Output: figs/field-lab-pairs.png, outputs/field-lab-pairs.csv,
#         outputs/field-calibration-fits.csv
#############################################################################
library(readxl)
library(ggplot2)

raw_file <- "data/draft_PVA_data._07.07.25_PB_data_updated_3.26.26.xlsx"   # as in prepare-data.R
windows  <- c(0, 7, 14)        # days between lab and field test
use_win  <- 14                 # window used for the priors
fit_file <- NULL               # optional: a fit, to overlay its calibration curve
                               # e.g. "outputs/fits/integrated-...rdata"
dir.create("figs", showWarnings = FALSE); dir.create("outputs", showWarnings = FALSE)

#############################################################################
# 1. Read the tests (same cleaning as prepare-data.R)
#############################################################################
df <- read_excel(raw_file, sheet = "all.data",
                 na = c("#N/A", "n/a", "N/A", "", "NA", "-"),
                 col_types = c(rep("guess", 30), "text", "guess"))
df <- df[!is.na(df$Studbook) & !is.na(df$event.date), ]

esa <- df$`ESA 1 ug/dl`
field <- suppressWarnings(as.numeric(esa))
field_cens <- ifelse(esa %in% c(">65", ">65.0", ">65.00", "Hi", "HI", "High", "F", "Fail"), "high",
              ifelse(esa %in% c("<65", "LO", "low", "Low", 'low""'), "low", NA))
lab <- suppressWarnings(as.numeric(df$`Lab ug/dl`))

tests <- data.frame(bird = df$Studbook, date = as.Date(df$event.date),
                    field = field, field_cens = field_cens, lab = lab)
fld <- tests[!is.na(tests$field) | !is.na(tests$field_cens), c("bird", "date", "field", "field_cens")]
lb  <- tests[!is.na(tests$lab) & tests$lab > 0, c("bird", "date", "lab")]
cat("Lab tests:", nrow(lb), "  Field tests:", nrow(fld), "\n")

#############################################################################
# 2. Pair each lab test with the nearest field test of the same bird
#############################################################################
pair_tests <- function(lb, fld, max_days) {
  out <- lapply(seq_len(nrow(lb)), function(k) {
    f <- fld[fld$bird == lb$bird[k], ]
    if (!nrow(f)) return(NULL)
    dd <- abs(as.numeric(f$date - lb$date[k]))
    j <- which(dd <= max_days)
    if (!length(j)) return(NULL)
    j <- j[which.min(dd[j])]
    data.frame(bird = lb$bird[k], lab_date = lb$date[k], lab = lb$lab[k],
               field = f$field[j], field_cens = f$field_cens[j], days = dd[j])
  })
  do.call(rbind, out)
}
pairs <- do.call(rbind, lapply(windows, function(w) cbind(window = w, pair_tests(lb, fld, w))))
write.csv(pairs, "outputs/field-lab-pairs.csv", row.names = FALSE)

cat("\nLab tests with a field test within each window:\n")
print(data.frame(window_days = windows,
                 pairs = sapply(windows, function(w) sum(pairs$window == w)),
                 share_of_lab_tests = round(sapply(windows, function(w) sum(pairs$window == w) / nrow(lb)), 2),
                 censored_high = sapply(windows, function(w) sum(pairs$window == w & pairs$field_cens %in% "high"))))

#############################################################################
# 3. Fit the calibration curve to the paired tests
# Censored (Tobit) likelihood on the log scale: field values are normal
# around the curve; readings above the field range (>65) count as
# P(reading > 65) and readings below it as P(reading < 3.3).
#############################################################################
lt <- log(27)
hi_lim <- 65; lo_lim <- 3.3       # field kit limits (ug/dL)
cal <- function(loglab, lbias, lbeta, lgamma) {
  b <- exp(lbeta); g <- exp(lgamma)
  lt - lbias + b * (1 - exp(-g * (loglab - lt))) / g
}
fit_one <- function(w) {
  d <- pairs[pairs$window == w & ((!is.na(pairs$field) & pairs$field > 0) | !is.na(pairs$field_cens)), ]
  x <- log(d$lab); y <- log(d$field)
  hi <- d$field_cens %in% "high"; lo <- d$field_cens %in% "low"; ob <- !hi & !lo
  nll <- function(th) {
    mu <- cal(x, th[1], th[2], th[3]); s <- exp(th[4])
    -(sum(dnorm(y[ob], mu[ob], s, log = TRUE)) +
      sum(pnorm(log(hi_lim), mu[hi], s, lower.tail = FALSE, log.p = TRUE)) +
      sum(pnorm(log(lo_lim), mu[lo], s, log.p = TRUE)))
  }
  st <- c(log(1.4), log(0.6), log(0.38), log(0.3))
  m <- optim(st, nll, method = "BFGS", hessian = TRUE, control = list(maxit = 2000))
  m <- optim(m$par, nll, method = "Nelder-Mead", hessian = TRUE, control = list(maxit = 5000))
  se <- sqrt(pmax(diag(solve(m$hessian)), 0))
  data.frame(window_days = w, n = nrow(d), n_censored_high = sum(hi),
             term = c("log.bias", "log.beta.f", "log.gamma.f"),
             estimate = m$par[1:3], se = se[1:3], natural = exp(m$par[1:3]),
             resid_sd = exp(m$par[4]), row.names = NULL)
}
fits <- do.call(rbind, lapply(windows, fit_one))
write.csv(fits, "outputs/field-calibration-fits.csv", row.names = FALSE)
cat("\nCalibration fitted to paired tests (natural = lab/field ratio at 27, beta.f, gamma.f):\n")
print(fits, digits = 3)

f_use <- fits[fits$window_days == use_win, ]
if (nrow(f_use)) {
  cat("\nPriors for the model (window ", use_win, " days; SD = 2 x SE to allow for\n",
      "the pairs not being the same blood sample):\n", sep = "")
  for (k in seq_len(nrow(f_use)))
    cat(sprintf("  %-11s ~ dnorm(%.3f, sd = %.3f)   # %s = %.2f\n", f_use$term[k], f_use$estimate[k],
                2 * f_use$se[k], sub("log\\.", "", f_use$term[k]), f_use$natural[k]))
}

#############################################################################
# 4. Plot: pairs by window, curves fitted to each window, and the fitted
# model's curve if a fit is given
#############################################################################
grid <- exp(seq(log(1), log(1000), length.out = 100))
curves <- do.call(rbind, lapply(windows, function(w) {
  f <- fits[fits$window_days == w, ]
  if (!nrow(f)) return(NULL)
  data.frame(lab = grid, field = exp(cal(log(grid), f$estimate[1], f$estimate[2], f$estimate[3])),
             curve = paste0("Pairs within ", w, " days"))
}))
if (!is.null(fit_file)) {
  e <- new.env(); load(fit_file, envir = e)
  S <- do.call(rbind, lapply(e$post, function(p) as.matrix(p$samples[, c("log.bias", "beta.f", "gamma.f")])))
  med <- apply(S, 2, median)
  curves <- rbind(curves, data.frame(lab = grid,
    field = exp(cal(log(grid), med["log.bias"], log(med["beta.f"]), log(med["gamma.f"]))),
    curve = "Fitted model (annual maxima)"))
}
pp <- pairs[pairs$window == max(windows), ]
pp$y <- ifelse(pp$field_cens %in% "high", 65, ifelse(pp$field_cens %in% "low", 3.3, pp$field))
pp$type <- ifelse(is.na(pp$field_cens), "Field value",
                  ifelse(pp$field_cens == "high", "Above field range", "Below field range"))
pp$gap <- cut(pp$days, c(-Inf, 0, 7, Inf), labels = c("Same day", "1-7 days", "8-14 days"))
p <- ggplot() +
  geom_point(data = pp, aes(lab, y, shape = type, colour = gap), alpha = 0.5, size = 1.4) +
  geom_line(data = curves, aes(lab, field, linetype = curve), linewidth = 0.8) +
  geom_abline(slope = 1, intercept = -log10(1.8), linetype = "dotted") +
  geom_vline(xintercept = 27, linetype = "dashed", colour = "grey50") +
  scale_x_log10(breaks = c(1, 3, 10, 27, 100, 300, 1000)) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100)) +
  scale_shape_manual(values = c("Field value" = 16, "Above field range" = 17, "Below field range" = 6)) +
  scale_colour_manual(values = c("Same day" = "#0072B2", "1-7 days" = "#009E73", "8-14 days" = "#E69F00")) +
  labs(x = "Lab blood lead (ug/dL)", y = "Field test reading (ug/dL)", colour = "Time apart",
       shape = NULL, linetype = NULL,
       caption = paste0("Points: each lab test with the nearest field test of the same bird within ",
                        max(windows), " days.\nDotted: field = lab / 1.8.")) +
  theme_bw(base_size = 13) + theme(legend.position = "right")
ggsave("figs/field-lab-pairs.png", p, width = 9, height = 5.5, dpi = 300)
cat("\nWrote figs/field-lab-pairs.png, outputs/field-lab-pairs.csv, outputs/field-calibration-fits.csv\n")
