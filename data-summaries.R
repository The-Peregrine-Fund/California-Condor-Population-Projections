## =====================================================================
## Raw data summaries for the write-up: mortality / monitoring, blood
## lead, chelation and reproduction, from the data saved in the fit
## (datl, constl, repro.meta: the data exactly as the model used them).
##
## Prints the tables and saves them to outputs/data-summaries/:
##   mort-overall-<date>.csv      birds, bird-years, detections, deaths by cause
##   mort-by-year-<date>.csv      the same by year
##   bll-overall-<date>.csv       blood tests (lab, field, censored) and BLLs
##   bll-by-year-<date>.csv       tests and BLLs by year
##   chel-overall-<date>.csv      chelation counts
##   bll-chel-by-year-<date>.csv  BLL class (lab and field) and chelation by year
##   figs/bll-chelation-by-year-<date>.png/.pdf  the same as a figure
##   repro-overall-<date>.csv     reproduction counts and apparent rates
##   repro-by-year-<date>.csv     the same by season
##   repro-fates-<date>.csv       first stage found x fate
##   repro-prev-state-<date>.csv  previous-season state of each row
## All rates are raw (apparent): they ignore imperfect detection, so they
## are not the model's estimates.
## y codes (after recoding in prepare-data.R): 1 alive; 2 alive, HPAI
## diagnosed; 5 dead, HPAI; 6 dead, lead; 8 dead, other cause; 9 dead,
## other cause, HPAI exposed; 12 dead, cause unknown; 13 not detected.
## =====================================================================

fit_file <- "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-reps-2026-12-16.rdata"
out_dir  <- "outputs/data-summaries"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
run_tag  <- format(Sys.Date())
options(width = 160)

e <- new.env(); load(fit_file, envir = e)
if (is.null(e$datl) && !is.null(e$fit)) for (nm in c("datl", "constl", "repro.meta")) assign(nm, e$fit[[nm]], envir = e)
datl <- e$datl; constl <- e$constl
if (is.null(datl) || is.null(constl)) stop(fit_file, " has no datl / constl")

pct <- function(x, n) sprintf("%d / %d (%.1f%%)", x, n, 100 * x / max(n, 1))
mrr <- function(x, d = 1) if (length(x)) sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"),
                                                 median(x), min(x), max(x)) else NA
save_tab <- function(x, nm, rn = FALSE)
  write.csv(x, file.path(out_dir, paste0(nm, "-", run_tag, ".csv")), row.names = rn)
show <- function(title, x, ...) { cat("\n==", title, "==\n"); print(x, ...) }

## =====================================================================
## A. Mortality / monitoring (datl$y)
## =====================================================================
y <- datl$y; nind <- nrow(y); nyr <- ncol(y)
years <- suppressWarnings(as.numeric(sub("^\\D*", "", colnames(y))))
if (anyNA(years)) years <- seq_len(nyr)
first <- constl$first
in_study <- col(y) >= first[row(y)]                     # from each bird's first year
dead_codes <- c(5, 6, 8, 9, 12)
cause_lab <- c("5" = "HPAI", "6" = "Lead", "8" = "Other cause",
               "9" = "Other cause, HPAI exposed", "12" = "Cause unknown")
y_s <- ifelse(in_study, y, NA)
alive_det <- y_s %in% 1:2; dim(alive_det) <- dim(y)
dead_rec  <- y_s %in% dead_codes; dim(dead_rec) <- dim(y)
# first dead code per bird (deaths recovered)
death_col <- apply(dead_rec, 1, function(r) if (any(r)) which(r)[1] else NA)
death_code <- ifelse(is.na(death_col), NA, y[cbind(seq_len(nind), pmax(death_col, 1))])
# bird-years at risk: from first year up to the death year (or the end)
last_col <- ifelse(is.na(death_col), nyr, death_col)
at_risk  <- col(y) > first[row(y)] & col(y) <= last_col[row(y)]   # transitions into year t
# bird-years in study: first year to the year of recovered death, or the last
# data year for birds never recovered (they may have died unseen earlier);
# = birds + bird-years at risk
in_yrs   <- in_study & col(y) <= last_col[row(y)]
sex <- datl$sex
wc  <- constl$wc
ent_age <- if (!is.null(constl$agec)) constl$agec[cbind(seq_len(nind), first)] else NULL

mo <- c(
  "Birds"                                  = nind,
  "Years"                                  = paste(range(years), collapse = "-"),
  "Females / males / sex unknown"          = sprintf("%d / %d / %d", sum(sex %in% 0), sum(sex %in% 1), sum(is.na(sex))),
  "Captive-hatched (released) / wild-hatched" = if (!is.null(wc)) sprintf("%d / %d", sum(wc == 1), sum(wc == 0)) else NA,
  "Age at entry (yr), median (range)"      = if (!is.null(ent_age)) mrr(ent_age - 1, 0) else NA,
  "Years per bird in study, median (range)" = mrr(last_col - first + 1, 0),
  "Bird-years in study (first year to death or last year)" = sum(in_yrs),
  "  of which at risk of death (after first year)" = sum(at_risk),
  "Live detections (bird-years)"           = sum(alive_det),
  "  live, HPAI diagnosed"                 = sum(y_s %in% 2),
  "Bird-years not detected"                = sum(y_s %in% 13 & at_risk),
  "Deaths recovered"                       = sum(!is.na(death_code)),
  setNames(vapply(names(cause_lab), function(k) pct(sum(death_code %in% as.numeric(k)), sum(!is.na(death_code))), ""),
           paste0("  ", cause_lab)),
  "Birds never recovered dead"             = sum(is.na(death_code)),
  "Years with HPAI diagnoses"              = paste(years[colSums(matrix(y_s %in% c(2, 5, 9), nind)) > 0], collapse = ", ")
)
mo <- data.frame(item = names(mo), value = unname(mo))
show("Mortality / monitoring: overall", mo, row.names = FALSE, right = FALSE)
save_tab(mo, "mort-overall")

dc <- function(k) colSums(matrix(y_s %in% k, nind))
mby <- data.frame(year = years,
                  birds_in_study = colSums(in_yrs),
                  new_birds = tabulate(first, nyr),
                  detected_alive = colSums(alive_det),
                  hpai_diag_alive = dc(2),
                  dead_hpai = dc(5), dead_lead = dc(6), dead_other = dc(8),
                  dead_other_hpai_exp = dc(9), dead_unknown = dc(12),
                  not_detected = colSums(matrix(y_s %in% 13, nind) & at_risk))
show("Mortality / monitoring by year", mby, row.names = FALSE)
save_tab(mby, "mort-by-year")

## =====================================================================
## B. Blood lead tests
## =====================================================================
lab   <- datl$lab.blood.lead.long
field <- if (!is.null(datl$log.field)) exp(datl$log.field) else datl$field.blood.lead.long
lab_t <- constl$l.time.ind; fld_t <- constl$f.time.ind
nh <- if (!is.null(constl$N.high)) constl$N.high else 0
nl <- if (!is.null(constl$N.low))  constl$N.low  else 0
th <- if (!is.null(constl$T.high)) constl$T.high else 65
tl <- if (!is.null(constl$T.low))  constl$T.low  else 3.3
tested_by <- unique(c(paste(constl$l.indiv.ind, lab_t), paste(constl$f.indiv.ind, fld_t),
                      paste(constl$indiv.ind.h, constl$time.ind.h), paste(constl$indiv.ind.l, constl$time.ind.l)))
tested_by <- tested_by[!grepl("NULL|^ $|NA", tested_by)]
bo <- c(
  "Bird-years with a lab BLL (annual peak)" = length(lab),
  "Bird-years with a field BLL (within range)" = length(field),
  "Bird-years with a field test above its range (censored high)" = sprintf("%d (> %g ug/dL)", nh, th),
  "Bird-years with a field test below its range (censored low)"  = sprintf("%d (< %g ug/dL)", nl, tl),
  "Bird-years with any BLL"                 = length(tested_by),
  "Birds with any BLL"                      = length(unique(sub(" .*", "", tested_by))),
  "Lab BLL (ug/dL), median (range)"         = mrr(lab),
  "  lab BLL >= 27 ug/dL (exposure threshold, lab scale)" = pct(sum(lab >= 27), length(lab)),
  "  lab BLL >= 45 ug/dL"                   = pct(sum(lab >= 45), length(lab)),
  "Field BLL (ug/dL), median (range)"       = mrr(field),
  "  field BLL >= 15 ug/dL"                 = pct(sum(field >= 15), length(field))
)
bo <- data.frame(item = names(bo), value = unname(bo))
show("Blood lead: overall", bo, row.names = FALSE, right = FALSE)
save_tab(bo, "bll-overall")

tb <- function(t) tabulate(t, nyr)
med_by <- function(x, t) vapply(seq_len(nyr), function(j) if (any(t == j)) median(x[t == j]) else NA_real_, 0)
bby <- data.frame(year = years, lab = tb(lab_t), field = tb(fld_t),
                  censored_high = tb(constl$time.ind.h), censored_low = tb(constl$time.ind.l),
                  lab_median = round(med_by(lab, lab_t), 1),
                  lab_ge27 = vapply(seq_len(nyr), function(j) sum(lab[lab_t == j] >= 27), 0),
                  field_median = round(med_by(field, fld_t), 1))
show("Blood lead tests by year (bird-years)", bby, row.names = FALSE)
save_tab(bby, "bll-by-year")

## =====================================================================
## C. Chelation (bird-years chelated, constl$chel)
## =====================================================================
if (!is.null(constl$chel)) {
  ch <- constl$chel == 1 & in_yrs
  cat("\n== Chelation ==\n")
  cat("Bird-years chelated:", pct(sum(ch, na.rm = TRUE), sum(in_yrs)), "\n")
  cat("Birds chelated at least once:", pct(sum(rowSums(ch, na.rm = TRUE) > 0), nind), "\n")
  cat("Of bird-years with a lab BLL >= 27 ug/dL, chelated:",
      pct(sum(ch[cbind(constl$l.indiv.ind, lab_t)][lab >= 27], na.rm = TRUE), sum(lab >= 27)), "\n")
  mby$chelated <- colSums(ch, na.rm = TRUE)
  save_tab(mby, "mort-by-year")                         # by-year table with chelation added
  
  # chelation of each bird-year with a lab BLL (annual peak)
  ch_lab <- ch[cbind(constl$l.indiv.ind, lab_t)]; ch_lab[is.na(ch_lab)] <- FALSE
  co <- c(
    "Bird-years chelated" = pct(sum(ch, na.rm = TRUE), sum(in_yrs)),
    "Birds chelated at least once" = pct(sum(rowSums(ch, na.rm = TRUE) > 0), nind),
    "Bird-years with a lab BLL >= 27 ug/dL that were chelated" = pct(sum(ch_lab[lab >= 27]), sum(lab >= 27)),
    "Bird-years with a lab BLL >= 45 ug/dL that were chelated" = pct(sum(ch_lab[lab >= 45]), sum(lab >= 45)),
    "Bird-years with a lab BLL < 27 ug/dL that were chelated"  = pct(sum(ch_lab[lab < 27]),  sum(lab < 27)),
    "Lab BLL of chelated bird-years (ug/dL), median (range)"   = mrr(lab[ch_lab]))
  co <- data.frame(item = names(co), value = unname(co))
  show("Chelation: overall", co, row.names = FALSE, right = FALSE)
  save_tab(co, "chel-overall")
  
  ## C2. BLL class and chelation by year, lab and field tests (table and figure)
  # Classes are aligned across the two tests with the lab/field factor 1.8:
  #   lab:   < 27,  27-117,  >= 117 ug/dL   (117 = 65 x 1.8)
  #   field: < 15,  15-65,   >= 65  ug/dL   (15 = 27 / 1.8; 65 = field kit upper limit)
  # Field: in-range readings plus censored readings (above 65 -> top class, below range -> bottom).
  cls <- c("Not lead exposed", "Lead exposed, below field limit", "Above field limit")
  cls_txt <- c("< 27 lab / < 15 field", "27\u2013117 lab / 15\u201365 field", "\u2265 117 lab / \u2265 65 field")
  yr_f <- function(t) factor(years[t], levels = years)
  # lab
  l_cls <- cut(lab, c(-Inf, 27, 65 * 1.8, Inf), labels = cls, right = FALSE)
  l_tab <- table(yr_f(lab_t), l_cls)
  l_exp <- lab >= 27
  # field (in range, censored high, censored low)
  f_ind <- c(constl$f.indiv.ind, constl$indiv.ind.h, constl$indiv.ind.l)
  f_t   <- c(fld_t, constl$time.ind.h, constl$time.ind.l)
  f_val <- c(field, rep(1e6, length(constl$time.ind.h)), rep(0, length(constl$time.ind.l)))   # censored: above / below range
  f_cls <- cut(f_val, c(-Inf, 15, 65, Inf), labels = cls, right = FALSE)
  f_tab <- table(yr_f(f_t), f_cls)
  f_exp <- f_val >= 15
  ch_fld <- ch[cbind(f_ind, f_t)]; ch_fld[is.na(ch_fld)] <- FALSE
  n_by <- function(x, t) { v <- as.vector(tapply(x, yr_f(t), sum)); v[is.na(v)] <- 0; v }
  bcy <- data.frame(year = years,
                    lab_tested = as.vector(table(yr_f(lab_t))),
                    lab_lt27 = l_tab[, 1], lab_27_117 = l_tab[, 2], lab_ge117 = l_tab[, 3],
                    lab_exposed_chelated = n_by(ch_lab[l_exp], lab_t[l_exp]),
                    field_tested = as.vector(table(yr_f(f_t))),
                    field_lt15 = f_tab[, 1], field_15_65 = f_tab[, 2], field_ge65 = f_tab[, 3],
                    field_exposed_chelated = n_by(ch_fld[f_exp], f_t[f_exp]),
                    chelated_all = colSums(ch, na.rm = TRUE), row.names = NULL)
  bcy$lab_exposed   <- bcy$lab_27_117 + bcy$lab_ge117
  bcy$field_exposed <- bcy$field_15_65 + bcy$field_ge65
  shr <- function(a, b) ifelse(b > 0, round(a / b, 2), NA)
  bcy$lab_share_exposed_chelated   <- shr(bcy$lab_exposed_chelated, bcy$lab_exposed)
  bcy$field_share_exposed_chelated <- shr(bcy$field_exposed_chelated, bcy$field_exposed)
  show("BLL class and chelation by year, lab and field tests (bird-years)", bcy, row.names = FALSE)
  save_tab(bcy, "bll-chel-by-year")
  
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    library(ggplot2)
    pan <- c("A. Laboratory tests", "B. Field tests")
    bars <- rbind(
      data.frame(panel = pan[1], year = rep(years, 3), class = rep(cls, each = nyr), n = as.vector(l_tab)),
      data.frame(panel = pan[2], year = rep(years, 3), class = rep(cls, each = nyr), n = as.vector(f_tab)))
    bars$class <- factor(bars$class, levels = rev(cls))
    k  <- max(bcy$lab_tested, bcy$field_tested, 1)     # share axis: 100% = tallest bar in either panel
    ln <- rbind(
      data.frame(panel = pan[1], year = years, share = bcy$lab_share_exposed_chelated,   n_exp = bcy$lab_exposed),
      data.frame(panel = pan[2], year = years, share = bcy$field_share_exposed_chelated, n_exp = bcy$field_exposed))
    ln <- ln[!is.na(ln$share) & ln$n_exp >= 3, ]       # share shown with >= 3 lead-exposed bird-years
    p_bc <- ggplot() +
      geom_col(data = bars, aes(year, n, fill = class), width = 0.85) +
      geom_line(data = ln, aes(year, share * k), colour = "grey15", linewidth = 0.7) +
      geom_point(data = ln, aes(year, share * k), colour = "grey15", size = 1.6) +
      facet_wrap(~panel, ncol = 1) +
      scale_fill_manual(values = setNames(c("#D9D9D9", "#FD8D3C", "#7F2704"), cls),
                        breaks = cls, labels = cls_txt, name = "Blood lead (\u00b5g/dL)") +
      scale_y_continuous("Bird-years tested", expand = expansion(mult = c(0, 0.04)),
                         sec.axis = sec_axis(~ . / k, name = "Share of lead-exposed bird-years chelated",
                                             labels = function(x) paste0(round(100 * x), "%"))) +
      labs(x = "Year") + theme_bw(base_size = 12) +
      theme(panel.grid.minor = element_blank(), legend.position = "top",
            strip.background = element_blank(), strip.text = element_text(hjust = 0, face = "bold"))
    dir.create("figs", showWarnings = FALSE)
    f_bc <- file.path("figs", paste0("bll-chelation-by-year-", run_tag))
    ggsave(paste0(f_bc, ".png"), p_bc, width = 8, height = 7, dpi = 300)
    ggsave(paste0(f_bc, ".pdf"), p_bc, width = 8, height = 7, device = cairo_pdf)
    cat("Figure saved:", paste0(f_bc, ".png"), "\n")
  }
}

## =====================================================================
## D. Reproduction (repro.meta: one row per breeding-age female per season)
## =====================================================================
if (is.null(e$repro.meta)) stop(fit_file, " has no repro.meta")
d <- as.data.frame(e$repro.meta)

found   <- d$first_stage != "none"
fledged <- d$fate %in% "fledged"
pct <- function(x, n) sprintf("%d / %d (%.1f%%)", x, n, 100 * x / max(n, 1))

## ---- overall ----------------------------------------------------------
spf <- table(d$bird_id)
ov <- c(
  "Female-seasons"                         = nrow(d),
  "Females"                                = length(spf),
  "Seasons"                                = paste(range(d$year), collapse = "-"),
  "Seasons per female, median (range)"     = sprintf("%g (%d-%d)", median(spf), min(spf), max(spf)),
  # repro.meta$age is the age class agec = age + 1 (age at 31 Dec = season - hatch year)
  "Age in years at season, median (range)" = sprintf("%g (%g-%g)", median(d$age - 1), min(d$age - 1), max(d$age - 1)),
  "Seasons at the youngest age, with a nest found" = pct(sum(d$age == min(d$age) & found), sum(d$age == min(d$age))),
  "Wild-hatched female-seasons"            = if (!is.null(d$wc)) pct(sum(d$wc == 0), nrow(d)) else NA,
  "Nests found"                            = pct(sum(found), nrow(d)),
  "  first found as egg"                   = pct(sum(d$first_stage == "egg"), sum(found)),
  "  first found as nestling"              = pct(sum(d$first_stage == "nestling"), sum(found)),
  "  first found as fledgling"             = pct(sum(d$first_stage == "fledgling"), sum(found)),
  "Nests fledging young (apparent success)" = pct(sum(fledged), sum(found)),
  "  egg-stage nests that hatched"         = pct(sum(d$first_stage == "egg" & !(d$fate %in% c("failed_egg", "failed_unknown"))),
                                                 sum(d$first_stage == "egg" & !(d$fate %in% "failed_unknown"))),
  "  failed, stage unknown"                = pct(sum(d$fate %in% "failed_unknown"), sum(found & !fledged)),
  "No nest found, nesting behaviour seen"  = pct(sum(!found & d$nest_behavior == 1), sum(!found)),
  "Rearing seasons (young from last year alive)" = pct(sum(d$rearing == 1), nrow(d)),
  "Fledglings alive at next season (known status)" = pct(sum(d$young_alive_next %in% 1),
                                                         sum(fledged & !is.na(d$young_alive_next))),
  "Fledged, status next season unknown"    = pct(sum(fledged & is.na(d$young_alive_next)), sum(fledged)),
  "Parent died during nesting"             = pct(sum(d$parent_died_nest == 1), sum(found)),
  "Chelated during nesting season"         = if (!is.null(d$chel_nest)) pct(sum(d$chel_nest == 1, na.rm = TRUE), nrow(d)) else NA,
  "Females with a detected attempt before (bb)" = if (!is.null(d$bb)) pct(sum(d$bb == 1), nrow(d)) else NA
)
ov <- data.frame(item = names(ov), value = unname(ov))
show("Reproduction: overall", ov, row.names = FALSE, right = FALSE)
save_tab(ov, "repro-overall")

## ---- by season --------------------------------------------------------
by_yr <- do.call(rbind, lapply(split(d, d$year), function(x) {
  f <- x$first_stage != "none"
  data.frame(season = x$year[1], females = nrow(x), nests_found = sum(f),
             fledged = sum(x$fate %in% "fledged"),
             apparent_success = round(sum(x$fate %in% "fledged") / max(sum(f), 1), 2),
             behaviour_no_nest = sum(!f & x$nest_behavior == 1),
             rearing = sum(x$rearing == 1),
             parent_died = sum(x$parent_died_nest == 1),
             chel_nest = if (!is.null(x$chel_nest)) sum(x$chel_nest == 1, na.rm = TRUE) else NA)
}))
cat("\n== By season ==\n"); print(by_yr, row.names = FALSE)
write.csv(by_yr, file.path(out_dir, paste0("repro-by-year-", run_tag, ".csv")), row.names = FALSE)

## ---- first stage x fate -----------------------------------------------
ft <- table(first_stage = factor(d$first_stage[found], c("egg", "nestling", "fledgling")),
            fate = factor(d$fate[found], c("failed_egg", "failed_nestling", "failed_unknown", "fledged")))
ft <- addmargins(ft)
cat("\n== Nests found: first stage x fate ==\n"); print(ft)
write.csv(as.data.frame.matrix(ft), file.path(out_dir, paste0("repro-fates-", run_tag, ".csv")))

## ---- previous-season state --------------------------------------------
prev_lab <- c("1 no attempt", "2 attempt failed", "3 fledged, young died",
              "4 rearing (young alive)", "5 after rearing year")
ps <- table(prev_state = factor(prev_lab[d$prev], prev_lab),
            nest_found = ifelse(found, "nest found", "no nest found"))
ps <- addmargins(ps)
cat("\n== Previous-season state x nest found this season ==\n"); print(ps)
write.csv(as.data.frame.matrix(ps), file.path(out_dir, paste0("repro-prev-state-", run_tag, ".csv")))


cat("\nSaved to", out_dir, "\n")