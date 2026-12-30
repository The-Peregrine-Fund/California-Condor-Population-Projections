#############################################################################
# Run the post-fit scripts in order, after the HPC fits are copied to
# outputs/fits/. Set the two fit file names here once; they replace the
# fit file names written at the top of each script (the scripts themselves
# are not changed).
#
# Each script runs in the global workspace, as it would on its own (some
# scripts send their objects to parallel workers from there). After each
# script, everything it created in the workspace is removed and memory is
# freed; files it saved are not touched. This script's own settings are kept
# in the hidden object .ra, which the cleanup skips.
#############################################################################
.ra <- new.env()
.ra$final_fit <- "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-reps-2026-12-16.rdata"       # final fit
.ra$null_fit  <- "outputs/fits/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-null-reps-2026-12-15.rdata"  # null fit

for (f in c(.ra$final_fit, .ra$null_fit))
  if (!file.exists(f)) stop("fit file not found (check the name and the working directory): ", f)

.ra$run <- function(script) {
  cat("\n#############", script, "#############\n")
  code <- readLines(script, warn = FALSE)
  code <- sub('^fit_file <- ".*"', paste0('fit_file <- "', .ra$final_fit, '"'), code)   # single-fit scripts
  code <- sub('^  main = ".*"',  paste0('  main = "',  .ra$final_fit, '"'), code)       # postprocess.R
  code <- sub('^  final = ".*"', paste0('  final = "', .ra$final_fit, '"'), code)       # compare-waic.R
  code <- sub('^  null  = ".*"', paste0('  null  = "', .ra$null_fit,  '"'), code)
  t0 <- Sys.time()
  eval(parse(text = code), envir = globalenv())
  cat(script, "done in", format(round(Sys.time() - t0, 1)), "\n")
  # free memory before the next script: stop any cluster left open, remove
  # everything the script created in the workspace (not files), collect garbage
  try(parallel::stopCluster(parallel::getDefaultCluster()), silent = TRUE)
  rm(list = setdiff(ls(globalenv(), all.names = TRUE), ".ra"), envir = globalenv())
  invisible(gc(full = TRUE))
  cat("memory in use after", script, ":", round(sum(gc()[, 2])), "MB\n")
}

.ra$run("data-summaries.R")   # raw data summaries
.ra$run("checks.R")           # convergence, parameter table, PPCs
.ra$run("R/compare-waic.R")   # final vs null
.ra$run("postprocess.R")      # covariate-effect figures and tables
.ra$run("latent-fates.R")     # estimated deaths and exposure by year
.ra$run("pva.R")              # PVA (longest)
