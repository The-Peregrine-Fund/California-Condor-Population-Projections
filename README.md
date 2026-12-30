# California condor: lead, HPAI and demography

Integrated Bayesian model (NIMBLE) of latent blood lead (BLL), cause-specific
mortality (other / HPAI / lead, competing hazards), female breeding-season
reproduction (HMM) and a shared individual breeding factor, plus a
population viability analysis (PVA) driven by the posterior. THIS REPO REQUIRES 
SOME CLEANUP AND UPDATES. UPDATES WILL BE COMPLETED BEFORE 15 JAN 2027.

## Files

| File | Runs on | What it does |
|---|---|---|
| `R/model-functions.R` | (sourced) | nimbleFunctions (calc_px, calc_px_curve, calc_po, buildObs, buildTrans), reproduction-data helpers, `start_from_draws()` |
| `fit-model.R` | HPC | Final integrated model (the script that produced the reported fit, as run). Saves `outputs/integrated-mort-repro-factor1-nexp-NOpexplag-varpar-lincal-<date>.rdata`; the reported fit is dated 2026-12-10. Uses absolute HPC paths (`/bsuscratch/brianrolek/caco-ipm/`) for `data.rdata`, `reproduction-data.csv`, `Reproduction-functions.R`, `rho-i-priors.csv` and the blood-lead-only and mortality-only fits used for starting values: edit these to rerun elsewhere |
| `archive/` | – | Earlier model scripts kept for reference (not used for the reported results) |
| `checks.R` | laptop | Convergence (R-hat, ESS), posterior correlations, posterior predictive checks -> `outputs/checks/` |
| `postprocess.R` | laptop | Covariate-effect figures for each fit and a comparison of fits -> `figs/`, `outputs/postprocess/` |
| `latent-fates.R` | laptop | Estimated true numbers per year (detected or not): deaths by cause, birds alive and lead-exposed, nesting attempts and outcomes -> `outputs/latent/`, `figs/<label>/latent_*.png` |
| `pva.R` | laptop | Individual-based PVA, management and cause-removal scenarios -> `outputs/pva/` |

Not in the repository: `prepare-data.R` (local data preparation from the raw
studbook, testing, HPAI and nest records) and `data/`. It writes
`data/data.rdata` (survival data), `data/reproduction-data.csv`
(one row per breeding-age female per season) and `data/model-inputs.rdata`
(`datl`, `constl`, `repro.meta`, `rho.pr`, `omega.counts`), which is all
the model scripts read.

## Order

1. `prepare-data.R` (local) -> `data/model-inputs.rdata`; copy it to the HPC.
2. `fit-model.R` on the HPC.
3. Copy the fit to `outputs/` on the laptop; set the file names at the top of
   `checks.R`, `postprocess.R`, `latent-fates.R` and `pva.R`, then run them.

## Starting values

The integrated model stalls from generic starting values, so `fit-model.R`
starts each chain from random posterior draws of submodels fitted
separately: blood lead only and mortality only (files loaded near the top
of the script), and optionally reproduction only (`repro.init.file`).
For another species or data set, fit the submodels first and point the
script to their files.

## Data codes

sex: 0 = female; wc: 0 = wild-hatched, 1 = captive-hatched.
