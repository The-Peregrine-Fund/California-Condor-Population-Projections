# California condor: lead, HPAI and demography

Integrated Bayesian model (NIMBLE) of latent blood lead (BLL), cause-specific
mortality (other / HPAI / lead, competing hazards), female breeding-season
reproduction (HMM) and a shared individual breeding factor, plus a
population viability analysis (PVA) driven by the posterior.

## Files

| File | Runs on | What it does |
|---|---|---|
| `R/model-functions.R` | (sourced) | nimbleFunctions (calc_px, calc_px_curve, calc_po, buildObs, buildTrans), reproduction-data helpers, `start_from_draws()` |
| `fit-model.R` | HPC | Main model: lead hazard with an exposure step. Loads `data/model-inputs.rdata`, saves `outputs/fits/integrated-step-<date>.rdata` |
| `fit-model-lcurve.R` | HPC | Alternative: logistic BLL dose-response lead hazard (comparison fit). Saves `outputs/fits/integrated-lcurve-<date>.rdata` |
| `checks.R` | laptop | Convergence (R-hat, ESS), posterior correlations, posterior predictive checks -> `outputs/checks/` |
| `postprocess.R` | laptop | Covariate-effect figures for each fit and a comparison of fits -> `figs/`, `outputs/postprocess/` |
| `pva.R` | laptop | Individual-based PVA, management and cause-removal scenarios -> `outputs/pva/` |

Not in the repository: `prepare-data.R` (local data preparation from the raw
studbook, testing, HPAI and nest records) and `data/`. It writes
`data/data.rdata` (survival data) and `data/model-inputs.rdata`
(`datl`, `constl`, `repro.meta`, `rho.pr`, `omega.counts`), which is all
the model scripts read.

## Order

1. `prepare-data.R` (local) -> `data/model-inputs.rdata`; copy it to the HPC.
2. `fit-model.R` (and optionally `fit-model-lcurve.R`) on the HPC.
3. Copy the fit to `outputs/` on the laptop; set the file names at the top of
   `checks.R`, `postprocess.R` and `pva.R`, then run them.

## Starting values

`fit-model*.R` start each chain from a random draw of an earlier fit
(`init_fit_file`), matched by node name and size; nodes not in that fit get
generic values. The first full fit was started from submodels fitted
separately (mortality only, blood lead only, reproduction only). To apply
the model to another species or data set, fit those submodels first, then
use their draws as `init_fit_file`.

## Data codes

sex: 0 = female; wc: 0 = wild-hatched, 1 = captive-hatched.
