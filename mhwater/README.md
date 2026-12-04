# mhwater

STAT\*4000 (Fall 2026) project package: Metropolis-Hastings sampling, with an
application to Ontario PWQMN 2025 total phosphorus data.

Authors: Félix Mainville, Matthew Kai Kai

## Install

From the package folder (open `mhwater.Rproj` in RStudio):

```r
devtools::document()   # rebuild help files + NAMESPACE after editing R/
devtools::install()    # install the package
devtools::test()       # run the tests
devtools::check()      # full R CMD check
```

## What is in it

| Function | Purpose |
|---|---|
| `read_pwqmn()` | Read the raw PWQMN CSV (Latin-1, all columns as text) |
| `clean_tp()` | Keep one analyte, drop duplicate rows, handle `<DL` values |
| `describe_tp()` | Descriptive summary + empirical exceedance proportion |
| `fit_candidates()` | MLE fits of lognormal and gamma (or other `fitdistrplus` families) |
| `compare_fits()` | AIC/BIC, KS/CvM/AD, exceedance probabilities, quantiles |
| `exceed_prob()` | P(X > threshold) under a fitted distribution |
| `make_target()` | Turn a fit into an MH target (density, log-density on the Y and Z = log Y scales, true P(X > 30)) |
| `log_target_z()` | Log density of Z = log(Y) from a positive-support log density (adds the Jacobian term `+ z`) |
| `mh_sampler()` | Metropolis-Hastings sampler (log densities) with a pluggable proposal; returns chain, acceptance rate, proposal name |
| `normal_rw()`, `lognormal_rw()`, `gamma_independence()` | Proposals for `mh_sampler()`: normal random walk, multiplicative (log-scale) random walk, gamma independence sampler |
| `chain_diagnostics()` | One chain after burn-in: mean, ESS (`coda`), MCSE, lag-1 ACF, tail probability with ESS/MCSE of the indicator chain |
| `run_condition()` | R replicate chains for one setting: per-replicate diagnostics, runtime, errors vs truth, and a one-row summary |
| `plot_fit_diagnostics()` | 4-panel plot: exceedance curve, Q-Q, CDF, P-P |
| `plot_log_density()` | Fitted densities on the log10 scale |
| `censoring_check()`, `site_median_check()` | Sensitivity checks |
| `tp_clean` | Cleaned dataset (3,690 samples, 449 sites) |

Running the sampler on the lognormal target (`tgt` from the quick example below):

```r
chain <- mh_sampler(tgt$log_density_z, 10000, x0 = log(10),
                    proposal = normal_rw(1))   # chain on z = log(y)
mean(exp(chain$x[-(1:1000)]) > 30)
```

## Reproducing the environmental analysis

Run from the project root (`MCMC Research Project/`); outputs go to
`./output` and `./figures`.

```r
source(system.file("analysis", "environmental_fit.R", package = "mhwater"))
source(system.file("analysis", "environmental_mh.R", package = "mhwater"))
```

`environmental_fit.R` writes the fit comparison, `tp_fits.rds` and
`mh_target.rds`. `environmental_mh.R` reads `tp_fits.rds`, runs 100 MH chains
at each of three proposal scales on the lognormal target (report 3.4), and
compares observed, fitted, direct and MH samples (report 3.5-3.6).

The cleaned dataset is rebuilt from the raw CSV with `data-raw/tp_clean.R`.

## Simulation study

```r
source(system.file("analysis", "simulation_study.R", package = "mhwater"))
```

Runs 100 MH chains for every combination of target (Normal(0, 1),
Gamma(0.5, 1), Lognormal(0, 1.4)), proposal scale (0.1, 2.5, 10 x sigma) and
chain length (1,000, 5,000, 10,000), plus a dispersed start, and writes
`output/sim_summary.csv`, `output/sim_report_table.csv` and the `sim_*.png`
figures (report 2.2 and 3.1). Takes about 5 minutes.

## Quick example

```r
library(mhwater)
fits <- fit_candidates(tp_clean$value)
compare_fits(fits, threshold = 30)
tgt <- make_target(fits$lnorm)
tgt$log_density_z(log(10))  # pass tgt$log_density_z to the MH sampler
tgt$p_exceed          # exact answer the MH estimate should reproduce
```

## Use of generative AI

The project was planned and directed by the authors, Félix Mainville and
Matthew Kai Kai. The research questions, the simulation-study design, the
choice of targets and proposal distributions, the environmental application,
the structure of the package and the interpretation of all results are the
authors' own.

The authors used Claude Code (Anthropic, Claude Opus 5.5) as an AI coding
assistant to help implement parts of that plan, working from the authors'
instructions. The authors reviewed, tested and verified all AI-assisted code
and documentation, and take full responsibility for it.

AI-assisted, under the authors' direction:

- Analysis code: `R/data_prep.R`, `R/fit_candidates.R`, `R/plots.R`,
  `R/sensitivity.R`, `R/diagnostics.R`, `inst/analysis/environmental_fit.R`,
  `inst/analysis/environmental_mh.R`, `inst/analysis/simulation_study.R`,
  `data-raw/tp_clean.R`.
- Supporting sampler code: the proposal constructors in `R/proposals.R`, the
  target helpers `make_target()` and `log_target_z()`, and extending the
  authors' `mh_sampler()` to accept a proposal argument with the Hastings
  correction.
- Documentation: roxygen comments (and the generated `man/*.Rd` and
  `NAMESPACE`), this README, and the `testthat` tests.

Written by the authors:

- `mh_sampler()` in `R/mh_sampler.R`: Félix Mainville, including later fixes
  and style changes to the sampler and proposals.
- `inst/analysis/test_case_pwqmn_analysis.Rmd` (single-station adaptive MH
  test case): Matthew Kai Kai.

