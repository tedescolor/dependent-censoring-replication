# Replication package

R code for the paper

> L. Tedesco, *Nonparametric identification and estimation of Archimedean copula models for
> dependent censoring with one excluded covariate*.

It contains the estimator, the scripts that run every simulation of the paper, the scripts of the
application, and the scripts that build the tables and the figures. The simulation results are
included in `results/`, so the tables and figures of the simulations can be rebuilt without
running the simulations again.

## Requirements

R (>= 4.3). The estimator needs only the packages `survival` and `quadprog`. The simulations also
use `parallel` (part of base R); the semiparametric competitor uses `SemiPar.depCens`; the cohort
of the application is built with `data.table`. Run every script from the root of this repository.

## Using the estimator

```r
source("R/acg.R")
cell <- acg_cells(z)                         # categorical z; acg_cells(z, L = 5) bins a continuous z
fit <- acg_fit(x, cause, cell, tau = 365)    # cause: 0 censored, 1 event, 2 dependent censoring
acg_surv(fit, c(90, 180, 365))               # survival function of the event time
acg_psi(fit, seq(fit$u_lo, 1, length.out = 50))   # link psi(u); flat means independent censoring
acg_clayton(x, cause, cell, tau = 365)$theta # Clayton fit
```

## Files

| File | What it does |
|---|---|
| `R/acg.R` | The estimator: risk-set table (`acg_prep`), partial likelihood with the links fitted with 2 to 6 knots averaged by Hannan-Quinn weights (`acg_fit`), Clayton fit (`acg_clayton`), known-generator benchmark (`acg_known`), bootstrap (`acg_boot`). |
| `R/acg_strat.R` | Stratified version with a common generator (`acgs_prep`, `acgs_fit`, `acgs_clayton`, `acgs_surv`); source `R/acg.R` first. |
| `R/avar.R` | Plug-in asymptotic variances for a link with fixed knots (`acg_avar`). |
| `R/param.R` | Parametric competitor: Weibull margins and a Clayton, Frank or Gumbel copula, by maximum likelihood. |
| `R/semipar.R` | Semiparametric competitor of Deresa and Van Keilegom (2024), through `SemiPar.depCens`. |
| `R/dgp.R` | Simulation designs and copula samplers. |
| `sim_main.R` | Point estimation, Weibull margins. `Rscript sim_main.R 1000 10` (replications, cores). |
| `sim_lnorm.R` | Point estimation, non-Weibull margins. `Rscript sim_lnorm.R 1000 10`. |
| `sim_semipar.R` | Comparison with the semiparametric estimator. `Rscript sim_semipar.R [R] [cores]`; with `DEPCENS_VARIANT=lnorm` it uses the designs of `sim_lnorm.R`. |
| `sim_dcs.R` | Comparison with the neural estimator DCSurvival: `Rscript sim_dcs.R write` writes the data sets to `dcs_in/`; the fits are computed with the authors' Python code (see the Supplementary Material) and saved in `dcs_out/`; `Rscript sim_dcs.R collect` summarises them. |
| `sim_boot.R` | Coverage of percentile bootstrap intervals. `Rscript sim_boot.R 1000 300 60` (replications, bootstrap samples, cores); add `extra` as fourth argument for the weak binary and continuous designs. |
| `sim_sens.R` | Sensitivity to the rule for the number of knots and to the number of bins. `Rscript sim_sens.R 500 10`. |
| `sim_robust.R` | Robustness: Gaussian and Joe copulas, flexible margins, violated exclusion, heavy censoring. `Rscript sim_robust.R 1000 60`. |
| `sim_bounded.R` | The estimator of the consistency theorem (bounded slopes) against the default one. `Rscript sim_bounded.R 1000 30`. |
| `sim_strength.R` | Strength of the excluded covariate. `Rscript sim_strength.R point 1000 10` and `Rscript sim_strength.R boot 500 48 200`. |
| `sim_avar.R`, `sim_avar_strat.R`, `sim_avar_nl.R` | Monte Carlo checks of the variance formulas: Clayton link, stratified model, link that is not of Clayton form. |
| `star_cohort.R` | Builds the cohort of the application from the OPTN STAR file. |
| `application_star_strat.R`, `application_star.R` | The application: stratified analysis (main) and analysis without strata. |
| `make_tables.R` | Writes the LaTeX tables into `output/`. |
| `make_figures.R` | Draws the figures into `output/figures/` from the aggregated results in `results/`. |

Seeds are fixed inside each script. The simulations of the paper were run on a Linux server with
`OPENBLAS_NUM_THREADS=1`, because the scripts parallelise with `mclapply`.

## The application

The application uses the Standard Transplant Analysis and Research (STAR) file of the Organ
Procurement and Transplantation Network (OPTN), which is released under a data use agreement and
cannot be redistributed. Neither the data nor any output of the application are in this
repository. The file can be requested from the OPTN. With the data in
`data/star/STAR_Delimited/Delimited Text File 202609/Liver/` (the folder layout of the 2026
release), run

```
Rscript star_cohort.R
Rscript application_star_strat.R
Rscript application_star.R
```

The scripts write aggregated results only into `results/`; `make_tables.R` and `make_figures.R`
then also build the tables and the figure of the application. Without these results they build
the tables and figures of the simulations only.

The data reported here have been supplied by the United Network for Organ Sharing as the
contractor for the Organ Procurement and Transplantation Network. The interpretation and reporting
of these data are the responsibility of the author(s) and in no way should be seen as an official
policy of or interpretation by the OPTN or the U.S. Government. Based on OPTN data as of
October 2, 2026.
