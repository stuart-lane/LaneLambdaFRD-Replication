# Overview

This package contains all code necessary to replicate the Monte Carlo
simulations and empirical application presented in "The moment is here: a
generalized class of estimators for fuzzy regression discontinuity designs"
(Lane, 2025, https://arxiv.org/abs/2511.03424).

The replication is provided in **R** (complete) and **Python** (everything
except the bias-aware Anderson-Rubin results, see below):

- **R:** run `R/master.R` (from RStudio, or `Rscript master.R` in the `R/` folder).
- **Python:** run `python master.py` in the `python/` folder, after
  `pip install -r requirements.txt`.

The `R/` and `python/` folders are self-contained, each can be downloaded and
run on its own, and each has its own short README.

The estimators are implemented in the `LambdaFRD` package, available for R and
Python from https://github.com/stuart-lane/LambdaFRD. The R and Python versions
of the package give the same results to numerical precision, R reproduces the
paper exactly.

# License

This replication package is made available under the GNU General Public
License, version 2 or (at your option) any later version, GPL (>= 2), the same
license as the `LambdaFRD` package. See `LICENSE.txt` for details.

The license covers the code in this package. The application data (`ART.dta`)
are third-party data from Bor et al. (2017) and remain subject to their
original terms of use.

# Files

**Root directory:**

- `README.md` - This file
- `LICENSE.txt` - License file

**R/** - R replication

- `master.R` - Runs the full R replication (application, simulations, LaTeX tables)
- `README.md`, `LICENSE.txt` - Short README and license for this folder

**R/application/** - Empirical application (R)

- `run_application.R` - Main table and bandwidth-sensitivity figure
- `ART_AR.R` - Bias-aware Anderson-Rubin set inversion (uses `RDHonest`)
- `ART.dta` - Application data

**R/simulations/** - Monte Carlo simulations (R)

- `run_simulations.R` - Main simulation loop
- `config.R` - Simulation settings
- `sim_utils.R` - Data generating process, one replication, parallel runner and result summaries
- `AR_utils.R` - Bias-aware Anderson-Rubin helpers for the simulations
- `make_sim_tables.py` - Converts the simulation CSVs into LaTeX tables

**python/** - Python replication

- `master.py` - Runs the Python replication (application, simulations, LaTeX tables)
- `requirements.txt` - Python package requirements
- `README.md`, `LICENSE.txt` - Short README and license for this folder

**python/application/** - Empirical application (Python)

- `ART_replication.py` - Main table and bandwidth-sensitivity figure
- `ART.dta` - Application data (same file as in `R/application/`)

**python/simulations/** - Monte Carlo simulations (Python)

- `run_simulations.py`, `config.py`, `sim_utils.py` - Translation of the R simulation files above
- `make_sim_tables.py` - Same as `R/simulations/make_sim_tables.py`

## Generated files

Each script writes to an `output/` folder next to it.

**R/application/output/**

- `main_table_estimates.csv` - Estimates and confidence intervals at the MSE- and CER-optimal bandwidths (main application table)
- `main_table_diagnostics.csv` - Bandwidths, effective sample sizes, first-stage jumps and F-statistics
- `main_table_AR.csv` - Bias-aware Anderson-Rubin confidence set
- `figure_estimates.csv`, `figure_first_stage.csv`, `figure_SRD.csv` - Data behind the bandwidth-sensitivity figure
- `ART_bandwidth_latex_SRD.pdf` - Bandwidth-sensitivity figure (built from `ART_bandwidth_no_legend.pdf` with `pdflatex`, which adds the legend)

**R/simulations/output/**

- `results_master_summary.csv` - One row per design x bandwidth rule x estimator: coverage, mean and median CI length, bias, median bias, SD, median absolute error, RMSE, IQR
- `results_master_diagnostics.csv` - One row per design x bandwidth rule: median bandwidth, effective sample size, first-stage F, selected lambda values and other diagnostics
- `results_master_ar.csv` - Bias-aware Anderson-Rubin results (only when `RUN_AR <- TRUE` in `run_simulations.R`)
- `simulation_tables.tex` - LaTeX code for the simulation tables, one per endogeneity level (weak, medium, strong) and DGP (Lee, Ludwig-Miller)

**python/application/output/** - the same CSVs as `R/application/output/` (except `main_table_AR.csv`), and the figure as `ART_bandwidth.pdf` / `ART_bandwidth.png`

**python/simulations/output/** - the same files as `R/simulations/output/` (except `results_master_ar.csv`)

# Estimators

Each simulation panel and the application table report, at the MSE- and
CER-optimal bandwidths of `rdrobust` (with h = b):

| Row | Estimator | Interval |
|---|---|---|
| `rd_conv` | Conventional FRD estimator (`rdrobust`) | Conventional |
| `trK1` | lambda-class, lambda* = 1 - tr(P_z K)/tr(QK) (`LambdaFRD`) | Conventional |
| `rd_bc` | CCT bias-corrected FRD estimator (`rdrobust`) | Robust bias-corrected |
| `trK1_bc` | Bias-corrected lambda-class, lambda* (`LambdaFRD`) | Robust bias-corrected |
| `trKbc1_bc` | Bias-corrected lambda-class, lambda*_BC (`LambdaFRD`) | Robust bias-corrected |
| AR | Bias-aware Anderson-Rubin set (`RDHonest`, R only) | Test inversion |

# Data

## Simulated data

All simulation data are generated by the code in this package. Replication `i`
of every design uses seed `1000 + i`, so any design can be rerun on its own and
parallel processing does not affect the results. 

Exact replication of the paper's simulation tables requires the R code with `N_SIM = 10000`.
The Python code uses the same seeds, but Python's random number generator differs from
R's, so its results differ from the R results by Monte Carlo error only. 

## Empirical application

- Data on ART initiation and retention in HIV care, from Bor, J., Fox, M. P.,
  Rosen, S., Venkataramani, A., Tanser, F., Pillay, D., & Bärnighausen, T.
  (2017). Treatment eligibility and retention in clinical HIV care: A
  regression discontinuity study in South Africa. *PLoS Medicine*, 14(11),
  e1002463.
- Variables used: `test_18_24` (retention in care at 18-24 months, outcome),
  `art_6m` (ART initiation within six months, treatment) and `cd4` (first CD4
  count, running variable, cutoff 350).
- The data are included as `ART.dta`.

# Computational Requirements

## Software requirements

**R (version 4.3 or higher)**

Required R packages (installed automatically by `R/master.R` if missing):

- `LambdaFRD` - lambda-class estimators (`remotes::install_github("stuart-lane/LambdaFRD", subdir = "R")`)
- `rdrobust` - Bandwidth selection and conventional/robust FRD estimates
- `RDHonest` - Bias-aware Anderson-Rubin sets (`remotes::install_github("kolesarm/RDHonest")`)
- `foreign` - Reading the Stata data
- `RhpcBLASctl` - Optional; stops parallel workers oversubscribing the CPU
- `rstudioapi` - Optional; lets `R/master.R` find its folder in RStudio

`pdflatex` (any TeX distribution) is needed to add the legend to the
application figure. Python with `pandas` is needed to build the LaTeX
simulation tables.

**Python (version 3.9 or higher)**

Required packages (`pip install -r python/requirements.txt`):

- `lambdafrd` - lambda-class estimators (Python port of `LambdaFRD`)
- `rdrobust` - Bandwidth selection and conventional/robust FRD estimates
- `numpy`, `scipy`, `pandas`, `matplotlib`

## Hardware requirements

- **Processor:** multi-core processor recommended, the simulations run
  replications in parallel on all but one core
- **Memory:** 8GB RAM is sufficient
- **Operating system:** Windows, macOS or Linux

## Runtime

The simulations dominate the runtime. On a 24-core machine (23 cores used),
the simulations take approximately one hour in either R or Python, with the AR block switched off. 
The bias-aware AR block (`RUN_AR <- TRUE` in `R/simulations/run_simulations.R`)
adds substantially to the R runtime. The empirical application takes under a
minute in both R (including the AR set) and Python.

Runtime can be reduced by lowering `N_SIM` or the size of the design grid
(`DGPS`, `TAUDS`, `NS`, `RHOS`) in `config.R` / `config.py`, at the
cost of Monte Carlo accuracy or coverage of the paper's tables.
