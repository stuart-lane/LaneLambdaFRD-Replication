# Replication code (R)

R replication of the Monte Carlo simulations and empirical application in
"The moment is here: a generalized class of estimators for fuzzy regression
discontinuity designs" (Lane, 2025, https://arxiv.org/abs/2511.03424).

This is the complete exact replication, including the bias-aware Anderson-Rubin
results. A Python version is also available, which will exactly reproduce the application
and reproduce the simulation results to within Monte Carlo error. The python version
however does not report Anderson-Rubin results, as this relies on the `RDHonest` package,
which is not available in python.

## How to run

Open `master.R` in RStudio and run it, or from a terminal in this folder:

```bash
Rscript master.R
```

`master.R` installs any missing R packages, then runs the application, the
simulations, and the script that turns the simulation results into LaTeX
tables. Switches at the top of `master.R` turn each step on or off.

## Contents

- `master.R` - Runs everything
- `application/run_application.R` - Empirical application: main table and bandwidth-sensitivity figure
- `application/ART_AR.R` - Bias-aware Anderson-Rubin set for the application
- `application/ART.dta` - Application data (Bor et al., 2017)
- `simulations/run_simulations.R` - Monte Carlo simulations: the main loop over designs
- `simulations/config.R` - Simulation settings (replications, design grid, cores, Anderson-Rubin options)
- `simulations/sim_utils.R` - Data generating process, one replication, parallel runner and result summaries
- `simulations/AR_utils.R` - Bias-aware Anderson-Rubin helpers for the simulations
- `simulations/make_sim_tables.py` - Builds the LaTeX simulation tables from the CSV results, requires python

Results are written to `application/output/` and `simulations/output/`.
Simulation settings (replications, designs, cores, the Anderson-Rubin block)
are in `simulations/config.R`.

## Requirements

- R 4.3 or higher, with `LambdaFRD`, `rdrobust`, `RDHonest` and `foreign`
  (installed by `master.R` if missing, `RhpcBLASctl` is optional)
- `pdflatex` (any TeX distribution), to add the legend to the application figure
- Python with `pandas`, to build the LaTeX simulation tables

The simulations use the same seeds as the paper (replication `i` uses seed
`1000 + i`). With `N_SIM = 10000` they reproduce the paper's tables exactly.

## Data

Bor, J., Fox, M. P., Rosen, S., Venkataramani, A., Tanser, F., Pillay, D., &
Bärnighausen, T. (2017). Treatment eligibility and retention in clinical HIV
care: A regression discontinuity study in South Africa. *PLoS Medicine*,
14(11), e1002463.

## License

GPL (>= 2), as for the `LambdaFRD` package, see `LICENSE.txt`.
The license covers the code only, not the third-party data in `ART.dta`.
