# Replication code (Python)

Python replication of the Monte Carlo simulations and empirical application in
"The moment is here: a generalized class of estimators for fuzzy regression
discontinuity designs" (Lane, 2025, https://arxiv.org/abs/2511.03424).

This covers everything except the bias-aware Anderson-Rubin results, which
need the R package `RDHonest`, so use the R version of the replication for those. Results may
differ up to simulation error from the results used in the paper, please use the
R replication package for an exact replication of the paper's results

## How to run

From a terminal in this folder:

```bash
pip install -r requirements.txt
python master.py
```

`master.py` runs the application, the simulations, and the script that turns
the simulation results into LaTeX tables. Switches at the top of `master.py`
turn each step on or off.

## Contents

- `master.py` - Runs everything
- `requirements.txt` - Python packages needed
- `application/ART_replication.py` - Empirical application: main table and bandwidth-sensitivity figure
- `application/ART.dta` - Application data (Bor et al., 2017)
- `simulations/run_simulations.py` - Monte Carlo simulations: the main loop over designs (a python translation of the R script)
- `simulations/config.py` - Simulation settings (replications, design grid, cores)
- `simulations/sim_utils.py` - Data generating process, one replication, parallel runner and result summaries
- `simulations/make_sim_tables.py` - Builds the LaTeX simulation tables from the CSV results

Results are written to `application/output/` and `simulations/output/`.
Simulation settings (replications, designs, cores) are in
`simulations/config.py`.

## Requirements

Python 3.9 or higher, with `lambdafrd` (installed from GitHub by
`requirements.txt`), `rdrobust`, `numpy`, `scipy`, `pandas` and `matplotlib`.

The simulations use the same designs and seeding scheme as the R code
(replication `i` uses seed `1000 + i`), but Python's random number generator
differs from R's, so results differ from the paper's by Monte Carlo error only.
The application results match the R results to numerical precision.

## Data

Bor, J., Fox, M. P., Rosen, S., Venkataramani, A., Tanser, F., Pillay, D., &
Bärnighausen, T. (2017). Treatment eligibility and retention in clinical HIV
care: A regression discontinuity study in South Africa. *PLoS Medicine*,
14(11), e1002463.

## License

GPL (>= 2), as for the `LambdaFRD` package, see `LICENSE.txt`.
The license covers the code only, not the third-party data in `ART.dta`.
