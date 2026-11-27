"""
CONFIGURATION for run_simulations.py — edit here

The defaults reproduce the designs of the simulation tables in the paper.
"""

import os

import numpy as np

## ---- Which blocks to run ----------------------------------------------------
RUN_RDROBUST  = True
RUN_LAMBDA    = True

## ---- Replications and parallel processing -----------------------------------
N_SIM         = 10000
NUM_CORES     = max(1, (os.cpu_count() or 2) - 1)

## ---- Estimation settings ----------------------------------------------------
ALPHA         = 0.05
VCE           = "nn"
BW_RULES      = ["mserd", "cerrd"]
P_ORDER       = 1            
KERNEL        = "triangular"

## ---- Design grid ------------------------------------------------------------
DGPS          = [1, 2]                              # 1 = Lee, 2 = Ludwig-Miller
TAUDS         = [0.4]                               # first-stage jump tauD = pi_+ - pi_- (0.4: pi_+ = 0.7, pi_- = 0.3)
NS            = [500, 1500]
RHOS          = [0.2, -0.2, 0.5, -0.5, 0.8, -0.8]   # larger rho is stronger endogenous selection
ERROR_DISTS   = ["normal"]                          # "normal" or "t"
RUNNING_DISTS = ["uniform"]                         # "uniform" or "normal"

## ---- Output -----------------------------------------------------------------
OUT_DIR       = "output"
OUT_PREFIX    = "results_master"   # e.g. f"results_master_p{P_ORDER}" to keep p runs apart

## ---- DGP coefficients (fifth-order polynomials, below / above the cutoff) ---
COEFFS_CONT_LEE  = np.array([0.48, 1.27, 7.18, 20.21, 21.54, 7.33])
COEFFS_TREAT_LEE = np.array([0.48, 0.84, -3, 7.99, -9.01, 3.56])
COEFFS_CONT_LM   = np.array([3.7, 2.99, 3.28, 1.45, 0.22, 0.03])
COEFFS_TREAT_LM  = np.array([3.7, 18.49, -54.8, 74.3, -45.02, 9.83])

## ---- Lambda-class estimators ------------------------------------------------
## Two estimator calls per bandwidth:
##   trK1   (target "uncorrected") -> rows trK1 (conventional) and trK1_bc (BC)
##   trKbc1 (target "bc")          -> row trKbc1_bc (BC)
LAM_RULES = {
    "trK1":   dict(rule="trace", psi=1, tw="kernel", target="uncorrected"),
    "trKbc1": dict(rule="trace", psi=1, tw="kernel", target="bc"),
}
