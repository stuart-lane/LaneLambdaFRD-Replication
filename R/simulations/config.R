### ============================================================================
### CONFIGURATION for run_simulations.R — edit here
###
### The defaults reproduce the simulation tables in the paper.
### ============================================================================

## ---- Which blocks to run ----------------------------------------------------
## (AR needs the rdrobust block for its grid centre)
RUN_RDROBUST  <- TRUE
RUN_LAMBDA    <- TRUE
RUN_AR        <- TRUE

## ---- Replications and parallel processing -----------------------------------
N_SIM         <- 10000L
NUM_CORES     <- max(1L, parallel::detectCores() - 1L)

## ---- Estimation settings ----------------------------------------------------
ALPHA         <- 0.05
VCE           <- "nn"
BW_RULES      <- c("mserd", "cerrd")
P_ORDER       <- 1L         
KERNEL        <- "triangular"

## ---- Design grid ------------------------------------------------------------
DGPS          <- c(1, 2)                              # 1 = Lee, 2 = Ludwig-Miller
TAUDS         <- c(0.4)                               # first-stage jump tauD = pi_+ - pi_- (0.4: pi_+ = 0.7, pi_- = 0.3)
NS            <- c(500, 1500)
RHOS          <- c(0.2, -0.2, 0.5, -0.5, 0.8, -0.8)   # larger rho is stronger endogenous selection
ERROR_DISTS   <- c("normal")                          
RUNNING_DISTS <- c("uniform")                         

## ---- Output -----------------------------------------------------------------
OUT_PREFIX    <- "output/results_master"   # e.g. paste0("output/results_master_p", P_ORDER) to keep p runs apart

## ---- Bias-aware Anderson-Rubin (RDHonest) -----------------------------------
## Test-inversion CI: for each tau0, run a sharp-RD honest test on Y - tau0*D.
AR_N_SIM       <- N_SIM          # AR on replications 1..AR_N_SIM only
AR_TAUDS       <- TAUDS          # e.g. 0.2 to run AR in the weak-ID designs only
AR_GRID_N      <- 21L            # grid points per replication
AR_REFINE      <- 10L            # bisection steps per endpoint
AR_GRID_MULT   <- 100            # grid half-width = this many conventional SEs
AR_HW_MIN_FRAC <- 1.0
AR_HW_MIN_ABS  <- 0.5
AR_FIX_H       <- TRUE           # reuse the FLCI-optimal h (chosen at the centre)
AR_KERN        <- KERNEL
AR_SCLASS      <- "H"
AR_SE_METHOD   <- VCE
AR_OPT_CRIT    <- "FLCI"
AR_PASS_ROT2_M <- FALSE          # FALSE: RDHonest uses its own default M

## ---- DGP coefficients (fifth-order polynomials, below / above the cutoff) ---
COEFFS_CONT_LEE  <- c(0.48, 1.27, 7.18, 20.21, 21.54, 7.33)
COEFFS_TREAT_LEE <- c(0.48, 0.84, -3, 7.99, -9.01, 3.56)
COEFFS_CONT_LM   <- c(3.7, 2.99, 3.28, 1.45, 0.22, 0.03)
COEFFS_TREAT_LM  <- c(3.7, 18.49, -54.8, 74.3, -45.02, 9.83)

## ---- Lambda-class estimators ------------------------------------------------
## Two estimator calls per bandwidth:
##   trK1   (target "uncorrected") -> rows trK1 (conventional) and trK1_bc (BC)
##   trKbc1 (target "bc")          -> row trKbc1_bc (BC)
LAM_RULES <- list(
  trK1   = list(rule = "trace", psi = 1, tw = "kernel", target = "uncorrected"),
  trKbc1 = list(rule = "trace", psi = 1, tw = "kernel", target = "bc")
)
