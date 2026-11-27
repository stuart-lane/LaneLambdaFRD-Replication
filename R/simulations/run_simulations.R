### ============================================================================
### Replicates the simulations in "The moment is here: a generalized class of
### estimators for fuzzy regression discontinuity designs" Lane (2025)
###
### Rows per panel, at both the mserd and cerrd bandwidths (table order):
###   rd_conv   : conventional FRD estimator tau_1, conventional CI      (rdrobust)
###   trK1      : lambda-class with lambda*    = 1 - tr(P_z K)/tr(QK),
###               conventional estimate and CI                         (LambdaFRD)
###   rd_bc     : CCT bias-corrected tau_1^BC, robust BC CI              (rdrobust)
###   trK1_bc   : bias-corrected lambda-class with lambda*, Wald BC CI   (LambdaFRD)
###   trKbc1_bc : bias-corrected lambda-class with lambda*_BC
###               = 1 - c_pq tr(P_z K)/tr(QK), c_pq = max(2 rho_x - 1, 1),
###               Wald BC CI                                           (LambdaFRD)
### plus, once per replication (not per bandwidth rule):
###   AR        : bias-aware Anderson-Rubin set (RDHonest), its own bandwidth,
###               centred on rd_conv at BW_RULES[1]
###
### Files:  config.R     settings (edit there)
###         sim_utils.R  DGP, one replication, parallel runner, summaries
###         AR_utils.R   bias-aware Anderson-Rubin helpers
###
### Requires the LambdaFRD package:
###   # install.packages("devtools")
###   devtools::install_github("stuart-lane/LambdaFRD", subdir="R")
###
### Run from this folder (or via ../master.R).
###
### Output: <OUT_PREFIX>_summary.csv     (one row per design x bandwidth x method)
###         <OUT_PREFIX>_diagnostics.csv (h, n_h, F_stat (= F-tilde), F_can, lambdas, ...)
###         <OUT_PREFIX>_ar.csv          (AR set, plus Wald coverage on the same reps)
### ============================================================================

source("./config.R")
source("./AR_utils.R")
source("./sim_utils.R")
dir.create(dirname(OUT_PREFIX), showWarnings = FALSE, recursive = TRUE)

### ---------------------------------------------------------------------------
### MAIN LOOP
### ---------------------------------------------------------------------------

summ <- list(); diag_rows <- list(); ar_rows <- list()
t_all <- Sys.time()
cat(sprintf("N_SIM = %d | cores = %d | rows: %s%s | started %s\n",
            N_SIM, NUM_CORES, paste(METHODS, collapse = ", "),
            if (RUN_AR) ", AR" else "", format(t_all)))

for (error_dist in ERROR_DISTS) for (running_dist in RUNNING_DISTS)
  for (rho in RHOS) for (dgp in DGPS) for (tauD in TAUDS) {
    cc  <- if (dgp == 1) COEFFS_CONT_LEE else COEFFS_CONT_LM
    ct  <- if (dgp == 1) COEFFS_TREAT_LEE else COEFFS_TREAT_LM
    tau <- 1
    rho_can <- canonical_rho(tauD, cc, ct, tau, error_dist, running_dist, rho)

    for (n in NS) {
      design <- list(tauD = tauD, n = n, cc = cc, ct = ct, tau = tau, rho = rho,
                     error_dist = error_dist, running_dist = running_dist,
                     do_ar = RUN_AR && tauD %in% AR_TAUDS)
      keys <- data.frame(running_dist, rho, rho_can, dgp, tauD, n)

      ## ---- run the replications, drop failures ----
      t0   <- Sys.time()
      reps <- run_reps(design)
      ok   <- !failed_reps(reps)
      reps <- reps[ok]; nv <- length(reps)
      if (nv < 2) {
        cat(sprintf("\n=== X=%s rho=%.1f DGP=%d tauD=%.1f n=%d | valid %d/%d -- SKIPPED\n",
                    running_dist, rho, dgp, tauD, n, nv, N_SIM))
        next
      }
      ## arrays indexed [method/diag, bandwidth rule, replication]
      E  <- simplify2array(lapply(reps, `[[`, "est"))
      LO <- simplify2array(lapply(reps, `[[`, "lo"))
      HI <- simplify2array(lapply(reps, `[[`, "hi"))
      DG <- simplify2array(lapply(reps, `[[`, "dg"))

      cat(sprintf("\n=== X=%s rho=%.1f (rho_can=%+.3f) DGP=%d tauD=%.1f n=%d | valid %d/%d | %.1f min\n",
                  running_dist, rho, rho_can, dgp, tauD, n, nv, N_SIM,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))

      ## ---- summaries per bandwidth rule ----
      for (bw in BW_RULES) {
        rows <- lapply(METHODS, function(m)
          summary_row(keys, bw, m, E[m, bw, ], LO[m, bw, ], HI[m, bw, ], tau))
        summ <- c(summ, rows)
        diag_rows[[length(diag_rows) + 1]] <- diag_row(keys, bw, DG[, bw, ])
        print_diag_line(bw, DG[, bw, ])
        print_tab(do.call(rbind, rows)[, c("method", "coverage", "mean_len", "median_len",
                                           "bias", "median_bias", "mad", "rmse")])
      }

      ## ---- AR summary (replications where AR ran successfully) ----
      if (design$do_ar) {
        row <- ar_row(keys, reps, ok, LO, HI, DG, tau)
        if (!is.null(row)) ar_rows[[length(ar_rows) + 1]] <- row
      }
    }

    ## ---- save after every design, so partial runs keep their results ----
    if (length(summ)) {
      write.csv(do.call(rbind, summ), paste0(OUT_PREFIX, "_summary.csv"), row.names = FALSE)
      write.csv(do.call(rbind, diag_rows), paste0(OUT_PREFIX, "_diagnostics.csv"), row.names = FALSE)
    }
    if (length(ar_rows))
      write.csv(do.call(rbind, ar_rows), paste0(OUT_PREFIX, "_ar.csv"), row.names = FALSE)
  }

cat(sprintf("\nTotal time: %.2f hours\n", as.numeric(difftime(Sys.time(), t_all, units = "hours"))))
