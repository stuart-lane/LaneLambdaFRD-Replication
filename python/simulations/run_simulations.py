"""
Replicates the simulations in "The moment is here: a generalized class of
estimators for fuzzy regression discontinuity designs" Lane (2025)

Rows per panel, at both the mserd and cerrd bandwidths (table order):
  rd_conv   : conventional FRD estimator tau_1, conventional CI      (rdrobust)
  trK1      : lambda-class with lambda*    = 1 - tr(P_z K)/tr(QK),
              conventional estimate and CI                         (LambdaFRD)
  rd_bc     : CCT bias-corrected tau_1^BC, robust BC CI              (rdrobust)
  trK1_bc   : bias-corrected lambda-class with lambda*, Wald BC CI   (LambdaFRD)
  trKbc1_bc : bias-corrected lambda-class with lambda*_BC
              = 1 - c_pq tr(P_z K)/tr(QK), c_pq = max(2 rho_x - 1, 1),
              Wald BC CI                                           (LambdaFRD)

The bias-aware Anderson-Rubin set is not computed (RDHonest has no Python
port)

Files:  config.py     settings (edit there)
        sim_utils.py  DGP, one replication, parallel runner, summaries

Run from this folder:  python run_simulations.py   (or via ../master.py)
Requires: numpy, scipy, pandas, rdrobust (pip install rdrobust)
Also requires the LambdaFRD package, installed:
    pip install "git+https://github.com/stuart-lane/LambdaFRD.git#subdirectory=python"

Output: <OUT_DIR>/<OUT_PREFIX>_summary.csv     (one row per design x bandwidth x method)
        <OUT_DIR>/<OUT_PREFIX>_diagnostics.csv (h, n_h, F_stat (= F-tilde), F_can, lambdas, ...)
"""

import os
import time
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version as pkg_version

import numpy as np
import pandas as pd

from config import (COEFFS_CONT_LEE, COEFFS_CONT_LM, COEFFS_TREAT_LEE, COEFFS_TREAT_LM,
                    BW_RULES, DGPS, ERROR_DISTS, TAUDS, N_SIM, NS, NUM_CORES,
                    OUT_DIR, OUT_PREFIX, RHOS, RUNNING_DISTS)
from sim_utils import (BI, METHODS, MI, canonical_rho, diag_row, failed_reps,
                       print_diag_line, print_tab, run_reps, summary_row)
import lambdafrd  # after sim_utils, which finds lambdafrd if it is not installed

### ---------------------------------------------------------------------------
### MAIN LOOP
### ---------------------------------------------------------------------------

def main() -> None:
    print("lambdafrd version:", lambdafrd.__version__)
    print("rdrobust version:", pkg_version("rdrobust"))
    os.makedirs(OUT_DIR, exist_ok=True)

    summ = []
    diag_rows = []
    t_all = time.time()
    print(f"N_SIM = {N_SIM} | cores = {NUM_CORES} | rows: {', '.join(METHODS)} | "
          f"started {time.strftime('%Y-%m-%d %H:%M:%S')}")

    designs = [(e, r, rho, dgp, tauD) for e in ERROR_DISTS for r in RUNNING_DISTS
               for rho in RHOS for dgp in DGPS for tauD in TAUDS]

    pool = ProcessPoolExecutor(max_workers=NUM_CORES) if NUM_CORES > 1 else None
    try:
        for error_dist, running_dist, rho, dgp, tauD in designs:
            cc = COEFFS_CONT_LEE if dgp == 1 else COEFFS_CONT_LM
            ct = COEFFS_TREAT_LEE if dgp == 1 else COEFFS_TREAT_LM
            tau = 1
            rho_can = canonical_rho(tauD, cc, ct, tau, error_dist, running_dist, rho)

            for n in NS:
                design = dict(tauD=tauD, n=n, cc=cc, ct=ct, tau=tau, rho=rho,
                              error_dist=error_dist, running_dist=running_dist)
                keys = dict(running_dist=running_dist, rho=rho, rho_can=rho_can,
                            dgp=dgp, tauD=tauD, n=n)

                ## ---- run the replications, drop failures ----
                t0 = time.time()
                reps = run_reps(design, pool)
                bad = failed_reps(reps)
                reps = [r for r, bd in zip(reps, bad) if not bd]
                nv = len(reps)
                if nv < 2:
                    print(f"\n=== X={running_dist} rho={rho:.1f} DGP={dgp} tauD={tauD:.1f} "
                          f"n={n} | valid {nv}/{N_SIM} -- SKIPPED")
                    continue
                # arrays indexed [replication, method/diag, bandwidth rule]
                E = np.stack([r["est"] for r in reps])
                LO = np.stack([r["lo"] for r in reps])
                HI = np.stack([r["hi"] for r in reps])
                DG = np.stack([r["dg"] for r in reps])

                print(f"\n=== X={running_dist} rho={rho:.1f} (rho_can={rho_can:+.3f}) "
                      f"DGP={dgp} tauD={tauD:.1f} n={n} | valid {nv}/{N_SIM} | "
                      f"{(time.time() - t0) / 60:.1f} min")

                ## ---- summaries per bandwidth rule ----
                for bw in BW_RULES:
                    b = BI[bw]
                    rows = [summary_row(keys, bw, m, E[:, MI[m], b], LO[:, MI[m], b],
                                        HI[:, MI[m], b], tau) for m in METHODS]
                    summ.extend(rows)
                    drow = diag_row(keys, bw, DG[:, :, b])
                    diag_rows.append(drow)
                    print_diag_line(bw, drow)
                    print_tab(pd.DataFrame(rows)[["method", "coverage", "mean_len", "median_len",
                                                  "bias", "median_bias", "mad", "rmse"]])

            ## ---- save after every design, so partial runs keep their results ----
            if summ:
                pd.DataFrame(summ).to_csv(os.path.join(OUT_DIR, f"{OUT_PREFIX}_summary.csv"), index=False)
                pd.DataFrame(diag_rows).to_csv(os.path.join(OUT_DIR, f"{OUT_PREFIX}_diagnostics.csv"), index=False)
    finally:
        if pool is not None:
            pool.shutdown()

    print(f"\nTotal time: {(time.time() - t_all) / 3600:.2f} hours")


if __name__ == "__main__":
    main()
