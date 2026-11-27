"""
HELPERS for run_simulations.py: setup, DGP, one replication, parallel runner
and the per-design summaries. Settings live in config.py.
"""

import os

# Single-threaded BLAS/OpenMP so the parallel workers don't oversubscribe.
# (Must be set before numpy is imported.)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import io
import sys
import warnings
from collections import Counter
from concurrent.futures import Executor
from contextlib import redirect_stdout
from functools import partial
from pathlib import Path
from typing import Any, Callable, Optional

import numpy as np
import pandas as pd
from scipy import stats

# Install LambdaFRD using
#     pip install "git+https://github.com/stuart-lane/LambdaFRD.git#subdirectory=python"
from lambdafrd import LambdaFRD
from rdrobust import rdrobust, rdbwselect

from config import (ALPHA, BW_RULES, KERNEL, LAM_RULES, N_SIM, NUM_CORES,
                    P_ORDER, RUN_LAMBDA, RUN_RDROBUST, VCE)

### ---------------------------------------------------------------------------
### SETUP
### ---------------------------------------------------------------------------

if not RUN_RDROBUST and not RUN_LAMBDA:
    raise SystemExit("Nothing to run: set RUN_RDROBUST and/or RUN_LAMBDA.")

RD_METHODS  = ["rd_conv", "rd_bc"]
LAM_METHODS = ["trK1", "trK1_bc", "trKbc1_bc"]
_active = (RD_METHODS if RUN_RDROBUST else []) + (LAM_METHODS if RUN_LAMBDA else [])
METHODS = [m for m in ["rd_conv", "trK1", "rd_bc", "trK1_bc", "trKbc1_bc"] if m in _active]  # table order
DIAGS   = ["h", "n_h", "F_stat", "F_can", "kappa_N", "psi_star", "rho_x"] + \
          [f"lambda_{nm}" for nm in LAM_RULES]

# Row positions in the per-replication arrays
MI = {m: k for k, m in enumerate(METHODS)}
BI = {b: k for k, b in enumerate(BW_RULES)}
DI = {d: k for k, d in enumerate(DIAGS)}

### ---------------------------------------------------------------------------
### PRINTING
### ---------------------------------------------------------------------------

def fmt_num(
        x: float,
        fixed: bool = False
    ) -> str:
    """3 significant digits"""
    if not np.isfinite(x):
        return str(x)
    if fixed:
        return f"{x:.3f}"
    if abs(x) >= 1000:
        return f"{x:.0f}"
    s = np.format_float_positional(x, precision=3, unique=False, fractional=False, trim="k")
    return s.rstrip(".")


def print_tab(
        df: pd.DataFrame,
        fixed_cols: tuple[str, ...] = ("coverage",)
    ) -> None:
    out = df.copy()
    for cn in df.columns:
        if pd.api.types.is_numeric_dtype(df[cn]):
            out[cn] = [fmt_num(v, fixed=cn in fixed_cols) for v in df[cn]]
    print(out.to_string(index=False))

### ---------------------------------------------------------------------------
### DGP
### ---------------------------------------------------------------------------

def base_prob(
        X: np.ndarray,
        tauD: float,
        x0: float = 0
    ) -> np.ndarray:
    # tauD = pi_+ - pi_- is the discontinuity in P(D = 1 | X) at the cutoff,
    # with pi_+ = (1 + tauD) / 2 and pi_- = (1 - tauD) / 2 (tauD = 0.4: 0.7 and 0.3).
    p1 = (1 + tauD) / 2
    p0 = 1 - p1
    return (X < x0) * p0 * np.exp(0.2 * X) + (X >= x0) * (p1 + p0 * (1 - np.exp(-0.2 * X)))


def draw_data(
        seed: int,
        tauD: float,
        n: int,
        cc: np.ndarray,
        ct: np.ndarray,
        tau: float,
        error_dist: str,
        running_dist: str,
        rho: float,
        x0: float = 0
    ) -> dict:
    rng = np.random.default_rng(seed)
    if running_dist == "uniform":
        X = rng.uniform(-1, 1, n)
    elif running_dist == "normal":
        X = rng.normal(0, 1, n)
    else:
        raise ValueError(f"Unknown running_dist '{running_dist}': use 'uniform' or 'normal'.")
    Z1 = rng.normal(size=n)
    Z0 = rng.normal(size=n)
    if error_dist == "t":
        U = stats.t.ppf(stats.norm.cdf(Z1), df=4) * (0.3 * stats.norm.ppf(0.75)) / stats.t.ppf(0.75, df=4)
    else:
        U = 0.3 * Z1
    eps = rho * Z1 + np.sqrt(1 - rho ** 2) * Z0
    g = stats.norm.ppf(np.clip(base_prob(X, tauD, x0), 1e-12, 1 - 1e-12))
    D = (g + eps >= 0).astype(float)
    Xm = np.vander(X, 6, increasing=True)          # [1, X, ..., X^5]
    Y = (Xm @ cc) * (X < x0) + (Xm @ ct) * (X >= x0) + tau * D + U
    return dict(Y=Y, D=D, X=X, U=U, x0=x0)


## True canonical correlation near the cutoff: corr(U, D - pi(X)), |X| <= 0.05
def canonical_rho(
        tauD: float,
        cc: np.ndarray,
        ct: np.ndarray,
        tau: float,
        error_dist: str,
        running_dist: str,
        rho: float
    ) -> float:
    d = draw_data(99991, tauD, 400000, cc, ct, tau, error_dist, running_dist, rho)
    near = np.abs(d["X"]) <= 0.05
    return np.corrcoef(d["U"][near], (d["D"] - base_prob(d["X"], tauD))[near])[0, 1]

### ---------------------------------------------------------------------------
### ONE REPLICATION
### ---------------------------------------------------------------------------

def fail(
        *msg: Any
    ) -> dict:
    return {"fail": "".join(str(m) for m in msg)}


def quiet(
        fun: Callable,
        *args: Any,
        **kwargs: Any
    ) -> Any:
    """Call fun without its warnings or console messages."""
    with redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return fun(*args, **kwargs)


def one_rep(
        i: int,
        design: dict
    ) -> dict:
    dat = draw_data(1000 + i, design["tauD"], design["n"], design["cc"], design["ct"],
                    design["tau"], design["error_dist"], design["running_dist"], design["rho"])
    try:
        bws = quiet(rdbwselect, dat["Y"], dat["X"], fuzzy=dat["D"], all=True,
                    kernel=KERNEL, p=P_ORDER).bws
    except Exception as e:
        return fail("rdbwselect: ", e)

    est = np.full((len(METHODS), len(BW_RULES)), np.nan)
    lo = est.copy()
    hi = est.copy()
    dg = np.full((len(DIAGS), len(BW_RULES)), np.nan)
    z = stats.norm.ppf(1 - ALPHA / 2)

    for bw in BW_RULES:
        b = BI[bw]
        h = float(bws.loc[bw, "h (left)"])
        dg[DI["h"], b] = h
        dg[DI["n_h"], b] = np.sum(np.abs(dat["X"]) <= h)

        ## ---- rdrobust: rd_conv and rd_bc (h = b) ----
        if RUN_RDROBUST:
            try:
                rd = quiet(rdrobust, dat["Y"], dat["X"], fuzzy=dat["D"], h=h, b=h,
                           kernel=KERNEL, p=P_ORDER, vce=VCE)
            except Exception as e:
                return fail("rdrobust: ", e)
            c_conv, c_bc = rd.coef.iloc[0, 0], rd.coef.iloc[1, 0]
            se_conv, se_rob = rd.se.iloc[0, 0], rd.se.iloc[2, 0]
            est[MI["rd_conv"], b] = c_conv
            est[MI["rd_bc"], b] = c_bc
            lo[MI["rd_conv"], b] = c_conv - z * se_conv
            hi[MI["rd_conv"], b] = c_conv + z * se_conv
            lo[MI["rd_bc"], b] = c_bc - z * se_rob
            hi[MI["rd_bc"], b] = c_bc + z * se_rob

        ## ---- lambda class: trK1, trK1_bc, trKbc1_bc; also F_stat / F_can ----
        rules = list(LAM_RULES) if RUN_LAMBDA else ["trK1"]   # trK1 call kept for F-tilde
        for nm in rules:
            lr = LAM_RULES[nm]
            try:
                f = quiet(LambdaFRD, dat["Y"], dat["X"], fuzzy=dat["D"], c=dat["x0"], h=h, b=h,
                          alpha_rule=lr["rule"], psi=lr["psi"],
                          trace_weight=lr["tw"], trace_target=lr["target"],
                          p=P_ORDER, kernel=KERNEL, alpha=ALPHA, vce=VCE)
            except Exception as e:
                if RUN_LAMBDA:
                    return fail(f"LambdaFRD [{nm}, {bw}]: ", e)
                continue   # F-tilde only: a failure does not drop the rep
            dg[DI[f"lambda_{nm}"], b] = f["lambda"]

            if nm == "trK1":
                dg[DI["F_stat"], b] = f["F_stat"]
                dg[DI["F_can"], b] = f["G_P"] / f["C_P"]
                dg[DI["kappa_N"], b] = f["kappa_N"]
                dg[DI["psi_star"], b] = f["psi_star"]
                dg[DI["rho_x"], b] = f["rho_cross"]
                if RUN_LAMBDA:
                    ## Conventional estimate and CI at lambda*
                    est[MI["trK1"], b] = f["tau_lambda"]
                    lo[MI["trK1"], b] = f["ci_lower_conv"]
                    hi[MI["trK1"], b] = f["ci_upper_conv"]
                    ## Bias-corrected estimate and Wald BC interval at lambda*
                    est[MI["trK1_bc"], b] = f["tau_BC"]
                    lo[MI["trK1_bc"], b] = f["ci_lower_BC"]
                    hi[MI["trK1_bc"], b] = f["ci_upper_BC"]
            else:
                ## Bias-corrected estimate and Wald BC interval at lambda*_BC
                est[MI["trKbc1_bc"], b] = f["tau_BC"]
                lo[MI["trKbc1_bc"], b] = f["ci_lower_BC"]
                hi[MI["trKbc1_bc"], b] = f["ci_upper_BC"]

    return dict(est=est, lo=lo, hi=hi, dg=dg)


def safe_rep(
        i: int,
        design: dict
    ) -> dict:
    """one_rep, with any unexpected error turned into a failed replication."""
    try:
        return one_rep(i, design)
    except Exception as e:
        return fail(type(e).__name__, ": ", e)

### ---------------------------------------------------------------------------
### PARALLEL RUNNER
### ---------------------------------------------------------------------------

def run_reps(
        design: dict,
        pool: Optional[Executor]
    ) -> list[dict]:
    reps = range(1, N_SIM + 1)
    fun = partial(safe_rep, design=design)
    if pool is None:
        return [fun(i) for i in reps]
    return list(pool.map(fun, reps, chunksize=max(1, N_SIM // (4 * NUM_CORES))))


def failed_reps(
        reps: list[dict]
    ) -> list[bool]:
    """Which replications failed, prints the most common error messages."""
    bad = [r is None or "fail" in r for r in reps]
    if any(bad):
        msgs = Counter(r["fail"] if r is not None else "NULL result (worker died?)"
                       for r, bd in zip(reps, bad) if bd)
        print(f"  {sum(bad)} failed replications; most common errors:")
        for msg, k in msgs.most_common(3):
            print(f"    [{k}] {msg}")
    return bad

### ---------------------------------------------------------------------------
### PER-DESIGN SUMMARIES
### ---------------------------------------------------------------------------

def nanmedian(
        v: np.ndarray
    ) -> float:
    v = np.asarray(v, float)
    v = v[~np.isnan(v)]
    return np.median(v) if v.size else np.nan


def summary_row(
        keys: dict,
        bw: str,
        m: str,
        e: np.ndarray,
        l: np.ndarray,
        u: np.ndarray,
        tau: float
    ) -> dict:
    """One row of the summary CSV: estimates e and interval limits l, u over reps.
    `keys` is a dict identifying the design."""
    q25, q75 = np.quantile(e, [0.25, 0.75])
    return dict(
        **keys, bw_rule=bw, method=m,
        valid=len(e), coverage=np.mean((l <= tau) & (u >= tau)),
        mean_len=np.mean(u - l), median_len=np.median(u - l),
        bias=np.mean(e) - tau, median_bias=np.median(e) - tau,
        sd=np.std(e, ddof=1), mad=np.median(np.abs(e - tau)),
        rmse=np.sqrt(np.mean((e - tau) ** 2)),
        iqr=q75 - q25)


def diag_row(
        keys: dict,
        bw: str,
        d: np.ndarray
    ) -> dict:
    """One row of the diagnostics CSV: medians over reps (rows of d) of each diagnostic."""
    med = {nm: nanmedian(d[:, DI[nm]]) for nm in DIAGS}
    fc = d[:, DI["F_can"]]
    fc = fc[~np.isnan(fc)]
    return dict(**keys, bw_rule=bw, **med,
                F_can_q10=np.quantile(fc, 0.1) if fc.size else np.nan)


def print_diag_line(
        bw: str,
        row: dict
    ) -> None:
    print(f"  [{bw}] median h={row['h']:.3f}  F_stat={row['F_stat']:.1f}  "
          f"F_can={row['F_can']:.1f}  kappa_N={row['kappa_N']:.3f}  "
          f"rho_x={row['rho_x']:.3f}  lambda: trK1={row['lambda_trK1']:.4f} "
          f"trKbc1={row['lambda_trKbc1']:.4f}")
