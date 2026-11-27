"""
make_sim_tables.py
==================

Build the LaTeX simulation tables for the paper from the CSV
files written by the simulation scripts.

Inputs (only SUMMARY_CSV is required; cells from a missing file print as \\TBD):
  SUMMARY_CSV : one row per design x bandwidth rule x method
                (running_dist, rho, dgp, tauD, n, bw_rule, method, valid,
                 coverage, mean_len, median_len, bias, median_bias, mad, rmse, ...)
  DIAG_CSV    : one row per design x bandwidth rule, with the median F_stat
                (F-tilde in the panel headers)
  AR_CSV      : one row per design, with the bias-aware AR results
                (coverage, median_len_finite, prop_unbounded)

Output: OUT_TEX, one table per (endogeneity level, DGP). Each table has four
panels: +|rho| and -|rho|, each at both sample sizes.

Edit the CONFIGURATION block and run:   python make_sim_tables.py [csv_folder]
"""

import math
import os
import sys
from typing import Any, Optional

import pandas as pd

# =============================================================================
# CONFIGURATION — edit here
# =============================================================================

# Folder holding the simulation CSVs (and receiving the .tex). Default: output/
# next to this script, or pass another folder:  python make_sim_tables.py <folder>
OUTPUT_DIR  = os.path.join(sys.argv[1] if len(sys.argv) > 1
                           else os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"), "")
SUMMARY_CSV = f"{OUTPUT_DIR}results_master_summary.csv"
DIAG_CSV    = f"{OUTPUT_DIR}results_master_diagnostics.csv"   # None if not available
AR_CSV      = f"{OUTPUT_DIR}results_master_ar.csv"            # None if not available
AR_CSV      = None
OUT_TEX     = f"{OUTPUT_DIR}simulation_tables.tex"

RUNNING_DIST = "uniform"     # None to use every row regardless of running_dist

# Rows of each panel: (method name in the CSV, LaTeX label)
ROWS = [
    ("rd_conv",   r"$\hat{\tau}_1$"),
    ("trK1",      r"$\hat{\tau}_{\lambda^*}$"),
    ("rd_bc",     r"$\hat{\tau}_1^{\BC}$"),
    ("trK1_bc",   r"$\hat{\tau}_{\lambda^*}^{\BC}$"),
    ("trKbc1_bc", r"$\hat{\tau}_{\lambda^*_{\BC}}^{\BC}$"),
]
INCLUDE_AR = True
AR_LABEL   = r"$AR_{\BA}$"

# Endogeneity levels: |rho| -> name used in the caption. One table per level
# and DGP; panels are +|rho| then -|rho|, each at every sample size in NS.
LEVELS = [(0.2, "Weak"), (0.5, "Medium"), (0.8, "Strong")]
DGPS   = [1, 2]                                  # 1 = Lee, 2 = Ludwig-Miller
DGP_CITE = {1: r"\citet{lee2008randomized}", 2: r"\citet{ludwig2007does}"}
NS     = [500, 1500]
TAU_D  = 0.4                                     # first-stage jump tau^D = pi_+ - pi_-
BW_RULES = ["mserd", "cerrd"]                    # column groups: MSE, then CER

MISSING = r"\TBD"     # printed for any cell whose result is not in the CSVs

# {N} is replaced by the number of replications (the 'valid' column).
NOTES = r"""\item \textit{Notes:} {N} replications per parameter configuration. Weak, medium and strong endogeneity correspond to $|\rho| = 0.2$, $0.5$, and $0.8$ respectively. The probability discontinuity at the cutoff is $\tau^D = {TAU_D}$, $n$ is the sample size and $\tilde{F}$ is the median first-stage $F$-statistic within the bandwidth window. All estimators use the triangular kernel, $p=1$, and $q=2$ and $h=h_b$ where appropriate. $\hat\tau_1$ and $\hat\tau_1^{\BC}$ denote the conventional and bias-corrected estimators, $\hat\tau_{\lambda^*}$ and $\hat\tau_{\lambda^*}^{\BC}$ denote the conventional and bias-corrected $\lambda$-class estimators with $\lambda = \lambda^*$, and $\hat\tau_{\lambda^*_{\BC}}^{\BC}$ is the bias-corrected $\lambda$-class estimator with $\lambda = \lambda^*_{\BC}$. All are computed with MSE- and CER-optimal bandwidths. B, MB, MAE, and RMSE denote bias, median bias, median absolute error, and root mean squared error. Cov., MdL and MeL denote coverage, median length, and mean length. For $AR_{\BA}$, MdL is the median length over bounded, nonempty sets only, and so understates typical length when many sets are unbounded, MeL reports the percentage of unbounded sets, and coverage is the acceptance rate of the test at the true $\tau$. $AR_{\BA}$ uses its own bandwidth, so its results do not depend on  either the MSE or CER-optimal bandwidth rule. The smoothness bound is the \texttt{RDHonest} default rule of thumb. Values of absolute size 1000 or more are reported as $>10^k$ (or $<-10^k$), where $k$ is their order of magnitude."""

# =============================================================================
# FORMATTING
# =============================================================================

DASH = r"\multicolumn{1}{c}{--}"


def is_num(
        x: Any
    ) -> bool:
    return x is not None and not (isinstance(x, float) and math.isnan(x))


def mc(
        s: str
    ) -> str:
    return r"\multicolumn{1}{c}{%s}" % s


def num(
        x: Optional[float]
    ) -> str:
    """About 3 significant figures: 2 decimals below 10, 1 below 100, 0 below
    1000; |x| >= 1000 as >10^k or <-10^k. Negatives are set in math mode."""
    if not is_num(x):
        return MISSING
    if math.isinf(x):
        return mc(r"$\infty$" if x > 0 else r"$-\infty$")
    a = abs(x)
    if round(a, 2) < 10:
        s = "%.2f" % a
    elif round(a, 1) < 100:
        s = "%.1f" % a
    elif round(a) < 1000:
        s = "%.0f" % a
    else:
        k = int(math.floor(math.log10(a)))
        return mc(r"$>10^{%d}$" % k if x > 0 else r"$<-10^{%d}$" % k)
    if x < 0 and float(s) != 0:
        return "$-%s$" % s
    return s


def pct(
        x: Optional[float]
    ) -> str:
    return MISSING if not is_num(x) else "%.1f" % (100 * x)


def row(
        label: str,
        cells: list[str]
    ) -> str:
    return "  " + label + " & " + " & ".join(cells) + r" \\"


# =============================================================================
# LOAD
# =============================================================================

missing_log = []
key_misses = {}        # (file, column) -> requested values that matched nothing
NUM_KEYS = ("rho", "taud", "dgp", "n")
STR_KEYS = ("bw_rule", "method", "running_dist")


def load(
        path: Optional[str],
        required: bool = False
    ) -> Optional[pd.DataFrame]:
    if path is None or not os.path.exists(path):
        if required:
            sys.exit(f"Cannot find {path!r} (set SUMMARY_CSV in the configuration block; "
                     f"working directory is {os.getcwd()!r}).")
        if path is not None:
            print(f"Note: {path!r} not found; the cells it supplies will be {MISSING}.")
        return None
    df = pd.read_csv(path, sep=None, engine="python")
    df.columns = [str(c).strip().strip('"').lower() for c in df.columns]
    df.attrs["name"] = os.path.basename(path)

    if "jump" in df.columns and "taud" not in df.columns:
        df["taud"] = 2 * pd.to_numeric(df.pop("jump"), errors="coerce") - 1
    for c in STR_KEYS:
        if c in df.columns:
            df[c] = df[c].astype(str).str.strip().str.strip('"').str.lower()
    for c in NUM_KEYS:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    if RUNNING_DIST is not None and "running_dist" in df.columns:
        keep = df.running_dist == RUNNING_DIST.lower()
        if not keep.any():
            print(f"Warning: no rows in {path!r} have running_dist == {RUNNING_DIST!r} "
                  f"(found {sorted(df.running_dist.unique())}); ignoring that filter.")
        else:
            df = df[keep].copy()
    print(f"Loaded {path!r}: {len(df)} rows")
    return df


def pick(
        df: Optional[pd.DataFrame],
        what: str,
        **key: Any
    ) -> Optional[pd.Series]:
    """Return the single matching row (the last one if a CSV has duplicates)."""
    if df is None:
        missing_log.append(what)
        return None
    m = pd.Series(True, index=df.index)
    for k, v in key.items():
        if k not in df.columns:
            key_misses.setdefault((df.attrs["name"], k), set()).add("<column missing>")
            missing_log.append(what)
            return None
        hit = ((df[k] - float(v)).abs() < 1e-6) if k in NUM_KEYS else (df[k] == str(v).lower())
        if not hit.any():
            key_misses.setdefault((df.attrs["name"], k), set()).add(v)
        m &= hit
    sub = df[m]
    if sub.empty:
        missing_log.append(what)
        return None
    if len(sub) > 1:
        print(f"Warning: {len(sub)} rows for {what}; using the last one.")
    return sub.iloc[-1]


summ = load(SUMMARY_CSV, required=True)
diag = load(DIAG_CSV)
ar = load(AR_CSV) if INCLUDE_AR else None

# =============================================================================
# BUILD
# =============================================================================

HEAD = r"""\begin{table}[htbp]
\centering
\begin{threeparttable}
\caption{%(cap)s}
\label{%(lab)s}
\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{tabular}{l c c c c c c c c c c c c c c}
\toprule
& \multicolumn{7}{c}{MSE-optimal bandwidth} & \multicolumn{7}{c}{CER-optimal bandwidth} \\
\cmidrule(lr){2-8}\cmidrule(lr){9-15}
& \multicolumn{4}{c}{Point estimator} & \multicolumn{3}{c}{Nominal 95\%% CI} & \multicolumn{4}{c}{Point estimator} & \multicolumn{3}{c}{Nominal 95\%% CI} \\
\cmidrule(lr){2-5}\cmidrule(lr){6-8}\cmidrule(lr){9-12}\cmidrule(lr){13-15}
Est. & {B} & {MB} & {MAE} & {RMSE} & {Cov.} & {MdL} & {MeL} & {B} & {MB} & {MAE} & {RMSE} & {Cov.} & {MdL} & {MeL} \\
\midrule"""

FOOT = r"""\bottomrule
\end{tabular}
\begin{tablenotes}[flushleft]
\footnotesize
%s
\end{tablenotes}
\end{threeparttable}
\end{table}
"""


def method_cells(
        dgp: int,
        rho: float,
        n: int,
        bw: str,
        method: str
    ) -> list[str]:
    r = pick(summ, f"summary: dgp={dgp} rho={rho} n={n} {bw} {method}",
             dgp=dgp, rho=rho, taud=TAU_D, n=n, bw_rule=bw, method=method)
    if r is None:
        return [MISSING] * 7
    return [num(r.bias), num(r.median_bias), num(r.mad), num(r.rmse),
            pct(r.coverage), num(r.median_len), num(r.mean_len)]


def ar_cells(
        dgp: int,
        rho: float,
        n: int
    ) -> list[str]:
    r = pick(ar, f"AR: dgp={dgp} rho={rho} n={n}", dgp=dgp, rho=rho, taud=TAU_D, n=n)
    if r is None:
        inf = [MISSING] * 3
    else:
        mdl = r.get("median_len_finite")
        unb = r.get("prop_unbounded")
        inf = [pct(r.coverage),
               mc("--" if not is_num(mdl) else num(mdl)),
               mc(r"%.1f\%%" % (100 * unb)) if is_num(unb) else MISSING]
    return ([DASH] * 4 + inf) * 2          # same AR results in both column groups


def f_tilde(
        dgp: int,
        rho: float,
        n: int,
        bw: str
    ) -> str:
    r = pick(diag, f"F-tilde: dgp={dgp} rho={rho} n={n} {bw}",
             dgp=dgp, rho=rho, taud=TAU_D, n=n, bw_rule=bw)
    if r is None or "f_stat" not in r.index or not is_num(r["f_stat"]):
        return MISSING
    return "%.1f" % r["f_stat"]           # column names are lower-cased on loading


def build_table(
        level: float,
        name: str,
        dgp: int
    ) -> str:
    cap = r"%s endogeneity: %s design" % (name, DGP_CITE[dgp])
    lab = "table dgp%d_rho%s" % (dgp, ("%.1f" % level).replace(".", ""))
    out = ["% " + "=" * 69, "%  " + cap, "% " + "=" * 69, HEAD % {"cap": cap, "lab": lab}]
    panels = [(s * level, n) for s in (1, -1) for n in NS]
    for k, (rho, n) in enumerate(panels):
        out.append(r"\multicolumn{15}{l}{\underline{\emph{$\rho = %g$, $n = %d$, "
                   r"$\tilde{F}_{\MSE} = %s$, $\tilde{F}_{\CER} = %s$}}} \\[1pt]"
                   % (rho, n, f_tilde(dgp, rho, n, BW_RULES[0]),
                      f_tilde(dgp, rho, n, BW_RULES[1])))
        for method, label in ROWS:
            out.append(row(label, sum((method_cells(dgp, rho, n, bw, method)
                                       for bw in BW_RULES), [])))
        if INCLUDE_AR:
            out.append(row(AR_LABEL, ar_cells(dgp, rho, n)))
        if k < len(panels) - 1:
            out.append(r"\addlinespace[3pt]")
    out.append(FOOT % NOTES_FILLED)
    return "\n".join(out)


n_rep = int(summ["valid"].max()) if "valid" in summ.columns else None
NOTES_FILLED = NOTES.replace("{N}", f"{n_rep:,}" if n_rep else MISSING) \
                    .replace("{TAU_D}", "%g" % TAU_D)
if "valid" in summ.columns and summ["valid"].nunique() > 1:
    print(f"Note: 'valid' varies across rows ({summ['valid'].min()}-{summ['valid'].max()}); "
          f"the notes report the maximum.")

PREAMBLE = "% Generated by make_sim_tables.py from " + os.path.basename(SUMMARY_CSV) + "\n" + r"""% Requires booktabs, threeparttable and natbib. The \provide... lines only
% take effect if the macros are not already defined in the paper's preamble.
\providecommand{\BC}{\mathrm{BC}}
\providecommand{\BA}{\mathrm{BA}}
\providecommand{\MSE}{\mathrm{MSE}}
\providecommand{\CER}{\mathrm{CER}}
\providecommand{\TBD}{\textbf{TBD}}
"""

tables = [build_table(level, name, dgp) for level, name in LEVELS for dgp in DGPS]
with open(OUT_TEX, "w") as fh:
    fh.write(PREAMBLE + "\n" + "\n\n".join(tables))

print(f"Wrote {OUT_TEX}: {len(tables)} tables.")
if missing_log:
    print(f"{len(missing_log)} results not found (printed as {MISSING}), e.g.:")
    for w in missing_log[:10]:
        print("   ", w)
if key_misses:
    print("\nValues requested by the configuration that do not appear in the CSVs:")
    frames = {d.attrs.get("name"): d for d in (summ, diag, ar) if d is not None}
    for (fname, col), vals in sorted(key_misses.items()):
        d = frames.get(fname)
        have = sorted(d[col].dropna().unique().tolist()) if d is not None and col in d.columns else "-"
        print(f"  {fname} / {col}: requested {sorted(map(str, vals))}; file has {have}")
    print("Edit the CONFIGURATION block (or the CSV) so these match.")