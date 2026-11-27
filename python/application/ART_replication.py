"""
ART_REPLICATION.PY
"""

import io
import sys
import warnings
from contextlib import redirect_stdout
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from rdrobust import rdrobust as _rdrobust

sys.dont_write_bytecode = True

# This script:  <root>/Replication/python/application/ART_replication.py
# Package:      <root>/LambdaFRD/python/lambdafrd/ (used if lambdafrd is not installed)
SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]

try:
    from lambdafrd import LambdaFRD, LambdaFRDResults
except ImportError:
    sys.path.insert(0, str(ROOT / "LambdaFRD" / "python"))
    from lambdafrd import LambdaFRD, LambdaFRDResults  # noqa: E402


def rdrobust(
        *args: Any,
        **kwargs: Any
    ) -> Any:
    """rdrobust without its 'Mass points detected' console messages."""
    with redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return _rdrobust(*args, **kwargs)


# ---- Settings ---------------------------------------------------------------

DATA_FILE = SCRIPT_DIR / "ART.dta"
OUT_DIR = SCRIPT_DIR / "output"

OUTCOME = "test_18_24"    # retention in care at 18-24 months
TREATMENT = "art_6m"      # ART initiation within six months
RUNNING = "cd4"           # first CD4 count
CUTOFF = 350

bw_rules = ["mserd", "cerrd"]        # rdrobust bandwidth selectors for the table
bw_grid = np.arange(40, 151, 5.0)    # bandwidth grid for the figure


# ---- Data -------------------------------------------------------------------

d = pd.read_stata(DATA_FILE, convert_categoricals=False)
d = d.dropna(subset=[OUTCOME, TREATMENT, RUNNING]).reset_index(drop=True)

# x >= 0 is the ineligible side (CD4 >= 350); eligibility is CD4 < 350.
x = d[RUNNING].to_numpy(float) - CUTOFF
y = d[OUTCOME].to_numpy(float)
D = d[TREATMENT].to_numpy(float)
print(f"N = {len(y)}")


# ---- Data-driven bandwidths -------------------------------------------------

base = pd.DataFrame({"rule": bw_rules, "h": np.nan})
for i, rule in enumerate(bw_rules):
    bws = rdrobust(y, x, fuzzy=D, bwselect=rule, masspoints="adjust").bws
    base.loc[i, "h"] = float(bws.iloc[0, 0])
print("\nSelected bandwidths:")
print(base.to_string(index=False))

# Mass-point adjustment check at the MSE-optimal bandwidth
h0 = base.loc[base["rule"] == "mserd", "h"].iloc[0]
a = rdrobust(y, x, fuzzy=D, h=h0, b=h0, masspoints="off")
b = rdrobust(y, x, fuzzy=D, h=h0, b=h0, masspoints="adjust")
print(f"\nMass-point check at h = {h0:.5f} (coef rows, then se rows):")
print(pd.DataFrame({
    "off": np.concatenate([a.coef.iloc[:, 0], a.se.iloc[:, 0]]),
    "adjust": np.concatenate([b.coef.iloc[:, 0], b.se.iloc[:, 0]]),
}).to_string())


# ---- Estimators at a given bandwidth (h = b) --------------------------------

def est_row(
        h: float,
        method: str,
        estimate: float,
        lower: float,
        upper: float,
        lam: float = np.nan
    ) -> dict:
    """One row of the estimates table."""
    return {"h": h, "b": h, "method": method, "lambda": lam, "estimate": estimate,
            "lower": lower, "upper": upper, "length": upper - lower}


def fit(
        h: float
    ) -> list[dict]:
    """rdrobust and lambda-class estimates at bandwidth h."""
    rd = rdrobust(y, x, fuzzy=D, h=h, b=h)

    def lambda_fit(
            target: str
        ) -> LambdaFRDResults:
        return LambdaFRD(y, x, D,
                         h=h,
                         b=h,
                         alpha_rule="trace",
                         psi=1,
                         trace_weight="kernel",
                         trace_target=target,
                         vce="nn")

    f_un = lambda_fit("uncorrected")  # lambda* (uncorrected ratio-bias target)
    f_bc = lambda_fit("bc")           # lambda*_BC (bias-corrected target)

    return [
        est_row(h, "FRD conventional",
                rd.coef.iloc[0, 0], rd.ci.iloc[0, 0], rd.ci.iloc[0, 1]),
        est_row(h, "FRD BC",  # BC estimate with robust CI
                rd.coef.iloc[1, 0], rd.ci.iloc[2, 0], rd.ci.iloc[2, 1]),
        est_row(h, "Lambda unBC",
                f_un["tau_lambda"], f_un["ci_lower_conv"], f_un["ci_upper_conv"], f_un["lambda"]),
        est_row(h, "Lambda BC (uncorrected target)",
                f_un["tau_BC"], f_un["ci_lower_BC"], f_un["ci_upper_BC"], f_un["lambda"]),
        est_row(h, "Lambda BC (BC target)",
                f_bc["tau_BC"], f_bc["ci_lower_BC"], f_bc["ci_upper_BC"], f_bc["lambda"]),
    ]


# Grid for the figure, plus the exact selected bandwidths for the table.
grid = np.sort(np.unique(np.concatenate([bw_grid, base["h"].to_numpy()])))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    r = pd.DataFrame([row for h in grid for row in fit(h)])


# ---- First-stage and OLS (SRD, lambda = 0) diagnostics ----------------------

def diagnostics_at(
        h: float
    ) -> tuple[dict, dict]:
    """First-stage jump and F, and the weighted OLS (lambda = 0) estimate."""
    ii = np.abs(x) < h
    u = x[ii] / h
    Z = (u >= 0).astype(float)
    w = 1 - np.abs(u)  # triangular kernel weights

    # Sharp RD on the TREATMENT; sign flipped so the jump is eligible minus ineligible.
    f1 = rdrobust(D, x, h=h, b=h)
    coef1, se1 = f1.coef.iloc[0, 0], f1.se.iloc[0, 0]
    first_stage = {"h": h, "n": int(ii.sum()), "jump": -coef1, "F_NN": (coef1 / se1) ** 2}

    # Weighted OLS of Y on D with side-specific linear trends (the lambda = 0 estimator).
    V = np.column_stack([np.ones(ii.sum()), (1 - Z) * u, Z * u, D[ii]])
    sw = np.sqrt(w)
    beta = np.linalg.lstsq(V * sw[:, None], y[ii] * sw, rcond=None)[0]
    return first_stage, {"h": h, "OLS_structural": beta[3]}


with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    dg = [diagnostics_at(h) for h in grid]
fs = pd.DataFrame([g[0] for g in dg])
o = pd.DataFrame([g[1] for g in dg])


# ---- Main table -------------------------------------------------------------

tab = pd.concat([
    r[np.isclose(r["h"], row["h"])].assign(rule=row["rule"])
    for _, row in base.iterrows()
])[["rule"] + list(r.columns)]
diagnostics = base.merge(fs, on="h")[["h", "rule", "n", "jump", "F_NN"]]

print("\nMAIN TABLE")
with pd.option_context("display.width", 200, "display.precision", 6):
    print(tab.to_string(index=False))
    print()
    print(diagnostics.to_string(index=False))
print("(Bias-aware AR set: not computed in Python. See Replication/R/application/run_application.R.)")


# ---- Save results -----------------------------------------------------------

OUT_DIR.mkdir(exist_ok=True)
tab.to_csv(OUT_DIR / "main_table_estimates.csv", index=False)
diagnostics.to_csv(OUT_DIR / "main_table_diagnostics.csv", index=False)
r.to_csv(OUT_DIR / "figure_estimates.csv", index=False)
fs.to_csv(OUT_DIR / "figure_first_stage.csv", index=False)
o.to_csv(OUT_DIR / "figure_SRD.csv", index=False)


# ---- Figure -----------------------------------------------------------------

def lw(
        lwd: float
    ) -> float:
    """R line width to matplotlib points."""
    return 0.75 * lwd


def plot_bc(
        r: pd.DataFrame,
        fs: pd.DataFrame,
        o: pd.DataFrame,
        base: pd.DataFrame
    ) -> plt.Figure:
    """Bandwidth-sensitivity figure with legend."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "font.size": 9.5,
    })
    fig, ax = plt.subplots(figsize=(6.8, 4.1))
    ax.set_xlim(40, 150)
    ax.set_ylim(-2, 6)
    ax.set_yticks([-2, 0, 2, 4, 6])
    ax.set_xlabel("Bandwidth (CD4 cells per microlitre)")
    ax.set_ylabel("Retention effect")

    # Bias-corrected estimators: shaded CI band, dashed limits, solid estimate.
    bc_methods = ["FRD BC", "Lambda BC (uncorrected target)", "Lambda BC (BC target)"]
    bc_cols = ["#333333", "#D55E00", "#0072B2"]
    for method, col in zip(bc_methods, bc_cols):
        z = r[r["method"] == method]
        ax.fill_between(z["h"], z["lower"], z["upper"], color=col, alpha=0.08, linewidth=0)
        ax.plot(z["h"], z["lower"], color=col, linestyle="--", linewidth=lw(0.65))
        ax.plot(z["h"], z["upper"], color=col, linestyle="--", linewidth=lw(0.65))
        ax.plot(z["h"], z["estimate"], color=col, linewidth=lw(1.8))

    # Uncorrected estimators: dotted limits, dashed estimate.
    un_methods = ["FRD conventional", "Lambda unBC"]
    un_cols = ["#333333", "#0072B2"]
    for method, col in zip(un_methods, un_cols):
        z = r[r["method"] == method]
        ax.plot(z["h"], z["lower"], color=col, linestyle=":", linewidth=lw(0.7))
        ax.plot(z["h"], z["upper"], color=col, linestyle=":", linewidth=lw(0.7))
        ax.plot(z["h"], z["estimate"], color=col, linestyle="--", linewidth=lw(1.5))

    ax.plot(o["h"], o["OLS_structural"], color="#009E73", linestyle="--", linewidth=lw(2))  # SRD
    ax.plot(fs["h"], fs["F_NN"], color="#AA4499", linestyle="-.", linewidth=lw(1.8))       # first-stage F

    ax.axhline(0, linestyle=":", color="#666666", linewidth=lw(1))
    ax.axvline(base.loc[base["rule"] == "mserd", "h"].iloc[0], linestyle="--", color="#999999", linewidth=lw(1))
    ax.axvline(base.loc[base["rule"] == "cerrd", "h"].iloc[0], linestyle="-.", color="#999999", linewidth=lw(1))

    handles = [
        Line2D([], [], color="#333333", linestyle="--", linewidth=1.2),
        Line2D([], [], color="#0072B2", linestyle="--", linewidth=1.2),
        Line2D([], [], color="#333333", linewidth=1.2),
        Line2D([], [], color="#D55E00", linewidth=1.2),
        Line2D([], [], color="#0072B2", linewidth=1.2),
        Line2D([], [], color="#009E73", linestyle="--", linewidth=1.2),
        Line2D([], [], color="#AA4499", linestyle="-.", linewidth=1.2),
    ]
    labels = [
        r"$\hat{\tau}_1$",
        r"$\hat{\tau}_{\lambda^*}$",
        r"$\hat{\tau}_1^{\mathrm{BC}}$",
        r"$\hat{\tau}_{\lambda^*}^{\mathrm{BC}}$",
        r"$\hat{\tau}_{\lambda^*_{\mathrm{BC}}}^{\mathrm{BC}}$",
        r"$\hat{\tau}_{\mathrm{SRD}}$",
        r"$F$",
    ]
    ax.legend(handles, labels, loc="upper right", frameon=False, fontsize=9,
              handlelength=2.2, labelspacing=0.35)
    fig.tight_layout()
    return fig


fig = plot_bc(r, fs, o, base)
fig.savefig(OUT_DIR / "ART_bandwidth.pdf")
fig.savefig(OUT_DIR / "ART_bandwidth.png", dpi=200)
plt.close(fig)
print(f"\nCreated {OUT_DIR}/main_table_*.csv, figure_*.csv and ART_bandwidth.pdf/.png.")
