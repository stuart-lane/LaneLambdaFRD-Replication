"""
MASTER.PY

Replication package for "The moment is here: a generalized class of
estimators for fuzzy regression discontinuity designs", Lane (2025).

Runs the Python replication end to end:
  1. Empirical application (application/ART_replication.py)
     -> main table CSVs and the bandwidth-sensitivity figure
  2. Monte Carlo simulations (simulations/run_simulations.py)
     -> simulation summary and diagnostics CSVs
  3. LaTeX simulation tables (simulations/make_sim_tables.py)

The bias-aware Anderson-Rubin results are not produced in Python (RDHonest
has no Python port), so run the R replication for those.

Run from this folder:   python master.py
Install the requirements first:   pip install -r requirements.txt
"""

import platform
import subprocess
import sys
import time
from pathlib import Path

## ---- 1. SETTINGS ------------------------------------------------------------

RUN_APPLICATION = True
RUN_SIMULATIONS = True     # the long step: see README for runtimes
RUN_TABLES      = True

# Simulation settings (number of replications, designs, cores) are set in
# simulations/config.py.

ROOT = Path(__file__).resolve().parent


def run_script(
        folder: Path,
        script: str,
        *args: str
    ) -> float:
    """Run a script from inside its own folder, return the runtime in hours."""
    print("\n" + "=" * 70 + f"\n Running {(folder / script).relative_to(ROOT)}\n" + "=" * 70,
          flush=True)
    t0 = time.time()
    subprocess.run([sys.executable, script, *args], cwd=folder, check=True)
    return (time.time() - t0) / 3600


def format_hours(
        hours: float
    ) -> str:
    m = round(hours * 60)
    return f"{m // 60} hours {m % 60} minutes"


def check_packages() -> None:
    missing = []
    for mod in ("numpy", "scipy", "pandas", "matplotlib", "rdrobust"):
        try:
            __import__(mod)
        except ImportError:
            missing.append(mod)

    # Requires the LambdaFRD package, installed:
    #     pip install "git+https://github.com/stuart-lane/LambdaFRD.git#subdirectory=python"

    import lambdafrd  # noqa: F401
    if missing:
        sys.exit("Missing Python packages: " + ", ".join(missing) +
                 "\nInstall them with:  pip install -r requirements.txt")


def main() -> None:
    check_packages()
    start = time.time()
    timings = {}

    ## ---- 2. EMPIRICAL APPLICATION -------------------------------------------
    if RUN_APPLICATION:
        timings["Application"] = run_script(ROOT / "application", "ART_replication.py")

    ## ---- 3. MONTE CARLO SIMULATIONS -----------------------------------------
    if RUN_SIMULATIONS:
        timings["Simulations"] = run_script(ROOT / "simulations", "run_simulations.py")

    ## ---- 4. LATEX SIMULATION TABLES -----------------------------------------
    if RUN_TABLES:
        sim_out = ROOT / "simulations" / "output"
        if (sim_out / "results_master_summary.csv").exists():
            run_script(ROOT / "simulations", "make_sim_tables.py", str(sim_out))
        else:
            print(f"\nNo simulation results in {sim_out.relative_to(ROOT)}; skipping the LaTeX tables.")

    ## ---- 5. SUMMARY ---------------------------------------------------------
    total = (time.time() - start) / 3600
    print("\n" + "=" * 60)
    print("Python replication finished")
    print("-" * 60)
    print(f"Total runtime:    {format_hours(total)}")
    for name, hours in timings.items():
        print(f"  {name:<15} {format_hours(hours)}")
    print(f"OS:               {platform.system()} {platform.release()}")
    print(f"Python version:   {platform.python_version()}")
    print("Outputs:          application/output/, simulations/output/")
    print("=" * 60)


if __name__ == "__main__":
    main()
