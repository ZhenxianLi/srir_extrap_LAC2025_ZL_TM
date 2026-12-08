"""Merge results/ (all pairs) and results_extra/, results_combo/ (same-source pairs)
into one same-source 126-pair table: results_combined/."""
import pandas as pd, os, subprocess, sys
a = pd.read_csv("results/metrics.csv")
parts = [a[a.same_source == 1]] + [pd.read_csv(f"{d}/metrics.csv") for d in ("results_extra", "results_combo")
                                   if os.path.exists(f"{d}/metrics.csv")]
d = pd.concat(parts).dropna(subset=["toa_err_ms"])
os.makedirs("results_combined", exist_ok=True)
d.to_csv("results_combined/metrics.csv", index=False)
subprocess.run([sys.executable, "plot_results.py", "results_combined"], check=True)
