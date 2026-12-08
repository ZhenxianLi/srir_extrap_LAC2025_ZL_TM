"""Merge results/ (all pairs) and results_extra/ (same-source pairs) into one
same-source 126-pair table: results_combined/."""
import pandas as pd, os, subprocess, sys
a = pd.read_csv("results/metrics.csv"); b = pd.read_csv("results_extra/metrics.csv")
d = pd.concat([a[a.same_source == 1], b]).dropna(subset=["toa_err_ms"])
os.makedirs("results_combined", exist_ok=True)
d.to_csv("results_combined/metrics.csv", index=False)
subprocess.run([sys.executable, "plot_results.py", "results_combined"], check=True)
