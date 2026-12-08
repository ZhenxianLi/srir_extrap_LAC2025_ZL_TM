"""Plot/summarise results/metrics.csv: error vs extrapolation distance and per-band bars."""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1] if len(sys.argv) > 1 else "results"
df = pd.read_csv(os.path.join(out, "metrics.csv"))
methods = list(dict.fromkeys(df.method))
bands = [int(c.split("_")[-1]) for c in df.columns if c.startswith("E_err_")]
COL = {"joint_rd": "#17becf", "joint_rd_xds500": "#000000", "lac_dir_xds500": "#e377c2", "no_extrap": "#888888", "lac": "#1f77b4", "lac_dir": "#ff7f0e", "joint": "#2ca02c", "lac_tuned": "#9467bd", "pw_eq": "#d62728", "gf20": "#8c564b"}
dist_col = "rel_dist_m"
bins = np.array([0, 0.75, 1.5, 2.25, 3.0, 4.0, 6.0])

def binned(d, col):
    x = pd.cut(d[dist_col], bins)
    g = d.groupby(x, observed=True)[col]
    return np.array([b.mid for b in g.median().index]), g.median().values, g.quantile(.25).values, g.quantile(.75).values

# 1) error vs distance for headline metrics
heads = [("abs_level", "|broadband level err| (dB)"), ("abs_toa", "|direct-sound TOA err| (ms)"),
         ("ds_doa_err_deg", "direct-sound DoA err (deg)"), ("colouration_db", "colouration proxy (dB)"),
         ("abs_E_low", "|energy err| 63-250 Hz (dB)"), ("abs_E_high", "|energy err| 1-8 kHz (dB)")]
df["abs_level"] = df.level_err_db.abs(); df["abs_toa"] = df.toa_err_ms.abs()
df["abs_E_low"] = df[[f"E_err_{b}" for b in bands if b <= 250]].abs().mean(axis=1)
df["abs_E_high"] = df[[f"E_err_{b}" for b in bands if b >= 1000]].abs().mean(axis=1)
for subset, tag in [(df, "all"), (df[df.same_source == 1], "same_source")]:
    fig, ax = plt.subplots(2, 3, figsize=(13, 7))
    for a, (c, lab) in zip(ax.flat, heads):
        for m in methods:
            x, med, q1, q3 = binned(subset[subset.method == m], c)
            a.plot(x, med, "o-", color=COL.get(m), label=m); a.fill_between(x, q1, q3, color=COL.get(m), alpha=.15)
        a.set_xlabel("extrapolation distance (m, relative src-rec displacement)"); a.set_ylabel(lab); a.grid(alpha=.3)
    ax[0, 0].legend(); fig.suptitle(f"Arni 6DoF, median & IQR, pairs: {tag} (n={len(subset)//len(methods)})")
    fig.tight_layout(); fig.savefig(os.path.join(out, f"err_vs_distance_{tag}.png"), dpi=130); plt.close(fig)

# 2) per-band summary
rows = []
for m in methods:
    d = df[df.method == m]
    r = {"method": m}
    for b in bands:
        r[f"|E|_{b}"] = d[f"E_err_{b}"].abs().median()
        r[f"|Eearly|_{b}"] = d[f"Eearly_err_{b}"].abs().median()
        r[f"DoA_{b}"] = d[f"doa_err_{b}"].median()
    for c in ["abs_level", "abs_toa", "ds_doa_err_deg", "colouration_db", "colouration_low_db", "colouration_mid_db", "colouration_high_db"]:
        r[c] = d[c].median()
    rows.append(r)
summ = pd.DataFrame(rows).set_index("method").T
summ.to_csv(os.path.join(out, "summary_median.csv"), float_format="%.2f")
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
w = 0.8 / len(methods); xb = np.arange(len(bands))
for k, m in enumerate(methods):
    ax[0].bar(xb + k * w, [summ.loc[f"|E|_{b}", m] for b in bands], w, label=m, color=COL.get(m))
    ax[1].bar(xb + k * w, [summ.loc[f"|Eearly|_{b}", m] for b in bands], w, color=COL.get(m))
    ax[2].bar(xb + k * w, [summ.loc[f"DoA_{b}", m] for b in bands], w, color=COL.get(m))
for a, t in zip(ax, ["median |total energy err| (dB)", "median |early 50 ms energy err| (dB)", "median energy-weighted early DoA err (deg)"]):
    a.set_xticks(xb + w * (len(methods) - 1) / 2); a.set_xticklabels(bands); a.set_xlabel("octave band (Hz)"); a.set_title(t, fontsize=10); a.grid(alpha=.3, axis="y")
ax[0].legend(); fig.tight_layout(); fig.savefig(os.path.join(out, "per_band_summary.png"), dpi=130)
# paired win-rate of each method vs no_extrap
if "no_extrap" in methods:
    base = df[df.method == "no_extrap"].set_index(["orig", "target"])
    lines = []
    for m in methods:
        if m == "no_extrap": continue
        d = df[df.method == m].set_index(["orig", "target"])
        for c in ["abs_level", "abs_toa", "ds_doa_err_deg", "colouration_db", "abs_E_low", "abs_E_high"] + [f"doa_err_{b}" for b in bands]:
            lines.append(f"{m} beats no_extrap on {c}: {(d[c] < base.loc[d.index, c]).mean()*100:.0f}% of pairs")
    open(os.path.join(out, "winrate.txt"), "w").write("\n".join(lines) + "\n")
print(summ.round(2).to_string())
