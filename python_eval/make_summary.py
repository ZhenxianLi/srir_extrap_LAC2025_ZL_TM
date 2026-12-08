"""Write results_combined/SUMMARY_table.md: median table + per-band paired test vs no_extrap."""
import pandas as pd, numpy as np
from scipy.stats import wilcoxon
d = pd.read_csv("results_combined/metrics.csv")
bands = [63, 125, 250, 500, 1000, 2000, 4000, 8000]
methods = list(dict.fromkeys(d.method))
base = d[d.method == "no_extrap"].set_index(["orig", "target"])
L = ["| 方法 | 电平 dB | TOA ms | 直达DoA ° | 染色 dB | 染色<500Hz | " + " | ".join(f"E{b}" for b in bands) + " | 显著差于不外推的频带 |",
     "|" + "---|" * (7 + len(bands))]
for m in methods:
    x = d[d.method == m].set_index(["orig", "target"]); b = base.loc[x.index]
    worse = []
    for bb in bands:
        e, e0 = x[f"E_err_{bb}"].abs(), b[f"E_err_{bb}"].abs()
        if m != "no_extrap" and (e - e0).median() > 0 and wilcoxon(e, e0).pvalue < 0.05:
            worse.append(str(bb))
    L.append(f"| {m} | {x.level_err_db.abs().median():.2f} | {x.toa_err_ms.abs().median():.2f} | "
             f"{x.ds_doa_err_deg.median():.1f} | {x.colouration_db.median():.2f} | {x.colouration_low_db.median():.2f} | "
             + " | ".join(f"{x[f'E_err_{bb}'].abs().median():.2f}" for bb in bands)
             + f" | {', '.join(worse) if worse else '无'} |")
open("results_combined/SUMMARY_table.md", "w").write("\n".join(L) + "\n")
print("\n".join(L))
