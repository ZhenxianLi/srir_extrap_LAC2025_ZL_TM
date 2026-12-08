"""Ablation: what in LAC causes step-to-step jumps along the path?
Compares LAC (sort by mean distance, as in the paper), LAC with the
order fixed by the measured-point distance, LAC in reversed order,
and the joint DOA+TOA method. Metric: 2 ms energy-time curve (ETC) change
between neighbouring 1 cm steps, and order sensitivity (difference
between two LAC orderings at the same target)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from path_continuity import *

dim = np.array([7.87, 5.75, 2.91]); src = np.array([2.0, 3.2, 1.5])
p0 = np.array([3.6, 2.2, 1.5]); p1 = np.array([5.6, 3.4, 1.5])
path = np.linspace(p0, p1, 234)
x0 = truth_srir(src, p0, dim)
meth = {"truth": lambda r: truth_srir(src, r, dim),
        "lac_mean": lambda r: lac_extrap(x0, src, p0, r, dim),
        "lac_origsort": lambda r: lac_extrap(x0, src, p0, r, dim, sort_key="orig"),
        "lac_reverse": lambda r: lac_extrap(x0, src, p0, r, dim, sort_key="reverse"),
        "joint": lambda r: joint_extrap(x0, src, p0, r, dim)}
Y = {m: [f(r) for r in path] for m, f in meth.items()}
tds = [int(round(np.linalg.norm(src - r) / C * FS)) for r in path]
out = {}
for m, ys in Y.items():
    E = np.array([etc_db(y, t) for y, t in zip(ys, tds)])          # (steps, frames)
    T = np.array([etc_db(y, t) for y, t in zip(Y["truth"], tds)])
    valid = T > T.max(1, keepdims=True) - 30
    dE = np.abs(np.diff(E, axis=0))[valid[1:]]
    out[m] = {"ETC_step_change_p50_dB": float(np.median(dE)), "p99_dB": float(np.percentile(dE, 99)),
              "max_dB": float(dE.max()), "n_gt_3dB": int((dE > 3).sum())}
    if m != "truth":
        err = np.abs(E - T)[valid]
        out[m]["ETC_err_vs_truth_mean_dB"] = float(err.mean())
sens = [nmse_db(a, b) for a, b in zip(Y["lac_mean"], Y["lac_reverse"])]
out["order_sensitivity_lac_mean_vs_reverse_NMSE_dB"] = {"median": float(np.median(sens)), "max": float(np.max(sens))}
sens2 = [nmse_db(a, b) for a, b in zip(Y["lac_mean"], Y["lac_origsort"])]
out["order_sensitivity_lac_mean_vs_origsort_NMSE_dB"] = {"median": float(np.median(sens2)), "max": float(np.max(sens2)),
                                                         "n_steps_differ": int(np.sum(np.array(sens2) > -200))}
json.dump(out, open(os.path.join(OUT, "ablation.json"), "w"), indent=1)
np.save(os.path.join(OUT, "ablation_etc.npy"), np.array([[etc_db(y, t) for y, t in zip(Y[m], tds)] for m in Y]))
print(json.dumps(out, indent=1))
