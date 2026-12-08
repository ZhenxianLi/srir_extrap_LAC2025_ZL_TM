"""Figure for the path-continuity study (reads results/)."""
import json, os
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
cv = json.load(open(f"{R}/exact_geometry_curves.json")); s = np.array(cv["s"])
etc = np.load(f"{R}/ablation_etc.npy")  # (methods, steps, frames): truth, lac_mean, lac_origsort, lac_reverse, joint
fig, ax = plt.subplots(2, 2, figsize=(11, 7))
fl = np.where(np.array(cv["flips"]) > 0)[0]
for k, (m, lab, c) in enumerate([("truth", "truth", "k"), ("lac", "LAC (sort by distance)", "C3"), ("joint", "joint DOA+TOA", "C0")]):
    ax[0, 0].plot(s[1:], cv[m]["dD"], c, lw=1, label=lab)
    if m != "truth":
        ax[0, 1].plot(s, cv[m]["err"], c, lw=1, label=lab)
for f in fl:
    ax[0, 0].axvline(s[f + 1], color="0.85", lw=0.8, zorder=0)
ax[0, 0].set(xlabel="distance along path (m)", ylabel="early DOA change per 1 cm step (deg)", title="direction jumps (grey: sort-order flips)")
ax[0, 0].legend(fontsize=8)
ax[0, 1].set(xlabel="distance from measured point (m)", ylabel="NMSE vs truth (dB)", title="single-point accuracy", ylim=(-15, 5)); ax[0, 1].legend(fontsize=8)
for k, (i, lab) in enumerate([(1, "LAC"), (4, "joint DOA+TOA")]):
    a = ax[1, k]
    d = np.abs(np.diff(etc[i], axis=0)).T
    im = a.imshow(d, aspect="auto", origin="lower", extent=[s[1], s[-1], 0, 30], vmin=0, vmax=6, cmap="magma")
    a.set(xlabel="distance along path (m)", ylabel="time after DS-1ms (ms)", title=f"{lab}: |ΔETC| per step (dB)")
    plt.colorbar(im, ax=a)
plt.tight_layout(); plt.savefig(f"{R}/path_continuity.png", dpi=130)
