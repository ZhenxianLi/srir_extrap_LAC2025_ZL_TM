"""Staged, robust ISM tuning (replaces the unstable joint fit in fit.py / fit_walls.py).
Stage 1: direct sound of all 21 measurements -> linear fit t = r/c + t0 (c, t0), mic yaw = circular mean.
Stage 2: each wall separately, from first-order reflections only (steered detection, prominence>=4):
         measured path length -> image distance -> wall position estimate; take the median."""
import numpy as np, sys, json
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from common import *
import fit as F
from scipy.signal import hilbert

ir, SRC, REC = F.ir, F.SRC, F.REC
# ---- Stage 1
r = np.linalg.norm(SRC - REC, axis=1); tds = []; azd = []
for i in range(21):
    e = np.abs(hilbert(ir[i, 0])); k0 = np.argmax(e > 0.25 * e[:3000].max()); k = k0 + np.argmax(e[k0:k0 + 30])
    tds.append(k / FS); az, el, _ = pwd_doa(ir[i][:, k - 12:k + 12].T)
    v = SRC[i] - REC[i]; azd.append(np.angle(np.exp(1j * (np.arctan2(v[1], v[0]) - az))))
tds = np.array(tds); A = np.c_[r, np.ones_like(r)]
(inv_c, t0), *_ = np.linalg.lstsq(A, tds, rcond=None)
c_fit = 1 / inv_c; yaw = float(np.angle(np.mean(np.exp(1j * np.array(azd)))))
# also t0 with c fixed 343
t0_343 = float(np.mean(tds - r / 343))
print('Stage1: c=%.1f m/s t0=%.3f ms | with c=343: t0=%.3f ms | yaw=%.2f° | DS time resid RMS c-fit %.3f ms, c=343+t0 %.3f ms, nominal %.3f ms' % (
    c_fit, t0 * 1e3, t0_343 * 1e3, np.degrees(yaw),
    1e3 * np.sqrt(np.mean((tds - r / c_fit - t0) ** 2)), 1e3 * np.sqrt(np.mean((tds - r / 343 - t0_343) ** 2)), 1e3 * np.sqrt(np.mean((tds - r / 343) ** 2))))
C, T0 = 343.0, t0_343   # keep physical c, absorb latency into t0 (c_fit reported only)

# ---- Stage 2: per-wall
p1 = dict(F.NOMINAL); p1.update(c=C, t0=T0, yaw=yaw)
obs = [o for o in F.detect_matched(p1, search_ms=1.0) if o['order'] == 1 and o['prom'] >= 4]
walls_nom = np.array([0, 7.87, 0, 5.75, 0, 2.91]); est = {w: [] for w in range(6)}
for o in obs:
    nx, ny, nz, px, py, pz = o['lab']; i = o['m']
    ax = [px, py, pz].index(1); n = [nx, ny, nz][ax]; w = 2 * ax + (1 if n == 1 else 0)
    D = (o['t'] - T0) * C                        # measured path length
    s, rc = SRC[i], REC[i]
    # image coordinate along ax solves |img - rec| = D with other coords equal to source
    perp2 = sum((s[j] - rc[j]) ** 2 for j in range(3) if j != ax)
    if D ** 2 <= perp2: continue
    along = np.sqrt(D ** 2 - perp2)
    img_ax = rc[ax] + (along if w % 2 else -along)
    est[w].append((img_ax + s[ax]) / 2)          # wall = midpoint between source and its image
walls = walls_nom.copy(); names = ['x=0', 'x=Lx', 'y=0', 'y=Ly', 'z=0(floor)', 'z=Lz(ceil)']
for w in range(6):
    if len(est[w]) >= 3: walls[w] = np.median(est[w])
    print('wall %-11s nominal %.3f -> %.3f m  (n=%d, IQR %.3f m)' % (names[w], walls_nom[w], walls[w], len(est[w]),
          np.subtract(*np.percentile(est[w], [75, 25])) if est[w] else np.nan))
lo = walls[[0, 2, 4]]; L = walls[[1, 3, 5]] - lo
tuned = dict(L=L, c=C, t0=T0, yaw=yaw, ds=np.tile(-lo, (len(F.usrc), 1)), dr=np.tile(-lo, (len(F.urec), 1)))

# ---- Evaluation: each geometry with its own matched detections, AND both on a common obs set
print('\nResiduals (each geometry detects with its own predictions):')
rb = F.report(F.NOMINAL, F.detect_matched(F.NOMINAL), 'NOMINAL')
rs1 = F.report(p1, F.detect_matched(p1), 'STAGE1')
obs_t = F.detect_matched(tuned); rt = F.report(tuned, obs_t, 'TUNED')
print('\nCommon observation set (detected with TUNED predictions, scored under each geometry):')
rbc = F.report(F.NOMINAL, obs_t, 'NOMINAL'); rtc = F.report(tuned, obs_t, 'TUNED')
json.dump(dict(stage1=dict(c_fit=c_fit, t0_cfit_ms=t0 * 1e3, t0_c343_ms=T0 * 1e3, yaw_deg=float(np.degrees(yaw))),
               walls_nominal=walls_nom.tolist(), walls_tuned=walls.tolist(), L_tuned=L.tolist(), origin_shift=lo.tolist(),
               resid=dict(nominal=rb, stage1=rs1, tuned=rt, common_nominal=rbc, common_tuned=rtc)),
          open('results/tuned_geometry.json', 'w'), indent=1)
