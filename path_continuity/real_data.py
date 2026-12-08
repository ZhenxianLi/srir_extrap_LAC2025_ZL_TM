"""Re-check of the path-continuity study on MEASURED data (Arni 6DoF SRIR set,
50 % absorbers, 4th-order Eigenmike, 3 sources x 7 listeners).

  * single-point accuracy: all 126 same-source listener pairs, LAC (faithful
    sequential same-buffer port) vs joint DOA+TOA (LS separation + fractional
    delay), plus "no extrapolation";
  * continuity: from each measured point on the y = 1.3 m line, extrapolate
    towards the next measured point (1.25 m away) in 2 cm steps; count jumps
    of the output's energy-time curve / early DOA (no ground truth needed),
    and check accuracy at the far measured end.

usage: python3 real_data.py <arni.sofa>
"""
import json, os, sys
import numpy as np, h5py
from multiprocessing import Pool
from scipy.signal import butter, sosfiltfilt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from path_continuity import (sh_real_n3d, sh_rotation, rot_matrix_between, frac_shift,
                             image_sources, dir_of, FS, C, NCH)

L = 6000
ROOM = np.array([7.87, 5.75, 2.91])
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
TOL = np.array([[0, 1., 0], [-1., 0, 0], [0, 0, 1.]])  # global -> mic frame (view = +y)
SN3D2N3D = np.array([np.sqrt(2 * n + 1) for n in range(5) for _ in range(2 * n + 1)])


def load(path):
    f = h5py.File(path, "r")
    ir = np.array(f["Data.IR"][:, :, :L]).transpose(0, 2, 1) * SN3D2N3D
    return ir, f["SourcePosition"][:], f["ListenerPosition"][:]


def onset(w):
    h = sosfiltfilt(butter(4, 2000, "hp", fs=FS, output="sos"), w)
    a = np.abs(h); pk = np.argmax(a)
    return int(np.argmax(a[:pk + 1] > a[pk] * 0.1))


def arrivals(src, rec, dim=ROOM, order=2):
    pos, nr = image_sources(src, dim, order)
    v = (pos - rec) @ TOL.T
    d = np.linalg.norm(pos - rec, axis=1)
    az, el = dir_of(v)
    return d, az, el, nr


def unit(az, el):
    return np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])


def win(n):
    w = np.ones(n); w[:5] = np.linspace(0, 1, 5); w[-10:] = np.linspace(1, 0, 10); return w


def lac(x, src, ro, rt, off):
    d_o, az_o, el_o, nr = arrivals(src, ro); d_t, az_t, el_t, _ = arrivals(src, rt)
    ds = np.where(nr == 0)[0][0]; refl = np.where(nr > 0)[0]
    order = refl[np.argsort((d_o[refl] + d_t[refl]) / 2, kind="stable")]
    to = np.round(d_o / C * FS + off).astype(int); tt = np.round(d_t / C * FS + off).astype(int)
    buf = x.copy()
    def move(i, pre, n):
        s0 = to[i] - pre + 1; s1 = tt[i] - pre + 1
        if s0 < 0 or s0 + n > L or s1 < 0 or s1 + n > L:
            return
        w = win(n)[:, None]; seg = buf[s0:s0 + n] * w; buf[s0:s0 + n] -= seg
        M = sh_rotation(rot_matrix_between(unit(az_o[i], el_o[i]), unit(az_t[i], el_t[i])))
        if i == ds:
            buf[:s1] = 0
        buf[s1:s1 + n] += (seg @ M) * (d_o[i] / d_t[i])
    for i in order:
        move(i, 10, 48)
    move(ds, 50, 192)
    return buf


def joint(x, src, ro, rt, off, lam=1e-2, carry_resid=False):
    d_o, az_o, el_o, nr = arrivals(src, ro); d_t, az_t, el_t, _ = arrivals(src, rt)
    t_o = d_o / C * FS + off; t_t = d_t / C * FS + off
    keep = np.where((t_o < L - 300) & (t_t < L - 300))[0]
    pre = np.where(nr == 0, 50, 10); dur = np.where(nr == 0, 192, 48)
    Y = sh_real_n3d(az_o, el_o)
    act = np.zeros((L, len(d_o)), bool)
    for i in keep:
        s = int(round(t_o[i])) - pre[i]; act[max(s, 0):s + dur[i], i] = True
    S = np.zeros((L, len(d_o)))
    for n in np.where(act.any(1))[0]:
        idx = np.where(act[n])[0]; A = Y[idx].T
        S[n, idx] = np.linalg.solve(A.T @ A + lam * np.eye(len(idx)), A.T @ x[n])
    resid = x - S @ Y
    out = resid.copy()
    if carry_resid:  # residual inside an arrival's window moves with the arrival
        # owner of each sample = active arrival with the largest separated amplitude
        own = np.where(act.any(1), np.argmax(np.abs(S) * act, 1), -1)
        out[own >= 0] = 0
    ds = np.where(nr == 0)[0][0]
    out[:max(int(round(t_t[ds])) - 50, 0)] = 0
    for i in keep:
        if not S[:, i].any():
            continue
        g = d_o[i] / d_t[i]; sh = t_t[i] - t_o[i]
        out += np.outer(frac_shift(S[:, i], sh) * g, sh_real_n3d(az_t[i], el_t[i])[0])
        if carry_resid:
            r = resid * (own == i)[:, None]
            M = sh_rotation(rot_matrix_between(unit(az_o[i], el_o[i]), unit(az_t[i], el_t[i])))
            out += np.apply_along_axis(frac_shift, 0, r @ M, sh) * g
    return out


def joint_r(x, src, ro, rt, off):
    return joint(x, src, ro, rt, off, carry_resid=True)

# ---------------- metrics
def iv(x):
    I = (x[:, [0]] * x[:, [3, 1, 2]]).sum(0); return I / (np.linalg.norm(I) + 1e-20)


def etc(x, t0, frame=96, nfr=20):
    s = max(t0 - 48, 0); seg = x[s:s + frame * nfr, 0]
    return 10 * np.log10((seg.reshape(nfr, frame) ** 2).sum(1) + 1e-12)


BANDS = [(50, 500), (500, 2000), (2000, 16000)]
def metrics(y, ref, t0):
    sl = slice(max(t0 - 48, 0), t0 + int(0.05 * FS))
    a, b = y[sl], ref[sl]
    out = {"nmse": 10 * np.log10(np.sum((a - b) ** 2) / np.sum(b ** 2))}
    A = np.fft.rfft(a[:, 0], 8192); B = np.fft.rfft(b[:, 0], 8192); f = np.fft.rfftfreq(8192, 1 / FS)
    for lo, hi in BANDS:
        m = (f >= lo) & (f < hi)
        out[f"nmse_{lo}-{hi}"] = 10 * np.log10(np.sum(np.abs(A[m] - B[m]) ** 2) / np.sum(np.abs(B[m]) ** 2))
        # magnitude-only (1/3-oct smoothed-ish) level error, less phase-sensitive
        out[f"lvl_{lo}-{hi}"] = abs(10 * np.log10(np.sum(np.abs(A[m]) ** 2) / np.sum(np.abs(B[m]) ** 2)))
    sl20 = slice(max(t0 - 48, 0), t0 + int(0.02 * FS))
    out["doa_err"] = float(np.degrees(np.arccos(np.clip(iv(y[sl20]) @ iv(ref[sl20]), -1, 1))))
    E1, E2 = etc(y, t0), etc(ref, t0); v = E2 > E2.max() - 30
    out["etc_err"] = float(np.abs(E1 - E2)[v].mean())
    return out


IR, SP, LP = load(sys.argv[1]) if __name__ == "__main__" or "ARNI" in os.environ else (None,) * 3
if IR is None and "ARNI" in os.environ:
    IR, SP, LP = load(os.environ["ARNI"])


def pair_job(args):
    o, t = args
    x, ref = IR[o], IR[t]
    off = onset(x[:, 0]) - np.linalg.norm(SP[o] - LP[o]) / C * FS
    t0 = onset(ref[:, 0])
    return {"o": int(o), "t": int(t), "orig": metrics(x, ref, t0),
            "lac": metrics(lac(x, SP[o], LP[o], LP[t], off), ref, t0),
            "joint": metrics(joint(x, SP[o], LP[o], LP[t], off), ref, t0),
            "joint_r": metrics(joint_r(x, SP[o], LP[o], LP[t], off), ref, t0)}


def path_job(args):
    o, t, step = args
    x = IR[o]; src = SP[o]
    off = onset(x[:, 0]) - np.linalg.norm(src - LP[o]) / C * FS
    n = int(round(np.linalg.norm(LP[t] - LP[o]) / step)) + 1
    res = {}
    for m, fn in (("lac", lac), ("joint", joint), ("joint_r", joint_r)):
        E, D = [], []
        for r in np.linspace(LP[o], LP[t], n):
            y = fn(x, src, LP[o], r, off)
            t0 = int(round(np.linalg.norm(src - r) / C * FS + off))
            E.append(etc(y, t0)); D.append(iv(y[max(t0 - 48, 0):t0 + 960]))
        E = np.array(E); D = np.array(D)
        v = (E > E.max(1, keepdims=True) - 30)[1:]
        dE = np.abs(np.diff(E, axis=0))[v]
        dD = np.degrees(np.arccos(np.clip((D[1:] * D[:-1]).sum(1), -1, 1)))
        res[m] = {"n_gt_3dB": int((dE > 3).sum()), "n_gt_6dB": int((dE > 6).sum()),
                  "p99_dE": float(np.percentile(dE, 99)), "max_dE": float(dE.max()),
                  "max_dDOA": float(dD.max()), "p95_dDOA": float(np.percentile(dD, 95))}
    return {"o": int(o), "t": int(t), "steps": n - 1, **res}


if __name__ == "__main__":
    srcs = {k: np.where(np.all(np.isclose(SP, SP[k]), 1))[0] for k in range(3)}
    pairs = [(o, t) for k, idx in srcs.items() for o in idx for t in idx if o != t]
    line = []
    for k, idx in srcs.items():  # neighbours on the y = 1.3 m line
        on = sorted([i for i in idx if abs(LP[i, 1] - 1.3) < 1e-6], key=lambda i: LP[i, 0])
        line += [(a, b, 0.02) for a, b in zip(on[:-1], on[1:])]
    with Pool(4) as p:
        P = p.map(pair_job, pairs)
        Q = p.map(path_job, line)
    summ = {"n_pairs": len(P)}
    for m in ("orig", "lac", "joint", "joint_r"):
        summ[m] = {k: float(np.mean([r[m][k] for r in P])) for k in P[0][m]}
    summ["joint_better_nmse_frac"] = float(np.mean([r["joint"]["nmse"] < r["lac"]["nmse"] for r in P]))
    summ["joint_better_etc_frac"] = float(np.mean([r["joint"]["etc_err"] < r["lac"]["etc_err"] for r in P]))
    summ["path"] = {"n_paths": len(Q), "total_steps": int(sum(q["steps"] for q in Q))}
    summ["joint_r_better_nmse_frac"] = float(np.mean([r["joint_r"]["nmse"] < r["lac"]["nmse"] for r in P]))
    summ["joint_r_better_etc_frac"] = float(np.mean([r["joint_r"]["etc_err"] < r["lac"]["etc_err"] for r in P]))
    for m in ("lac", "joint", "joint_r"):
        summ["path"][m] = {"n_gt_3dB": int(sum(q[m]["n_gt_3dB"] for q in Q)),
                           "n_gt_6dB": int(sum(q[m]["n_gt_6dB"] for q in Q)),
                           "mean_p99_dE": float(np.mean([q[m]["p99_dE"] for q in Q])),
                           "max_dE": float(max(q[m]["max_dE"] for q in Q)),
                           "max_dDOA": float(max(q[m]["max_dDOA"] for q in Q)),
                           "mean_p95_dDOA": float(np.mean([q[m]["p95_dDOA"] for q in Q]))}
    json.dump({"summary": summ, "pairs": P, "paths": Q}, open(os.path.join(OUT, "real_data.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))
