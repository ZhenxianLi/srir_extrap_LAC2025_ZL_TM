"""LAC-style extrapolation (window -> rotate -> delay -> 1/r gain -> re-insert; DS + 1st-order,
no subspace decomposition) driven by NOMINAL vs TUNED geometry. Evaluated on every ordered pair of
receivers sharing a source (3 sources x 7x6 = 126 pairs), early part 0-25 ms after target DS.
Metrics: (a) energy-time error: mean |dB| diff of 1-ms-bin SH energy; (b) energy-weighted angular
error of dominant DOA per 1-ms bin; (c) W-channel early-energy NMSE (dB)."""
import numpy as np, sys, json
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from common import *
import fit as F
from common import _GAZ, _GEL, _GY, _W

ir, SRC, REC = F.ir, F.SRC, F.REC
G = json.load(open('results/tuned_geometry.json'))
lo = np.array(G['origin_shift'])
GEOMS = {
  'nominal': dict(L=np.array([7.87, 5.75, 2.91]), c=343.0, t0=None, yaw=np.pi / 2, shift=np.zeros(3)),  # t0 via DS alignment like LAC code
  'tuned':   dict(L=np.array(G['L_tuned']), c=343.0, t0=G['stage1']['t0_c343_ms'] * 1e-3, yaw=np.radians(G['stage1']['yaw_deg']), shift=lo),
}
Ypinv = np.linalg.pinv(_GY)
def rot_matrix(u_from, u_to):
    """SH rotation taking direction u_from to u_to (minimal rotation), via grid LS."""
    a = np.cross(u_from, u_to); s = np.linalg.norm(a); cth = np.dot(u_from, u_to)
    if s < 1e-9: return np.eye(25)
    a /= s; K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    R = np.eye(3) + s * K + (1 - cth) * K @ K
    U = unitvec(_GAZ, _GEL) @ R          # R^T applied to grid: field at R^-1 x
    az = np.arctan2(U[:, 1], U[:, 0]); el = np.arcsin(np.clip(U[:, 2], -1, 1))
    return (Ypinv @ sh_real_sn3d(ORDER, az, el)).T   # maps SH coeffs

def arrivals(g, i_meas, s, r):
    sh = g['shift']; t0 = g['t0'] if g['t0'] is not None else 0.0
    t, az, el, o, lab, dist = predict(s - sh, r - sh, g['L'], g['c'], t0, g['yaw'], 1)
    return t, az, el, o, dist

def ds_time(x):
    from scipy.signal import hilbert
    e = np.abs(hilbert(x)); k0 = np.argmax(e > 0.25 * e[:3000].max()); return k0 + np.argmax(e[k0:k0 + 30])

def extrapolate(g, i_o, i_t):
    x = ir[i_o].T.copy()   # (N,25)
    s = SRC[i_o]; ro, rt = REC[i_o], REC[i_t]
    to, azo, elo, oo, do = arrivals(g, i_o, s, ro); tt, azt, elt, ot, dt = arrivals(g, i_t, s, rt)
    shift = 0
    if g['t0'] is None:  # LAC: align predicted DS to measured DS of original
        shift = ds_time(ir[i_o, 0]) / FS - to[0]
    out = x.copy(); pieces = []
    for k in range(len(to)):
        dur = 0.004 if oo[k] == 0 else 0.001; pre = 50 if oo[k] == 0 else 10
        a = int(round((to[k] + shift) * FS)) - pre; b = a + int(dur * FS)
        w = np.ones(b - a); w[:5] = np.linspace(0, 1, 5); w[-10:] = np.linspace(1, 0, 10)
        seg = x[a:b] * w[:, None]; out[a:b] -= seg
        M = rot_matrix(unitvec(azo[k], elo[k]), unitvec(azt[k], elt[k]))
        a2 = int(round((tt[k] + shift) * FS)) - pre
        pieces.append((a2, (seg @ M.T) * do[k] / dt[k]))
    ds_new = int(round((tt[0] + shift) * FS)) - 50
    out[:max(ds_new, 0)] = 0
    for a2, p in pieces: out[a2:a2 + len(p)] += p
    return out

def metrics(y, ref, i_t):
    t0 = ds_time(ir[i_t, 0]) - 24; nb = 25; B = 48
    eY, eR, ang, wts = [], [], [], []
    for b in range(nb):
        sy = y[t0 + b * B:t0 + (b + 1) * B]; sr = ref[t0 + b * B:t0 + (b + 1) * B]
        eY.append(np.sum(sy ** 2) + 1e-12); eR.append(np.sum(sr ** 2) + 1e-12)
        py = np.sum((sy @ (_GY * _W).T) ** 2, 0); pr = np.sum((sr @ (_GY * _W).T) ** 2, 0)
        ang.append(angle_between(_GAZ[np.argmax(py)], _GEL[np.argmax(py)], _GAZ[np.argmax(pr)], _GEL[np.argmax(pr)])); wts.append(eR[-1])
    eY, eR, wts = np.array(eY), np.array(eR), np.array(wts)
    w0 = y[t0:t0 + nb * B, 0]; r0 = ref[t0:t0 + nb * B, 0]
    return dict(etc_db=float(np.mean(np.abs(10 * np.log10(eY / eR)))),
                doa_deg=float(np.sum(np.array(ang) * wts) / wts.sum()),
                nmse_w_db=float(10 * np.log10(np.sum((w0 - r0) ** 2) / np.sum(r0 ** 2))))

if __name__ == '__main__':
    res = {k: [] for k in ['original', 'nominal', 'tuned']}; pairs = []
    for i_o in range(21):
        for i_t in range(21):
            if i_o == i_t or not np.allclose(SRC[i_o], SRC[i_t]): continue
            ref = ir[i_t].T; pairs.append((i_o, i_t))
            res['original'].append(metrics(ir[i_o].T, ref, i_t))
            for gname, g in GEOMS.items(): res[gname].append(metrics(extrapolate(g, i_o, i_t), ref, i_t))
    summ = {}
    for k, v in res.items():
        summ[k] = {m: float(np.mean([d[m] for d in v])) for m in v[0]}
        print('%-9s n=%d  ETC |dB| %.2f   DOA err %.1f°   W early NMSE %.2f dB' % (k, len(v), summ[k]['etc_db'], summ[k]['doa_deg'], summ[k]['nmse_w_db']))
    d = {m: np.array([a[m] for a in res['tuned']]) - np.array([a[m] for a in res['nominal']]) for m in summ['tuned']}
    for m, v in d.items(): print('tuned-nominal %-9s mean %.3f  (tuned better in %d/%d pairs)' % (m, v.mean(), np.sum(v < 0), len(v)))
    json.dump(dict(summary=summ, pairs=pairs, per_pair=res), open('results/extrap_eval.json', 'w'))
