"""Version 2: six independent wall positions + system delay t0 + mic yaw + small
src/rec offsets; c fixed 343 m/s (c is degenerate with t0 and a global scale).
Trimmed least squares (drop >3 sigma outliers each iteration) instead of soft_l1,
because soft_l1 let the direct-sound delay be ignored (t0 went negative)."""
import numpy as np, sys, json
from scipy.optimize import least_squares
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import common
from common import *
import fit as F   # reuses data/detection helpers

C = 343.0
def walls_to(p_w):  # p_w: [x0,x1,y0,y1,z0,z1] -> shift positions so room is [0,L]
    lo = p_w[[0, 2, 4]]; L = p_w[[1, 3, 5]] - lo
    return lo, L
NS, NR = len(F.usrc), len(F.urec)
def unpackw(x):
    lo, L = walls_to(x[:6])
    return dict(L=L, c=C, t0=x[6] * 1e-3, yaw=x[7],
                ds=x[8:8 + 3 * NS].reshape(NS, 3) - lo, dr=x[8 + 3 * NS:].reshape(NR, 3) - lo,
                walls=x[:6], off_s=x[8:8 + 3 * NS].reshape(NS, 3), off_r=x[8 + 3 * NS:].reshape(NR, 3))
x0 = np.concatenate([[0, 7.87, 0, 5.75, 0, 2.91, 0.0, np.pi / 2], np.zeros(3 * (NS + NR))])

def res(x, obs, sig_pos=0.03):
    p = unpackw(x)
    r = F.residuals(np.concatenate([p['L'], [p['c'], p['t0'] * 1e3, p['yaw']], p['ds'].ravel(), p['dr'].ravel()]), obs,
                    sig_pos=1e9, sig_L=1e9)
    nobs = 4 * len(obs)
    return np.concatenate([r[:nobs], p['off_s'].ravel() / sig_pos, p['off_r'].ravel() / sig_pos])

def as_F(p): return dict(L=p['L'], c=p['c'], t0=p['t0'], yaw=p['yaw'], ds=p['ds'], dr=p['dr'])

if __name__ == '__main__':
    pn = dict(F.NOMINAL); obs = F.detect_matched(pn)
    print('nominal obs', len(obs)); before = F.report(pn, obs, 'BEFORE')
    x = x0.copy()
    for it in range(4):
        keep = obs
        for _ in range(2):
            sol = least_squares(res, x, args=(keep,), x_scale='jac'); x = sol.x
            rr = res(x, keep)[:4 * len(keep)].reshape(-1, 4)
            bad = (np.abs(rr[:, 0]) > 3 * 1) | (np.linalg.norm(rr[:, 1:], axis=1) > 3)
            # 3-sigma trimming on time (sig .05ms) is too strict; use robust MAD scale
            s_t = 1.4826 * np.median(np.abs(rr[:, 0])) + 1e-9; s_a = 1.4826 * np.median(np.linalg.norm(rr[:, 1:], axis=1)) + 1e-9
            bad = (np.abs(rr[:, 0]) > 3 * s_t) | (np.linalg.norm(rr[:, 1:], axis=1) > 3 * s_a)
            keep = [o for o, b in zip(keep, bad) if not b]
        p = unpackw(x); obs = F.detect_matched(as_F(p))
        print('iter', it, 'walls', p['walls'].round(3), 't0 %.3f ms yaw %.2f°' % (p['t0'] * 1e3, np.degrees(p['yaw'])), 'kept', len(keep), '/', len(obs))
    p = unpackw(x); obs = F.detect_matched(as_F(p))
    after = F.report(as_F(p), obs, 'AFTER')
    print('src offsets\n', p['off_s'].round(3)); print('rec offsets\n', p['off_r'].round(3))
    json.dump(dict(walls=p['walls'].tolist(), t0_ms=p['t0'] * 1e3, yaw_deg=float(np.degrees(p['yaw'])), c=C,
                   off_src=p['off_s'].tolist(), off_rec=p['off_r'].tolist(), usrc=F.usrc.tolist(), urec=F.urec.tolist(),
                   before=before, after=after), open('results/fit_walls.json', 'w'), indent=1)
