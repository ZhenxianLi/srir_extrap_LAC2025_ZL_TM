"""Steered detection of ISM-predicted reflections + joint geometry fit.
Parameters: room dims L, speed of sound c, system delay t0, mic yaw,
per-source and per-receiver position offsets (prior sigma 0.15 m)."""
import numpy as np, sys, json
from scipy.signal import hilbert
from scipy.optimize import least_squares
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from common import *

ir, SRC, REC = load_sofa(sys.argv[1] if len(sys.argv) > 1 else '/home/claude/data/arni.sofa')
NM = ir.shape[0]
usrc, src_id = np.unique(SRC, axis=0, return_inverse=True)
urec, rec_id = np.unique(REC, axis=0, return_inverse=True)
MAXORD = 2; TMAX = 0.030

NOMINAL = dict(L=np.array([7.87, 5.75, 2.91]), c=343.0, t0=0.0, yaw=np.pi / 2,
               ds=np.zeros((len(usrc), 3)), dr=np.zeros((len(urec), 3)))

def pack(p): return np.concatenate([p['L'], [p['c'], p['t0'] * 1e3, p['yaw']], p['ds'].ravel(), p['dr'].ravel()])
def unpack(x):
    ns, nr = len(usrc), len(urec)
    return dict(L=x[:3], c=x[3], t0=x[4] * 1e-3, yaw=x[5], ds=x[6:6 + 3 * ns].reshape(ns, 3),
                dr=x[6 + 3 * ns:6 + 3 * ns + 3 * nr].reshape(nr, 3))

def geom(p, i): return usrc[src_id[i]] + p['ds'][src_id[i]], urec[rec_id[i]] + p['dr'][rec_id[i]]

def pred(p, i):
    s, r = geom(p, i)
    return predict(s, r, p['L'], p['c'], p['t0'], p['yaw'], MAXORD)

def beam_env(srir, az, el):
    y = sh_real_sn3d(ORDER, az, el)[0] * np.concatenate([[2 * n + 1] * (2 * n + 1) for n in range(ORDER + 1)])
    return np.abs(hilbert(y @ srir))

def cone_doa(seg, az0, el0, cone=35):
    from common import _GAZ, _GEL, _GY, _W
    beams = seg @ (_GY * _W).T; P = np.sum(beams ** 2, 0)
    m = angle_between(_GAZ, _GEL, az0, el0) < cone
    k = np.where(m)[0][np.argmax(P[m])]
    return _GAZ[k], _GEL[k]

def detect_matched(p, search_ms=0.8, iso_ms=0.35):
    """For each predicted arrival (isolated, t<TMAX) find steered-beam peak."""
    obs = []
    for i in range(NM):
        t, az, el, o, lab, r = pred(p, i)
        for k in range(len(t)):
            if t[k] > TMAX + p['t0']: break
            others = np.delete(t, k)
            if np.min(np.abs(others - t[k])) < iso_ms * 1e-3: continue
            env = beam_env(ir[i], az[k], el[k])
            a = int((t[k] - search_ms * 1e-3) * FS); b = int((t[k] + search_ms * 1e-3) * FS)
            if a < 0: continue
            j = a + int(np.argmax(env[a:b]))
            loc = env[max(j - 120, 0):j + 120]
            prom = env[j] / (np.median(loc) + 1e-12)
            if prom < 2.5: continue
            daz, delv = cone_doa(ir[i][:, j - 10:j + 10].T, az[k], el[k])
            obs.append(dict(m=i, lab=lab[k], order=int(o[k]), t=j / FS, az=float(daz), el=float(delv), prom=float(prom)))
    return obs

def residuals(x, obs, sig_t=0.05e-3, sig_a=6.0, sig_pos=0.15, sig_L=0.3):
    p = unpack(x); res = []
    cache = {}
    for ob in obs:
        i = ob['m']
        if i not in cache:
            s, r = geom(p, i); cache[i] = (s, r)
        s, r = cache[i]
        nx, ny, nz, px, py, pz = ob['lab']
        img = np.array([(1 - 2 * px) * s[0] + 2 * nx * p['L'][0], (1 - 2 * py) * s[1] + 2 * ny * p['L'][1],
                        (1 - 2 * pz) * s[2] + 2 * nz * p['L'][2]])
        d = img - r; dist = np.linalg.norm(d)
        tp = dist / p['c'] + p['t0']
        u_pred = d / dist
        cy, sy = np.cos(-p['yaw']), np.sin(-p['yaw'])
        u_pred = np.array([cy * u_pred[0] - sy * u_pred[1], sy * u_pred[0] + cy * u_pred[1], u_pred[2]])
        u_obs = unitvec(ob['az'], ob['el'])
        res.append((tp - ob['t']) / sig_t)
        res.extend(np.degrees(u_pred - u_obs) / sig_a)   # small-angle chord residual (3 comps)
    res.extend((p['ds'].ravel()) / sig_pos); res.extend((p['dr'].ravel()) / sig_pos)
    res.extend((p['L'] - NOMINAL['L']) / sig_L)
    return np.array(res)

def report(p, obs, tag):
    dt, da = [], []
    for ob in obs:
        t, az, el, o, lab, r = pred(p, ob['m'])
        k = lab.index(tuple(ob['lab']))
        dt.append((t[k] - ob['t']) * 1e3); da.append(float(angle_between(az[k], el[k], ob['az'], ob['el'])))
    dt, da = np.array(dt), np.array(da); od = np.array([o['order'] for o in obs])
    out = {}
    for name, m in [('DS', od == 0), ('1st', od == 1), ('2nd', od == 2), ('all', od >= 0)]:
        if m.sum() == 0: continue
        out[name] = dict(n=int(m.sum()), t_rms_ms=float(np.sqrt(np.mean(dt[m] ** 2))), t_med_abs_ms=float(np.median(np.abs(dt[m]))),
                         ang_med_deg=float(np.median(da[m])), ang_mean_deg=float(np.mean(da[m])))
        print('%-5s %-4s n=%3d  time RMS %.3f ms (median|.| %.3f)  angle median %.1f° mean %.1f°' %
              (tag, name, m.sum(), out[name]['t_rms_ms'], out[name]['t_med_abs_ms'], out[name]['ang_med_deg'], out[name]['ang_mean_deg']))
    return out

if __name__ == '__main__' and True:
    p0 = dict(NOMINAL)
    obs0 = detect_matched(p0)
    print('detected (nominal geometry):', len(obs0))
    rep_before = report(p0, obs0, 'BEFORE')
    x = pack(p0); obs = obs0
    for it in range(3):
        sol = least_squares(residuals, x, args=(obs,), loss='soft_l1', f_scale=2.0, x_scale='jac')
        x = sol.x; p = unpack(x)
        obs = detect_matched(p)   # re-detect with refined predictions
        print('iter', it, 'cost', sol.cost, 'L', p['L'].round(3), 'c %.1f t0 %.3f ms yaw %.2f°' % (p['c'], p['t0'] * 1e3, np.degrees(p['yaw'])), 'n_obs', len(obs))
    sol = least_squares(residuals, x, args=(obs,), loss='soft_l1', f_scale=2.0, x_scale='jac'); p = unpack(sol.x)
    # Evaluate both geometries on the SAME (union) observation set: obs found with the fitted predictions
    rep_after = report(p, obs, 'AFTER')
    rep_before_same = report(p0, obs, 'BEF*')
    print('fitted: L', p['L'].round(3), 'c %.1f m/s, t0 %.3f ms, yaw %.2f°' % (p['c'], p['t0'] * 1e3, np.degrees(p['yaw'])))
    print('src offsets (m):\n', p['ds'].round(3)); print('rec offsets (m):\n', p['dr'].round(3))
    json.dump(dict(params={k: (v.tolist() if hasattr(v, 'tolist') else v) for k, v in p.items()},
                   usrc=usrc.tolist(), urec=urec.tolist(),
                   before=rep_before, after=rep_after, before_on_after_obs=rep_before_same, n_obs=len(obs)),
              open(__file__.rsplit('/', 1)[0] + '/results/fit_params.json', 'w'), indent=1)
