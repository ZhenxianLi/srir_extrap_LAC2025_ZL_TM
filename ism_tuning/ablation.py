"""Ablation: which part of the tuning helps/hurts extrapolation."""
import numpy as np, json, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import extrap_eval as E
G = E.G; t0 = G['stage1']['t0_c343_ms'] * 1e-3; yaw = np.radians(G['stage1']['yaw_deg'])
w = np.array(G['walls_tuned']); wn = np.array(G['walls_nominal'])
def geom(walls, t0v, yawv):
    lo = walls[[0, 2, 4]]; return dict(L=walls[[1, 3, 5]] - lo, c=343.0, t0=t0v, yaw=yawv, shift=lo)
w_noceil = w.copy(); w_noceil[5] = wn[5]
V = {'nominal(LAC DS-align)': E.GEOMS['nominal'], 'stage1 only (t0,yaw)': geom(wn, t0, yaw),
     'tuned walls, nominal ceiling': geom(w_noceil, t0, yaw), 'tuned all': geom(w, t0, yaw)}
out = {}
for name, g in V.items():
    m = []
    for i_o in range(21):
        for i_t in range(21):
            if i_o == i_t or not np.allclose(E.SRC[i_o], E.SRC[i_t]): continue
            m.append(E.metrics(E.extrapolate(g, i_o, i_t), E.ir[i_t].T, i_t))
    out[name] = {k: float(np.mean([d[k] for d in m])) for k in m[0]}
    print('%-30s ETC |dB| %.2f  DOA %.1f°  W NMSE %.2f dB' % (name, out[name]['etc_db'], out[name]['doa_deg'], out[name]['nmse_w_db']))
json.dump(out, open('results/ablation.json', 'w'), indent=1)
