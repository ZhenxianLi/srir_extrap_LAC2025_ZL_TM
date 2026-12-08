"""Sanity check: is SOFA SourceView (0,-1,0) consistent with measured direct sound?
Fit per-band direct-sound level (x distance) vs emission angle.
检查：SOFA 里的 SourceView 是否与测得的直达声一致。"""
import sys, numpy as np
from scipy.signal import butter, sosfiltfilt
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from common import *
D = load_arni(sys.argv[1]); fs = D['fs']
bands = [125, 250, 500, 1000, 2000, 4000, 8000]
rows = []
for k in range(21):
    w = D['ir'][k, 0, :6000]
    s, r = D['sp'][k], D['lp'][k]
    v = r - s; dist = np.linalg.norm(v)
    th_view = np.degrees(np.arccos(np.dot(v/dist, D['sv'])))
    t0 = onset(w)
    seg = w[max(t0-48, 0): t0+96]  # ~3 ms direct sound window
    lv = []
    for fc in bands:
        sos = butter(3, [fc/2**.5, min(fc*2**.5, fs/2.1)], 'bp', fs=fs, output='sos')
        y = sosfiltfilt(sos, np.pad(seg, 512))
        lv.append(10*np.log10(np.sum(y**2)+1e-20) + 20*np.log10(dist))
    rows.append([k, th_view, dist] + lv)
rows = np.array(rows)
for s in range(3):
    sel = rows[s::3]
    sel = sel[np.argsort(sel[:, 1])]
    print(f'source {s+1} at {D["sp"][s]}')
    print(' angle  dist  ' + ' '.join(f'{b:>6d}' for b in bands))
    ref = sel[0, 3:]
    for r in sel:
        print(f'{r[1]:6.0f} {r[2]:5.2f} ' + ' '.join(f'{x:6.1f}' for x in r[3:]-ref))
