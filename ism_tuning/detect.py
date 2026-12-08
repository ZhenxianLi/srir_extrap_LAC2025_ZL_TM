"""Detect early reflections (time + DOA) in all 21 measured SRIRs."""
import numpy as np, sys, json
from scipy.signal import hilbert
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from common import *

def detect(srir, fs=FS, tmax_ms=30.0, n_peaks=14, win=24):
    w = srir[0]
    env = np.abs(hilbert(w))
    t_ds = int(np.argmax(env))
    start = t_ds - int(0.0015 * fs)
    stop = t_ds + int(tmax_ms / 1000 * fs)
    e = env.copy(); e[:start] = 0; e[stop:] = 0
    peaks = []
    guard = int(0.0004 * fs)   # 0.4 ms min separation
    for _ in range(n_peaks):
        k = int(np.argmax(e))
        if e[k] <= 0: break
        a, b = max(k - win // 2, 0), k + win // 2
        az, el, dr = pwd_doa(srir[:, a:b].T)
        peaks.append(dict(t=k / fs, amp=float(env[k] / env[t_ds]), az=float(az), el=float(el), dr=float(dr)))
        e[max(k - guard, 0):k + guard] = 0
    peaks.sort(key=lambda p: p['t'])
    return peaks

if __name__ == '__main__':
    ir, src, rec = load_sofa(sys.argv[1])
    out = [detect(ir[i]) for i in range(ir.shape[0])]
    json.dump(dict(peaks=out, src=src.tolist(), rec=rec.tolist()), open(sys.argv[2], 'w'))
    for i in range(3):
        print(i, src[i], rec[i])
        for p in out[i]: print('   t=%.2fms amp=%.2f az=%.0f el=%.0f dr=%.1f' % (p['t']*1e3, p['amp'], np.degrees(p['az']), np.degrees(p['el']), p['dr']))
