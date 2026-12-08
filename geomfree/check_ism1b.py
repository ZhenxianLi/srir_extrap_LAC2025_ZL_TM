"""Diagnostic B (fairer): for each 1st-order ISM arrival, steer a 4th-order beam at the ISM direction,
find its energy peak within +-1 ms of the predicted time, then report (a) time offset and
(b) angle between the *global* PWD peak at that time and the ISM direction."""
import sys, numpy as np
sys.argv = ['x']; exec(open('gf_extrap.py').read().split("if __name__")[0])
IR, SP, LP, fs = load(); IR = IR.transpose(0, 2, 1)[:, :14400]
dts, angs, angs_local = [], [], []
for m in range(len(SP)):
    x = IR[m]; src, rec = SP[m], LP[m]; ds = find_ds(x[:, 0], fs)
    d0 = np.linalg.norm(src - rec); off = ds - d0 / C * fs
    imgs = ism(src, rec, 1); di = np.linalg.norm(imgs - rec, axis=1); k = di > d0 + 1e-6
    xn = x * np.sqrt(2 * DEG + 1)[None, :]
    for p, d in zip(imgs[k], di[k]):
        t = int(round(d / C * fs + off)); u = room2mic((p - rec) / d)
        b = xn @ real_sh(ORDER, u[None])[0]
        e = np.convolve(b ** 2, np.ones(12), 'same')
        lo, hi = t - 48, t + 48; tp = lo + int(np.argmax(e[lo:hi]))
        _, P = pwd_frames(x, fs, tp - 12, tp + 13, 24, 1)
        g = GRID[P.sum(0).argmax()]
        dts.append((tp - t) / fs * 1000); angs.append(np.degrees(np.arccos(np.clip(g @ u, -1, 1))))
dts, angs = np.array(dts), np.array(angs)
print(f'[B] 1st-order ISM, beam-search +-1 ms: median |dt| = {np.median(np.abs(dts)):.2f} ms; '
      f'global PWD peak vs ISM dir at beam peak: median {np.median(angs):.0f} deg, <30deg {np.mean(angs<30):.0%}')
