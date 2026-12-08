"""Diagnostic: at each predicted 1st-order shoebox ISM arrival time, where does the measured SRIR's PWD peak point?"""
import sys, numpy as np
sys.argv = ['x']; exec(open('gf_extrap.py').read().split("if __name__")[0])
IR, SP, LP, fs = load(); IR = IR.transpose(0, 2, 1)[:, :14400]
out = []
for m in range(len(SP)):
    x = IR[m]; src, rec = SP[m], LP[m]; ds = find_ds(x[:, 0], fs)
    d0 = np.linalg.norm(src - rec); off = ds - d0 / C * fs
    imgs = ism(src, rec, 1); di = np.linalg.norm(imgs - rec, axis=1); k = di > d0 + 1e-6
    for p, d in zip(imgs[k], di[k]):
        t = int(round(d / C * fs + off)); u = (p - rec) / d
        _, P = pwd_frames(x, fs, t - 12, t + 36, 24, 6)
        best = GRID[P.max(0).argmax()] if False else GRID[P.sum(0).argmax()]
        out.append(np.degrees(np.arccos(np.clip(mic2room(best) @ u, -1, 1))))
out = np.array(out)
print(f'1st-order ISM arrivals: {len(out)}; median angle(PWD peak, ISM dir) = {np.median(out):.0f} deg; <30deg: {(out<30).mean():.0%}')
