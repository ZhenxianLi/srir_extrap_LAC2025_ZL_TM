"""Diagnostic: how well do geometry-free detected arrivals match order-2 shoebox ISM arrivals?"""
import sys, numpy as np
sys.argv = ['x']; exec(open('gf_extrap.py').read().split("if __name__")[0])
IR, SP, LP, fs = load(); IR = IR.transpose(0, 2, 1)[:, :14400]
tol_t, res = 0.5, []
for m in range(len(SP)):
    x = IR[m]; src, rec = SP[m], LP[m]; ds = find_ds(x[:, 0], fs)
    d0 = np.linalg.norm(src - rec); off = ds - d0 / C * fs
    imgs = ism(src, rec); di = np.linalg.norm(imgs - rec, axis=1); imgs, di = imgs[di > d0 + 1e-6], di[di > d0 + 1e-6]
    ti = di / C * fs + off; ui = (imgs - rec) / di[:, None]
    for t, u in detect_arrivals(x, fs, ds, K=20):
        dt = np.abs(ti - t) / fs * 1000; j = dt.argmin()
        ang = np.degrees(np.arccos(np.clip(mic2room(u) @ ui[j], -1, 1)))
        res.append((dt[j], ang))
res = np.array(res); hit = res[:, 0] < tol_t
print(f'detected arrivals: {len(res)}; within {tol_t} ms of an ISM arrival: {hit.mean():.0%}; '
      f'median angle error of those: {np.median(res[hit,1]):.0f} deg; with angle<30deg: {(hit & (res[:,1]<30)).mean():.0%}')
