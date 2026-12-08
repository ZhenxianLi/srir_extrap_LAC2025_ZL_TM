"""LAC-25 image-source SRIR extrapolation (Python port, no subspace decomposition, no
beamforming) with optional source-directivity correction, evaluated on all same-source
listener pairs of the Arni 6DoF SRIR set.
带声源指向性修正的 LAC-25 镜像源外推（Python 简化移植），在 Arni 数据所有同声源听点对上评估。
usage: python3 extrap_dir.py arni.sofa out_dir"""
import sys, os, json, numpy as np
from scipy.signal import butter, sosfiltfilt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import *

L = 12000          # 0.25 s analysed / 分析长度
ORDER_SH = 4
D = load_arni(sys.argv[1]); OUT = sys.argv[2]; os.makedirs(OUT, exist_ok=True)
IR = np.array(D['ir'][:, :, :L]).transpose(0, 2, 1)   # (21, L, 25)
SV = D['sv']
# global -> eigenmike local frame: local x = ListenerView (+y), local z = up
LX = np.array([0, 1., 0]); LZ = np.array([0, 0, 1.]); LY = np.cross(LZ, LX)
TOL = np.stack([LX, LY, LZ])   # local = TOL @ global

def win(n, r=(5, 10)):
    w = np.ones(n); w[:r[0]] = np.linspace(0, 1, r[0]); w[-r[1]:] = np.linspace(1, 0, r[1]); return w

def emis_angle(e):  # emission unit vec vs source view
    return np.arccos(np.clip(np.dot(e, SV), -1, 1))

def extrapolate(src, ro, rt, srir, mode, A=MODEL_A, Ff=MODEL_F):
    """mode: 'lac' or 'dir'."""
    t0 = onset(srir[:, 0])
    d_o = np.linalg.norm(ro-src); d_t = np.linalg.norm(rt-src)
    off = t0 - d_o/C*FS
    imo = image_sources(src, ro); imt = image_sources(src, rt)
    refl = [(o, t) for o, t in zip(imo, imt) if o[2] > 0]
    refl.sort(key=lambda p: np.linalg.norm(p[0][0]-ro) + np.linalg.norm(p[1][0]-rt))
    work = srir.copy(); un = srir.copy(); out_add = np.zeros_like(srir)
    def move(start_o, start_t, n, vo, vt, go, eo, et):
        if start_o < 0 or start_o+n > L: return
        w = win(n)[:, None]
        seg = un[start_o:start_o+n] * w
        work[start_o:start_o+n] -= seg
        R = rot_matrix_from_to(TOL @ vo, TOL @ vt)
        seg = seg @ sh_rotation(ORDER_SH, R).T * go
        if mode == 'dir':
            h = correction_fir(emis_angle(eo), emis_angle(et), A=A, Ff=Ff)
            seg = np.apply_along_axis(lambda x: np.convolve(x, h), 0, seg)
            start_t -= (len(h)-1)//2
        s = max(start_t, 0); e = min(start_t+len(seg), L)
        if e > s: out_add[s:e] += seg[s-start_t:e-start_t]
    for (po, eo, _), (pt, et, _) in refl:
        do = np.linalg.norm(ro-po); dt = np.linalg.norm(rt-pt)
        move(int(round(do/C*FS+off))-10, int(round(dt/C*FS+off))-10, 48,
             po-ro, pt-rt, do/dt, eo, et)
    # direct sound (4 ms, 50 samples pre-roll) / 直达声
    so = int(round(t0))-50; st = int(round(d_t/C*FS+off))-50
    eo = (ro-src)/d_o; et = (rt-src)/d_t
    move(so, st, 192, src-ro, src-rt, d_o/d_t, eo, et)
    work[:max(st, 0)] = 0
    return work + out_add

BANDS = [125, 250, 500, 1000, 2000, 4000, 8000]
SOS = {fc: butter(3, [fc/2**.5, min(fc*2**.5, FS/2.1)], 'bp', fs=FS, output='sos') for fc in BANDS}
def band_levels(x):
    return np.array([10*np.log10(np.sum(sosfiltfilt(SOS[fc], np.pad(x, 2048))**2)+1e-20) for fc in BANDS])

GRID = fib_grid(64); YG = real_sh(ORDER_SH, *GRID)
def metrics(y, ref):
    t0 = onset(ref[:, 0])
    ds = slice(max(t0-48, 0), t0+96); er = slice(max(t0-48, 0), t0+int(0.05*FS))
    e_ds = band_levels(y[ds, 0]) - band_levels(ref[ds, 0])
    e_er = band_levels(y[er, 0]) - band_levels(ref[er, 0])
    # spatial: HF (2-8 kHz) early (0-20 ms) energy map, beamformed to 64 dirs / 早期高频空间能量图
    sl = slice(max(t0-48, 0), t0+int(0.02*FS))
    hp = butter(4, [2000, 8000], 'bp', fs=FS, output='sos')
    def emap(z):
        zz = sosfiltfilt(hp, z[sl], axis=0) @ YG.T
        return 10*np.log10(np.sum(zz**2, 0)+1e-20)
    e_sp = emap(y) - emap(ref)
    return dict(ds=np.abs(e_ds).mean(), er=np.abs(e_er).mean(), ds_bands=e_ds.tolist(),
                er_bands=e_er.tolist(), sp=np.abs(e_sp - e_sp.mean()).mean(),
                lvl=float(e_er.mean()))

def fit_model(idx_train):
    """Fit A(f) per octave band (p fixed=1) from direct-sound levels of training measurements."""
    th, lv = [], []
    for k in idx_train:
        s, r = D['sp'][k], D['lp'][k]; v = r-s; d = np.linalg.norm(v)
        t0 = onset(IR[k, :, 0]); seg = IR[k, max(t0-48, 0):t0+96, 0]
        th.append(emis_angle(v/d)); lv.append(band_levels(seg) + 20*np.log10(d))
    th = np.array(th); lv = np.array(lv); x = (1-np.cos(th))/2
    A = []
    srcs = [tuple(D['sp'][k]) for k in idx_train]
    for b in range(len(BANDS)):
        # per-source intercept + shared slope: least squares
        us = sorted(set(srcs)); X = np.zeros((len(x), len(us)+1)); X[:, -1] = x
        for i, s in enumerate(srcs): X[i, us.index(s)] = 1
        A.append(np.linalg.lstsq(X, lv[:, b], rcond=None)[0][-1])
    A = np.array(A)
    Ff = np.r_[20, BANDS, 24000]; Aa = np.r_[0, A, A[-1]]
    Aa[1] = min(Aa[1], 0)
    return np.minimum(Aa, 0), Ff

def main():
    res = []
    for s in range(3):
        ks = list(range(s, 21, 3))
        train = [k for k in range(21) if k % 3 != s]
        Afit, Ffit = fit_model(train)
        print(f'source {s+1}: fitted rear attenuation per band (LOSO):', np.round(Afit[1:-1], 1))
        for ko in ks:
            for kt in ks:
                if ko == kt: continue
                src, ro, rt = D['sp'][ko], D['lp'][ko], D['lp'][kt]
                tho = np.degrees(emis_angle((ro-src)/np.linalg.norm(ro-src)))
                tht = np.degrees(emis_angle((rt-src)/np.linalg.norm(rt-src)))
                y = {'orig': IR[ko], 'lac': extrapolate(src, ro, rt, IR[ko], 'lac'),
                     'dir_prior': extrapolate(src, ro, rt, IR[ko], 'dir'),
                     'dir_fit': extrapolate(src, ro, rt, IR[ko], 'dir', Afit, Ffit)}
                r = dict(src=s+1, ko=ko, kt=kt, th_o=tho, th_t=tht)
                for m, v in y.items(): r[m] = metrics(v, IR[kt])
                res.append(r)
                print(f'S{s+1} {ko:2d}->{kt:2d} th {tho:5.0f}->{tht:5.0f}  DS err ' +
                      ' '.join(f'{m}:{r[m]["ds"]:5.1f}' for m in y), flush=True)
    json.dump(res, open(os.path.join(OUT, 'results.json'), 'w'))

if __name__ == '__main__':
    main()
