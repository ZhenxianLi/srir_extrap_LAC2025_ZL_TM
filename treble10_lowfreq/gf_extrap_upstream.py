# Copied from branch claude/geomfree-extrap geomfree/gf_extrap.py (beam extraction + extrapolate_xover);
# [treble10] patches: lazy h5py, DS-window guard for short delays. ORDER/LATENCY/frames set by sim_extrap.extrap_gf.
"""Geometry-free SRIR extrapolation vs. LAC (shoebox ISM) on the Arni 6DoF dataset.

Python re-implementation (no MATLAB in this environment) of the LAC arrival
re-mapping step, with two ways of obtaining the arrival list:
  * 'lac'   : order-2 shoebox image sources (needs room dimensions)
  * 'gf'    : arrivals detected directly in the measured SRIR (time + DOA),
              each arrival placed as an image source at r + c*t*u (no geometry)
  * 'gfds'  : geometry-free, direct sound only (all reflections left in place)
  * 'orig'  : no extrapolation (C1 baseline)
Simplifications vs MATLAB: no subspace decomposition, rotation done by
least-squares SH resampling (minimal rotation) instead of yaw/pitch rotateHOA.
"""
import sys, json, itertools
import numpy as np  # [treble10] h5py imported lazily in load()
from scipy.special import sph_harm_y
from scipy.signal import find_peaks, butter, sosfiltfilt

C = 343.0
ROOM = np.array([7.87, 5.75, 2.91])
ORDER = 4

def real_sh(order, dirs):
    """Real SH (ACN, N3D-like up to per-degree scale) at unit vectors dirs (K,3)."""
    az = np.arctan2(dirs[:, 1], dirs[:, 0]); pol = np.arccos(np.clip(dirs[:, 2], -1, 1))
    Y = []
    for n in range(order + 1):
        for m in range(-n, n + 1):
            y = sph_harm_y(n, abs(m), pol, az)
            if m < 0:   v = np.sqrt(2) * (-1) ** m * y.imag
            elif m == 0: v = y.real
            else:       v = np.sqrt(2) * (-1) ** m * y.real
            Y.append(v * np.sqrt(4 * np.pi))
    return np.stack(Y, 1)

def fib_grid(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n; phi = np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z ** 2)
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], 1)

GRID = fib_grid(400)
YG = real_sh(ORDER, GRID)
YG_PINV = np.linalg.pinv(YG)
# data are SN3D-like: per-degree scaling between data and our basis
DEG = np.concatenate([[n] * (2 * n + 1) for n in range(ORDER + 1)])

def sign_fix_check(srir, u_true):
    pass

def rot_between(a, b):
    a = a / np.linalg.norm(a); b = b / np.linalg.norm(b)
    v = np.cross(a, b); s = np.linalg.norm(v); cth = a @ b
    if s < 1e-9: return np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * ((1 - cth) / s ** 2)

def sh_rot_matrix(R):
    # g(x) = f(R^T x)  ->  coefs' = pinv(Y(grid)) Y(R^T grid) coefs   (per-degree scale cancels)
    return YG_PINV @ real_sh(ORDER, GRID @ R)  # rows of GRID @ R = (R^T g)^T

# room frame -> mic frame (ListenerView = +y): x_m = y_r, y_m = -x_r
def room2mic(v): return np.stack([v[..., 1], -v[..., 0], v[..., 2]], -1)
def mic2room(v): return np.stack([-v[..., 1], v[..., 0], v[..., 2]], -1)

def load():
    import h5py
    f = h5py.File(sys.argv[1] if len(sys.argv) > 1 else '/home/claude/data/arni.sofa', 'r')
    return np.array(f['Data.IR']), np.array(f['SourcePosition']), np.array(f['ListenerPosition']), float(np.array(f['Data.SamplingRate'])[0])

def ism(src, rec, order=2):
    """Shoebox image sources up to `order` (sum |n| <= order on each axis count)."""
    out = []
    rng = range(-order, order + 1)
    for nx, ny, nz in itertools.product(rng, rng, rng):
        if abs(nx) + abs(ny) + abs(nz) > order: continue
        p = []
        for n, s, L in ((nx, src[0], ROOM[0]), (ny, src[1], ROOM[1]), (nz, src[2], ROOM[2])):
            p.append(n * L + (s if n % 2 == 0 else L - s))
        out.append(np.array(p))
    return np.array(out)  # includes direct (0,0,0)

def find_ds(w, fs, rel=0.3):
    """Direct-sound onset: first local max exceeding rel*max (argmax alone picks a reflection
    when the loudspeaker faces away; see source-directivity thread)."""
    a = np.abs(w[: int(0.05 * fs)]); i = int(np.argmax(a > rel * a.max()))
    return i + int(np.argmax(a[i:i + 24]))

def pwd_frames(srir, fs, t0, t1, frame, hop, grid=GRID):
    """Hyper-cardioid-ish PWD power on grid over frames: returns times, P (T,K)."""
    Yd = real_sh(ORDER, grid)
    # undo SN3D-ish per-degree weighting so beams are sharp: data ~ N3D / sqrt(2n+1)
    x = srir * np.sqrt(2 * DEG + 1)[None, :]
    B = x @ Yd.T  # (N, K) beam signals
    ts, P = [], []
    for s in range(t0, t1 - frame, hop):
        ts.append(s + frame // 2); P.append((B[s:s + frame] ** 2).sum(0))
    return np.array(ts), np.array(P)

def detect_arrivals(srir, fs, ds, tmax_ms=40, K=20):
    """Geometry-free: time-direction peaks of PWD power after the direct sound."""
    frame, hop = int(0.0005 * fs), int(0.000125 * fs)
    t0 = ds + int(0.0015 * fs); t1 = ds + int(tmax_ms / 1000 * fs)
    ts, P = pwd_frames(srir, fs, t0, t1, frame, hop)
    pk = P.max(1); arg = P.argmax(1)
    directness = pk / P.mean(1)
    score = pk * (directness > 3.0)
    idx, _ = find_peaks(score, distance=max(1, int(0.0005 * fs / hop)))
    idx = idx[np.argsort(score[idx])[::-1][:K]]
    arr = [(int(ts[i]), GRID[arg[i]]) for i in sorted(idx)]
    return arr

def window_extract(x, start, dur):
    ramp = (5, 10)
    w = np.ones(dur); w[:ramp[0]] = np.linspace(0, 1, ramp[0]); w[-ramp[1]:] = np.linspace(1, 0, ramp[1])
    W = np.zeros(x.shape[0]); W[start:start + dur] = w
    return x[start:start + dur] * w[:, None], x * (1 - W[:, None])

def steer(u):
    """Plane-wave steering vector in the data's (SN3D-like) channel basis."""
    return real_sh(ORDER, u[None])[0] / np.sqrt(2 * DEG + 1)

EXTRACT = 'beam'
DS_MODE = 'beam'  # or 'window2ms'; window-mode (LAC original) always uses the 4 ms full window  # 'window' = LAC original (move whole window); 'beam' = move only the plane-wave component

def remap(srir, fs, arrivals, ds_info, extract=None):
    """arrivals: list of (t_orig_samp, t_tar_samp, u_orig_mic, u_tar_mic, gain). LAC-style loop.
    extract='window': cut the whole windowed segment (LAC) -> leaves holes.
    extract='beam'  : subtract only the rank-1 plane-wave projection onto u_orig (residual stays in place)."""
    extract = extract or EXTRACT
    pre, dur = 10, int(0.001 * fs)
    out = srir.copy()
    for (to, tt, uo, ut, g) in arrivals:
        s = tt - pre
        if s < 0 or s + dur > out.shape[0] or to - pre < 0: continue
        if extract == 'window':
            seg, out = window_extract(out, to - pre, dur)
            seg = seg @ sh_rot_matrix(rot_between(uo, ut)).T
        else:
            seg, _ = window_extract(out, to - pre, dur)
            ao, at = steer(uo), steer(ut)
            sig = seg @ ao / (ao @ ao)          # plane-wave signal from u_orig
            out[to - pre: to - pre + dur] -= np.outer(sig, ao)
            seg = np.outer(sig, at)
        out[s:s + dur] += seg * g
    to, tt, uo, ut, g = ds_info
    if extract == 'window':
        pre, dur = min(50, to, tt), int(0.004 * fs)  # [treble10] guard short delays at low fs
        seg, out = window_extract(out, to - pre, dur)
        seg = seg @ sh_rot_matrix(rot_between(uo, ut)).T
    elif DS_MODE == 'window2ms':  # short DS window (2 ms), move the full segment
        pre, dur = min(24, to, tt), int(0.002 * fs)  # [treble10] guard
        seg, out = window_extract(out, to - pre, dur)
        seg = seg @ sh_rot_matrix(rot_between(uo, ut)).T
    else:  # 'beam': move only the plane-wave component of the 4 ms DS window, keep its residual
        pre, dur = min(50, to, tt), int(0.004 * fs)  # [treble10] guard short delays at low fs
        seg, _ = window_extract(out, to - pre, dur)
        ao, at = steer(uo), steer(ut)
        sig = seg @ ao / (ao @ ao)
        out[to - pre: to - pre + dur] -= np.outer(sig, ao)
        seg = np.outer(sig, at)
    out[: max(0, tt - pre + 1)] = 0
    out[tt - pre: tt - pre + dur] += seg * g
    return out

LATENCY_S = 0.29e-3  # system latency, median over the 21 Arni SRIRs (onset vs geometric distance)

def ds_time(src, rec, fs):
    """Direct-sound sample from known positions + latency (robust; onset picking fails for 2/21 SRIRs)."""
    return int(round(np.linalg.norm(src - rec) / C * fs + LATENCY_S * fs))

def extrapolate(srir, fs, src, rec_o, rec_t, method, K=20, extract=None):
    """Public API. srir (N,25) SN3D/ACN, positions in room metres. method in orig|gfds|lac|gf. Returns (srir_new, n_arrivals)."""
    ds = ds_time(src, rec_o, fs)
    d_o = np.linalg.norm(src - rec_o); d_t = np.linalg.norm(src - rec_t)
    off = ds - d_o / C * fs  # system latency (samples), calibrated from DS
    u_ds_o = room2mic((src - rec_o) / d_o); u_ds_t = room2mic((src - rec_t) / d_t)
    ds_info = (ds, int(round(d_t / C * fs + off)), u_ds_o, u_ds_t, d_o / d_t)
    arr = []
    if method == 'orig':
        return srir.copy(), 0
    if method == 'lac':
        imgs = ism(src, rec_o)
        dist_o = np.linalg.norm(imgs - rec_o, axis=1); imgs = imgs[dist_o > d_o + 1e-6]
        imgs_t = imgs  # same source -> same image sources
        do = np.linalg.norm(imgs - rec_o, axis=1); dt = np.linalg.norm(imgs - rec_t, axis=1)
        order = np.argsort((do + dt) / 2)
        for i in order:
            arr.append((int(round(do[i] / C * fs + off)), int(round(dt[i] / C * fs + off)),
                        room2mic((imgs[i] - rec_o) / do[i]), room2mic((imgs[i] - rec_t) / dt[i]), do[i] / dt[i]))
    elif method.startswith('gf'):
        if method == 'gf':
            for (t, u_mic) in detect_arrivals(srir, fs, ds, K=K):
                r = (t - off) / fs * C
                xs = rec_o + mic2room(u_mic) * r  # image source position, no geometry used
                dt = np.linalg.norm(xs - rec_t)
                arr.append((t, int(round(dt / C * fs + off)), u_mic, room2mic((xs - rec_t) / dt), r / dt))
    return remap(srir, fs, arr, ds_info, extract), len(arr)


def split_bands(x, fs, fc):
    """Zero-phase complementary split: low = Butterworth-4 LP applied forward-backward; high = x - low (perfect reconstruction)."""
    lo = sosfiltfilt(butter(4, fc, 'low', fs=fs, output='sos'), x, axis=0)
    return lo, x - lo

def extrapolate_xover(srir, fs, src, rec_o, rec_t, fc=250.0, low='ds', K=20, high_method='gf'):
    """Band-split extrapolation. Below fc: 'orig' (untouched) or 'ds' (direct sound moved only);
    above fc: full arrival re-mapping with high_method ('gf' or 'lac'). Returns (srir_new, n_arrivals)."""
    lo, hi = split_bands(srir, fs, fc)
    y_hi, n = extrapolate(hi, fs, src, rec_o, rec_t, high_method, K=K)
    y_lo = lo.copy() if low == 'orig' else extrapolate(lo, fs, src, rec_o, rec_t, 'gfds')[0]
    return y_lo + y_hi, n

def octave_err(y, ref, fs, ds_ref, T=0.1, bands=(63, 125, 250, 500, 1000, 2000, 4000, 8000)):
    """Per-octave |dB| level difference of W channel, first T s from target DS-2 ms (signed, for pairing)."""
    s = max(0, ds_ref - int(0.002 * fs)); e = s + int(T * fs)
    n = 2 ** 15
    X = np.abs(np.fft.rfft(y[s:e, 0], n)) ** 2; R = np.abs(np.fft.rfft(ref[s:e, 0], n)) ** 2
    fr = np.fft.rfftfreq(n, 1 / fs)
    out = []
    for c in bands:
        m = (fr >= c / 2 ** 0.5) & (fr < c * 2 ** 0.5)
        out.append(10 * np.log10((X[m].sum() + 1e-12) / (R[m].sum() + 1e-12)))
    return np.array(out)

# ---------------- metrics ----------------
def env_err(y, ref, fs, ds_ref, T=0.05):
    """Mean |dB| difference of 1 ms W-channel energy envelope, DS_ref-2ms .. +T."""
    f = int(0.001 * fs); s0 = ds_ref - 2 * f
    e = lambda x: np.array([np.sum(x[i:i + f, 0] ** 2) for i in range(s0, s0 + int(T * fs), f)]) + 1e-12
    return float(np.mean(np.abs(10 * np.log10(e(y) / e(ref)))))

def thirdoct_levels(x, fs, fmin=63, fmax=16000):
    X = np.abs(np.fft.rfft(x, 2 ** 14)) ** 2; fr = np.fft.rfftfreq(2 ** 14, 1 / fs)
    fc = 1000 * 2 ** (np.arange(-24, 15) / 3); fc = fc[(fc >= fmin) & (fc <= fmax)]
    L = [10 * np.log10(X[(fr >= c * 2 ** (-1 / 6)) & (fr < c * 2 ** (1 / 6))].sum() + 1e-12) for c in fc]
    return fc, np.array(L)

def colour_err(y, ref, fs, ds_ref, T=0.1):
    s = max(0, ds_ref - int(0.002 * fs)); e = s + int(T * fs)
    fc, a = thirdoct_levels(y[s:e, 0], fs); _, b = thirdoct_levels(ref[s:e, 0], fs)
    d = a - b
    lo = fc < 500
    return float(np.mean(np.abs(d))), float(np.mean(np.abs(d[lo]))), float(np.mean(np.abs(d[~lo])))

def loc_err(y, ref, fs, ds_ref, T=0.03):
    """Energy-weighted angular error (deg) between per-frame PWD peak directions (1 ms frames, 2-8 kHz-ish via full band)."""
    f = int(0.001 * fs); s0 = ds_ref - f; s1 = ds_ref + int(T * fs)
    _, Py = pwd_frames(y, fs, s0, s1, f, f // 2); _, Pr = pwd_frames(ref, fs, s0, s1, f, f // 2)
    uy = GRID[Py.argmax(1)]; ur = GRID[Pr.argmax(1)]
    ang = np.degrees(np.arccos(np.clip((uy * ur).sum(1), -1, 1)))
    w = Pr.mean(1)
    return float((ang * w).sum() / w.sum())

if __name__ == '__main__':
    IR, SP, LP, fs = load()
    IR = IR.transpose(0, 2, 1)  # (M, N, 25)
    IR = IR[:, :int(0.3 * fs)]
    methods = ['orig', 'gfds', 'lac', 'gf', 'lacW', 'gfW']
    Ks = [int(k) for k in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['20'])]
    rows = []
    srcs = np.unique(SP, axis=0)
    for src in srcs:
        idx = [i for i in range(len(SP)) if np.allclose(SP[i], src)]
        for io, it in itertools.permutations(idx, 2):
            ref = IR[it]; ds_ref = ds_time(src, LP[it], fs)
            for m in methods:
                for K in (Ks if m.startswith('gf') and m != 'gfds' else [0]):
                    y, n = extrapolate(IR[io], fs, src, LP[io], LP[it], m.rstrip('W'), K=K, extract='window' if m.endswith('W') else 'beam')
                    ce = colour_err(y, ref, fs, ds_ref)
                    rows.append(dict(src=src.tolist(), ro=LP[io].tolist(), rt=LP[it].tolist(),
                                     dist=float(np.linalg.norm(LP[io] - LP[it])), method=(m.rstrip('W') + (str(K) if K else '') + ('-window' if m.endswith('W') else '')), narr=n,
                                     env=env_err(y, ref, fs, ds_ref), col=ce[0], col_lo=ce[1], col_hi=ce[2],
                                     loc=loc_err(y, ref, fs, ds_ref)))
            print(len(rows), flush=True, end=' ')
    json.dump(rows, open('/home/claude/repo/geomfree/results.json', 'w'), indent=0)
