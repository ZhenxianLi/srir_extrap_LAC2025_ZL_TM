"""Low-frequency error of SRIR extrapolation (grid point -> neighbour point).

SIMULATION STAND-IN FOR TREBLE10: huggingface.co is blocked from this cloud
session (egress proxy 403), so the Treble10 rir_hoa8 data could not be
downloaded. Ground truth here is a dense image-source model of a shoebox
(8th-order ACN/SN3D plane-wave encoding, all images up to 0.3 s), which
reproduces room modes below the Schroeder frequency but NOT diffraction
(no furniture). The pipeline (grid geometry, order, metrics) mirrors Treble10
so the same script can be pointed at the real data later (see load_* hook).

Methods compared (all geometry-free, i.e. no room dims needed):
  C0  none        : reuse source-point SRIR unchanged
  C1  direct      : move only direct sound (delay, 1/r gain, new direction)
  C2  sdm         : SDM-style: every sample -> virtual image source at c*t along
                    its intensity DOA, re-timed/re-gained/re-encoded at target
                    (stand-in for the LAC image-source mapping without geometry)
  C3  sdm_eq      : C2 + per-octave energy-envelope equalisation to source point
  C4  hybrid      : C1 below 200 Hz, C3 above
  C5  gf20        : geometry-free arrival remapping (LAC loop, 20 detected arrivals)
"""
import numpy as np
import json, sys, os
from math import factorial
from scipy.special import lpmv
from scipy.signal import butter, sosfiltfilt

C = 343.0
FS = 16000
NLEN = int(0.3 * FS)
ORDER = 8
NCH = (ORDER + 1) ** 2
ROOM = np.array(json.loads(os.environ.get('ROOM', '[7.87, 5.75, 2.91]')))  # default: LAC box
BETA = float(os.environ.get('BETA', '0.85'))  # wall reflection coeff
OUT = os.environ.get('OUT', 'results')


def sh_real(order, az, el):
    """Real SH, ACN / SN3D, no Condon-Shortley. az, el arrays (rad). -> (len, nch)"""
    az = np.atleast_1d(az); el = np.atleast_1d(el)
    out = np.zeros((az.size, (order + 1) ** 2))
    x = np.sin(el)
    for n in range(order + 1):
        for m in range(-n, n + 1):
            am = abs(m)
            norm = np.sqrt((2 - (m == 0)) * factorial(n - am) / factorial(n + am))
            P = lpmv(am, n, x) * (-1) ** am
            trig = np.cos(am * az) if m >= 0 else np.sin(am * az)
            out[:, n * n + n + m] = norm * P * trig
    return out


def frac_delay_add(buf, t_smp, gains, half=16):
    """Add band-limited impulses at fractional times; gains (N, nch)."""
    n0 = np.floor(t_smp).astype(int)
    frac = t_smp - n0
    k = np.arange(-half, half + 1)
    win = np.hanning(2 * half + 3)[1:-1]
    for j, kk in enumerate(k):
        h = np.sinc(kk - frac) * win[j]
        idx = n0 + kk
        ok = (idx >= 0) & (idx < buf.shape[1])
        np.add.at(buf.T, idx[ok], gains[ok] * h[ok, None])


def ism_srir(src, rcv, tmax=NLEN / FS):
    """Dense shoebox ISM SRIR (81 x NLEN), plane-wave SH encoding."""
    rmax = C * tmax
    nx = [int(np.ceil(rmax / (2 * L))) + 1 for L in ROOM]
    rng = [np.arange(-n, n + 1) for n in nx]
    imgs, refl = [], []
    for p in ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1)):
        Q = np.stack(np.meshgrid(*rng, indexing='ij'), -1).reshape(-1, 3)
        pos = (1 - 2 * np.array(p)) * src + 2 * Q * ROOM
        order = np.abs(Q - np.array(p)).sum(1) + np.abs(Q).sum(1)
        imgs.append(pos); refl.append(order)
    pos = np.concatenate(imgs); order = np.concatenate(refl)
    d = pos - rcv
    r = np.linalg.norm(d, axis=1)
    keep = r < rmax - 1
    d, r, order = d[keep], r[keep], order[keep]
    az = np.arctan2(d[:, 1], d[:, 0]); el = np.arcsin(d[:, 2] / r)
    g = (BETA ** order / r)[:, None] * sh_real(ORDER, az, el)
    buf = np.zeros((NCH, NLEN))
    frac_delay_add(buf, r / C * FS, g)
    return buf


# ---------------- extrapolation methods ----------------

def intensity_doa(A, win=16):
    """Sample-wise DOA from smoothed first-order intensity (ACN: Y,Z,X = ch1,2,3)."""
    W, Y, Z, X = A[0], A[1], A[2], A[3]
    k = np.hanning(win); k /= k.sum()
    I = np.stack([np.convolve(W * X, k, 'same'), np.convolve(W * Y, k, 'same'),
                  np.convolve(W * Z, k, 'same')], 1)
    I /= np.linalg.norm(I, axis=1, keepdims=True) + 1e-20
    return I


def direct_window(A, pre=0.5e-3, post=2.5e-3):
    n = np.argmax(np.abs(A[0]))
    a, b = max(0, n - int(pre * FS)), n + int(post * FS)
    w = np.zeros(A.shape[1]); w[a:b] = 1
    ramp = int(0.5e-3 * FS)
    w[b - ramp:b] = np.hanning(2 * ramp)[ramp:]
    return w, n


def extrap_direct(A, rx0, rx1, src_est):
    w, n = direct_window(A)
    d0 = np.linalg.norm(src_est - rx0)
    v1 = src_est - rx1; d1 = np.linalg.norm(v1)
    shift = (d1 - d0) / C * FS
    D = A * w
    R = A * (1 - w)
    # shift W of direct part (frequency-domain fractional delay), re-encode at new DOA
    N = A.shape[1]
    f = np.fft.rfftfreq(N)
    Wd = np.fft.irfft(np.fft.rfft(D[0]) * np.exp(-2j * np.pi * f * shift), N) * d0 / d1
    Y1 = sh_real(ORDER, np.arctan2(v1[1], v1[0]), np.arcsin(v1[2] / d1))[0]
    return R + Y1[:, None] * Wd[None, :]


def extrap_sdm(A, rx0, rx1):
    doa = intensity_doa(A)
    n = np.arange(A.shape[1])
    r0 = np.maximum(n / FS * C, 0.05)
    P = rx0 + r0[:, None] * doa
    v = P - rx1
    r1 = np.linalg.norm(v, axis=1)
    az = np.arctan2(v[:, 1], v[:, 0]); el = np.arcsin(np.clip(v[:, 2] / r1, -1, 1))
    g = (A[0] * r0 / r1)[:, None] * sh_real(ORDER, az, el)
    buf = np.zeros_like(A)
    m = np.abs(A[0]) > 0
    frac_delay_add(buf, r1[m] / C * FS, g[m])
    return buf


def extrap_sdm_eq(As, A0, tw=0.02):
    """SDM + per-octave energy-envelope equalisation to the source-point SRIR
    (standard SDM low-frequency fix; envelopes smoothed over tw seconds)."""
    out = np.zeros_like(As)
    k = np.hanning(int(tw * FS)); k /= k.sum()
    for fc in [31.5] + BANDS:   # contiguous, non-overlapping octaves up to 0.95*Nyquist
        lo, hi = fc / np.sqrt(2), (fc * np.sqrt(2) if fc < BANDS[-1] else FS / 2 * 0.95)
        sos = butter(3, [lo, hi], 'band', fs=FS, output='sos')
        bs, b0 = sosfiltfilt(sos, As, axis=-1), sosfiltfilt(sos, A0[0])
        es = np.convolve(bs[0] ** 2, k, 'same'); e0 = np.convolve(b0 ** 2, k, 'same')
        out += bs * np.sqrt((e0 + 1e-30) / (es + 1e-30))[None, :]
    return out


def _gf():
    import gf_extrap_upstream as g
    if g.ORDER != ORDER:
        g.ORDER = ORDER; g.YG = g.real_sh(ORDER, g.GRID); g.YG_PINV = np.linalg.pinv(g.YG)
        g.DEG = np.concatenate([[n] * (2 * n + 1) for n in range(ORDER + 1)])
        g.room2mic = lambda v: v; g.mic2room = lambda v: v
    if hasattr(g, 'LATENCY_S'):
        g.LATENCY_S = 0.0   # callers remove system latency so t=0 is emission
    g.C = C
    return g


def extrap_gf(A, rx0, rx1, src_est, K=20):
    """Geometry-free arrival remapping from branch claude/geomfree-extrap
    (gf_extrap_upstream.py), run at order 8, room frame = mic frame, latency 0."""
    out, _ = _gf().extrapolate(A.T.copy(), FS, src_est, rx0, rx1, 'gf', K=K)
    return out.T


def extrap_gf_xover(A, rx0, rx1, src_est, fc, low='orig', K=20):
    """Band-split version (upstream extrapolate_xover): below fc keep original ('orig')
    or move direct sound only ('ds'); above fc geometry-free remapping."""
    out, _ = _gf().extrapolate_xover(A.T.copy(), FS, src_est, rx0, rx1, fc=fc, low=low, K=K)
    return out.T


def lr_split(x, fc):
    lo = butter(2, fc, 'low', fs=FS, output='sos'); hi = butter(2, fc, 'high', fs=FS, output='sos')
    return sosfiltfilt(lo, x, axis=-1), sosfiltfilt(hi, x, axis=-1)


def extrap_hybrid(Adir, Asdm, fc=200.0):
    return lr_split(Adir, fc)[0] + lr_split(Asdm, fc)[1]


# ---------------- metrics ----------------
BANDS = [63, 125, 250, 500, 1000, 2000, 4000]


def band(x, fc):
    sos = butter(3, [fc / np.sqrt(2), min(fc * np.sqrt(2), FS / 2 * 0.95)], 'band', fs=FS, output='sos')
    return sosfiltfilt(sos, x, axis=-1)


def metrics(est, ref):
    out = {}
    for fc in BANDS:
        e, r = band(est, fc), band(ref, fc)
        nmse_w = 10 * np.log10(np.sum((e[0] - r[0]) ** 2) / np.sum(r[0] ** 2))
        nmse_all = 10 * np.log10(np.sum((e - r) ** 2) / np.sum(r ** 2))
        lvl = 10 * np.log10(np.sum(e[0] ** 2) / np.sum(r[0] ** 2))
        ne = int(0.05 * FS)
        lvl_early = 10 * np.log10(np.sum(e[0, :ne] ** 2) / np.sum(r[0, :ne] ** 2))
        out[fc] = dict(nmse_w=nmse_w, nmse_sh=nmse_all, dL=lvl, dL_early=lvl_early)
    return out


def main(npairs=24, seed=0):
    rng = np.random.default_rng(seed)
    src = np.array([1.6, 1.3, 1.5])
    # Treble10-like grid: 0.5 m spacing, height 1.0 m
    gx = np.arange(1.0, ROOM[0] - 0.9, 0.5); gy = np.arange(1.0, ROOM[1] - 0.9, 0.5)
    res = {}
    cache = {}

    def get(p):
        key = tuple(np.round(p, 3))
        if key not in cache:
            cache[key] = ism_srir(src, np.array(p))
        return cache[key]

    for dist in (0.5, 1.0, 1.5):
        res[dist] = {k: [] for k in ('none', 'direct', 'sdm', 'sdm_eq', 'hybrid', 'gf20')}
        cnt = 0
        while cnt < npairs:
            p0 = np.array([rng.choice(gx), rng.choice(gy), 1.0])
            ang = rng.choice(np.arange(8)) * np.pi / 4
            step = np.round(np.array([np.cos(ang), np.sin(ang), 0]) * dist / 0.5) * 0.5
            if np.linalg.norm(step) == 0:
                continue
            p1 = p0 + step
            if not (0.9 < p1[0] < ROOM[0] - 0.9 and 0.9 < p1[1] < ROOM[1] - 0.9):
                continue
            if np.linalg.norm(p0 - src) < 1.0 or np.linalg.norm(p1 - src) < 1.0:
                continue
            A0, A1 = get(p0), get(p1)
            # geometry-free source estimate: direct DOA + direct delay (t=0 known)
            w, n = direct_window(A0)
            doa = intensity_doa(A0)[n]
            src_est = p0 + doa * n / FS * C
            Ad = extrap_direct(A0, p0, p1, src_est)
            As = extrap_sdm(A0, p0, p1)
            Ae = extrap_sdm_eq(As, A0)
            Ah = extrap_hybrid(Ad, Ae)
            Ag = extrap_gf(A0, p0, p1, src_est)
            for k, E in (('none', A0), ('direct', Ad), ('sdm', As), ('sdm_eq', Ae), ('hybrid', Ah), ('gf20', Ag)):
                res[dist][k].append(metrics(E, A1))
            cnt += 1
            print(f'd={dist} pair {cnt}', flush=True)
    return res


if __name__ == '__main__':
    npairs = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    res = main(npairs)
    os.makedirs(OUT, exist_ok=True)
    with open(OUT + '/metrics_raw.json', 'w') as f:
        json.dump({str(d): {m: [{str(b): v for b, v in r.items()} for r in L] for m, L in dd.items()}
                   for d, dd in res.items()}, f)
