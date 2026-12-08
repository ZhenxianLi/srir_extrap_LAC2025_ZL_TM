"""Methods from parallel project threads, adapted to the common signature
f(srir_orig, fs, geom) -> srir_est so they run on the same 420 Arni pairs.

* lac_dir      : LAC + source-directivity correction (branch claude/project-thread-sw205g,
                 directivity/). Prior parametric Genelec-8331A-class model
                 off-axis dB = A(f)*((1-cos th)/2), SourceView = (0,-1,0) (room frame).
                 Each moved arrival gets FIR D(th_t,f)/D(th_o,f). The LOSO-fitted variant
                 of that branch is not ported (needs per-source fitting loop).
* joint        : order-independent joint DOA+TOA least-squares separation of the
                 predicted arrivals + fractional delay re-encoding (branch
                 claude/project-thread-zh5sih, path_continuity/joint_extrap, track=False).
                 Adapted: SN3D steering vectors (data are SN3D, branch used N3D synthetic),
                 mic-frame directions, measured-onset time alignment, full-length IR.
"""
import numpy as np
from scipy.signal import firwin2
from .baselines import lac, image_sources, C
from .sh import real_sh, cart2sph

SOURCE_VIEW = np.array([0., -1, 0])
MODEL_F = np.array([20, 100, 200, 400, 800, 1600, 3200, 6400, 12800, 24000])
MODEL_A = np.array([0, -1, -3, -7, -10, -12, -14, -16, -20, -22])


def _dir_db(th, f):
    a = np.interp(np.log(np.maximum(f, 1)), np.log(MODEL_F), MODEL_A)
    return a * ((1 - np.cos(th)) / 2)


_FIR = {}


def directivity_fir(e_o, e_t, fs, ntaps=255, clamp=20):
    th_o = np.arccos(np.clip(e_o @ SOURCE_VIEW, -1, 1)); th_t = np.arccos(np.clip(e_t @ SOURCE_VIEW, -1, 1))
    key = (round(th_o, 3), round(th_t, 3))
    if key not in _FIR:
        f = np.linspace(0, fs / 2, 257)
        g = np.clip(_dir_db(th_t, f) - _dir_db(th_o, f), -clamp, clamp)
        _FIR[key] = firwin2(ntaps, f, 10 ** (g / 20), fs=fs)
    return _FIR[key]


def lac_dir(srir, fs, geom):
    return lac(srir, fs, geom, arrival_filter=directivity_fir)


def _frac_shift(sig, shift):
    n = 1 << int(np.ceil(np.log2(len(sig) * 2)))
    S = np.fft.rfft(sig, n); f = np.fft.rfftfreq(n)
    return np.fft.irfft(S * np.exp(-2j * np.pi * f * shift), n)[:len(sig)]


def joint(srir, fs, geom, ord_imgsrc=2, lam=1e-2):
    T, Q = srir.shape; order = int(np.sqrt(Q)) - 1
    so, lo, st, lt, dim, to_mic = (geom[k] for k in ("src_o", "lis_o", "src_t", "lis_t", "room_dim", "to_mic"))
    pos_o = np.vstack([so, image_sources(lo, so, dim, ord_imgsrc)])
    pos_t = np.vstack([st, image_sources(lt, st, dim, ord_imgsrc)])
    nr = np.r_[0, np.ones(len(pos_o) - 1)]
    d_o = np.linalg.norm(pos_o - lo, axis=1); d_t = np.linalg.norm(pos_t - lt, axis=1)
    a = np.abs(srir[:, 0]); shift = int(np.argmax(a >= 0.2 * a.max())) - d_o[0] / C * fs
    t_o = d_o / C * fs + shift; t_t = d_t / C * fs + shift
    Yo = real_sh(order, *cart2sph(to_mic(pos_o - lo)))
    Yt = real_sh(order, *cart2sph(to_mic(pos_t - lt)))
    keep = np.where(t_o < T - 200)[0]
    pre = np.where(nr == 0, 48, 10); dur = np.where(nr == 0, 192, 48)
    act = np.zeros((T, len(d_o)), bool)
    for i in keep:
        s = int(round(t_o[i])) - pre[i]
        act[max(s, 0):s + dur[i], i] = True
    S = np.zeros((T, len(d_o)))
    for n in np.where(act.any(1))[0]:
        idx = np.where(act[n])[0]; A = Yo[idx].T
        S[n, idx] = np.linalg.solve(A.T @ A + lam * np.eye(len(idx)), A.T @ srir[n])
    out = srir - S @ Yo
    out[:max(int(round(t_t[0])) - 48, 0)] = 0
    for i in keep:
        if S[:, i].any():
            out += np.outer(_frac_shift(S[:, i], t_t[i] - t_o[i]) * d_o[i] / d_t[i], Yt[i])
    return out


EXTRA = {"lac_dir": lac_dir, "joint": joint}


# ---------------------------------------------------------------------------
# Second batch (vendored code in srir_eval/vendor/, copied verbatim from branches)
# * pw_eq     : single-point plane-wave HOA translation + per-frequency energy
#               normalisation (M2), branch claude/project-thread-a7qd0x soundfield_baselines/.
#               Translation d = relative source-receiver displacement in the mic frame
#               (= receiver move for same-source pairs; for source changes it is NOT physical).
# * lac_tuned : LAC with ISM-tuned shoebox (branch claude/project-thread-xfveqf,
#               ism_tuning/results/tuned_geometry.json): walls x[-0.029,7.877]
#               y[-0.077,5.691] z[-0.010,3.087] m. System delay ~0.26 ms and the 90 deg mic
#               yaw are already handled by measured-onset alignment / to_mic.
# * gf20      : geometry-free extrapolation with 20 detected arrivals (branch
#               claude/geomfree-extrap, geomfree/gf_extrap.py). Only valid for same-source pairs.
ISM_ORIGIN = np.array([-0.028677862703258672, -0.07661113880160442, -0.01017020267702573])
ISM_L = np.array([7.905730162075701, 5.7677636845169395, 3.0975409050467846])


def lac_tuned(srir, fs, geom):
    g = dict(geom)
    for k in ("src_o", "lis_o", "src_t", "lis_t"):
        g[k] = geom[k] - ISM_ORIGIN
    g["room_dim"] = ISM_L
    return lac(srir, fs, g)


_TR = None


def pw_eq(srir, fs, geom, pad=1536):
    global _TR
    from .vendor import translate as tr
    if _TR is None:
        _TR = tr.Translator(N=int(np.sqrt(srir.shape[1])) - 1)
    d = (geom["lis_t"] - geom["src_t"]) - (geom["lis_o"] - geom["src_o"])
    x = np.concatenate([np.zeros((pad, srir.shape[1])), srir]).T
    y = _TR(x, geom["to_mic"](d), fs, method="pw_eq")
    return y.T[pad:]


def gf20(srir, fs, geom):
    from .vendor import gf_extrap as gf
    if not np.allclose(geom["src_o"], geom["src_t"]):
        return np.full_like(srir, np.nan)  # undefined for source changes
    y, _ = gf.extrapolate(srir, fs, geom["src_o"], geom["lis_o"], geom["lis_t"], "gf", K=20)
    return y


EXTRA.update({"lac_tuned": lac_tuned, "pw_eq": pw_eq, "gf20": gf20})


# ---------------------------------------------------------------------------
# Combined method: joint LS separation with residual carried along with each
# arrival (path_continuity/real_data.py joint(carry_resid=True)) + source-directivity
# FIR per arrival (lac_dir model) + low-frequency crossover: below fc the output is
# the unmodified original SRIR (zero-phase complementary split: lp = filtfilt, hp = x - lp).
from scipy.signal import butter, sosfiltfilt
from .sh import sh_rotation, rot_between


def joint_rd(srir, fs, geom, ord_imgsrc=2, lam=1e-2, carry_resid=True, directivity=True):
    T, Q = srir.shape; order = int(np.sqrt(Q)) - 1
    so, lo, st, lt, dim, to_mic = (geom[k] for k in ("src_o", "lis_o", "src_t", "lis_t", "room_dim", "to_mic"))
    img_o, fl = image_sources(lo, so, dim, ord_imgsrc, return_flip=True)
    img_t = image_sources(lt, st, dim, ord_imgsrc)
    pos_o = np.vstack([so, img_o]); pos_t = np.vstack([st, img_t]); fl = np.vstack([[1, 1, 1], fl])
    nr = np.r_[0, np.ones(len(pos_o) - 1)]
    d_o = np.linalg.norm(pos_o - lo, axis=1); d_t = np.linalg.norm(pos_t - lt, axis=1)
    a = np.abs(srir[:, 0]); shift = int(np.argmax(a >= 0.2 * a.max())) - d_o[0] / C * fs
    t_o = d_o / C * fs + shift; t_t = d_t / C * fs + shift
    v_o = to_mic(pos_o - lo); v_t = to_mic(pos_t - lt)
    Yo = real_sh(order, *cart2sph(v_o)); Yt = real_sh(order, *cart2sph(v_t))
    keep = np.where((t_o < T - 300) & (t_t < T - 300))[0]
    pre = np.where(nr == 0, 48, 10); dur = np.where(nr == 0, 192, 48)
    act = np.zeros((T, len(d_o)), bool)
    for i in keep:
        s = int(round(t_o[i])) - pre[i]; act[max(s, 0):s + dur[i], i] = True
    S = np.zeros((T, len(d_o)))
    rows = np.where(act.any(1))[0]
    for n in rows:
        idx = np.where(act[n])[0]; A = Yo[idx].T
        S[n, idx] = np.linalg.solve(A.T @ A + lam * np.eye(len(idx)), A.T @ srir[n])
    resid = srir - S @ Yo
    out = resid.copy()
    own = np.full(T, -1)
    if carry_resid:
        own[rows] = np.argmax(np.abs(S[rows]) * act[rows], 1)
        out[own >= 0] = 0
    out[:max(int(round(t_t[0])) - 48, 0)] = 0
    for i in keep:
        if not S[:, i].any():
            continue
        g = d_o[i] / d_t[i]; sh = t_t[i] - t_o[i]
        contrib = np.outer(_frac_shift(S[:, i], sh) * g, Yt[i])
        if carry_resid and (own == i).any():
            r = resid * (own == i)[:, None]
            M = sh_rotation(order, rot_between(v_o[i], v_t[i]))
            contrib += np.apply_along_axis(_frac_shift, 0, r @ M.T, sh) * g
        if directivity:
            e_o = (lo - pos_o[i]) * fl[i]; e_t = (lt - pos_t[i]) * fl[i]
            h = directivity_fir(e_o / np.linalg.norm(e_o), e_t / np.linalg.norm(e_t), fs)
            k = (len(h) - 1) // 2
            contrib = np.apply_along_axis(lambda x: np.convolve(x, h)[k:k + T], 0, contrib)
        out += contrib
    return out


_CACHE = {}


def _cached(method, srir, fs, geom):
    key = (method.__name__, srir.ctypes.data, tuple(geom["lis_t"]), tuple(geom["src_t"]))
    if key not in _CACHE:
        if len(_CACHE) > 8:
            _CACHE.clear()
        _CACHE[key] = method(srir, fs, geom)
    return _CACHE[key]


def ds_only(srir, fs, geom):
    """Move only the direct sound (joint separation with no image sources, + directivity)."""
    return joint_rd(srir, fs, geom, ord_imgsrc=0)


def lowsplit(method, fc, low=None):
    """Below fc: `low` method (default: unmodified original); above fc: `method`."""
    def f(srir, fs, geom):
        y = _cached(method, srir, fs, geom)
        yl = srir if low is None else _cached(low, srir, fs, geom)
        sos = butter(4, fc, "low", fs=fs, output="sos")
        return sosfiltfilt(sos, yl, axis=0) + (y - sosfiltfilt(sos, y, axis=0))
    return f


EXTRA.update({"joint_rd": joint_rd,
              "joint_rd_x125": lowsplit(joint_rd, 125), "joint_rd_x250": lowsplit(joint_rd, 250),
              "lac_dir_x125": lowsplit(lac_dir, 125), "lac_dir_x250": lowsplit(lac_dir, 250),
              "joint_rd_xds500": lowsplit(joint_rd, 500, ds_only),
              "lac_dir_xds500": lowsplit(lac_dir, 500, ds_only)})
