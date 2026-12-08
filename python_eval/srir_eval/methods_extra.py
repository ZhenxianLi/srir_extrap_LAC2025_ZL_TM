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
