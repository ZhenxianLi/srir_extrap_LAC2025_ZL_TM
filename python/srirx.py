"""Python port of the LAC-25 SRIR extrapolation pipeline + beamforming variants.

Faithful port of FinalCode/srir_extrap_imgSrc_subspace_LAC.m (2026-beamforming
branch), srirSubspaceDecomp.m and utils/beam_filter.m, plus corrected variants
used to diagnose why the branch did not reproduce Tom McKenzie's reported
beamforming-refined results.

All SRIRs are (samples x channels), ACN order. The Arni 6DoF data is SN3D.
"""
import glob
import os
from math import factorial

import numpy as np
import netCDF4
import soundfile as sf
from scipy.signal import firwin, fftconvolve
from scipy.special import lpmv
from scipy.signal.windows import chebwin

C_SOUND = 343.0
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------
def load_sofa(path, n_samp=48000):
    d = netCDF4.Dataset(path)
    ir = np.array(d['Data.IR'][:, :, :n_samp], dtype=np.float64)  # M x C x Ns
    fs = float(d['Data.SamplingRate'][0])
    src = np.array(d['SourcePosition'][:])
    lst = np.array(d['ListenerPosition'][:])
    d.close()
    return np.transpose(ir, (0, 2, 1)), fs, src, lst  # M x Ns x C


def flat_idx(src, rec):  # 1-based like MATLAB: rec*3-3+src -> 0-based
    return rec * 3 - 3 + src - 1


# --------------------------------------------------------------------------
# spherical harmonics
# --------------------------------------------------------------------------
def real_sh(order, az, el, norm='n3d'):
    """Real SH, ACN order. az/el in radians (arrays). Returns (len, (N+1)^2)."""
    az = np.atleast_1d(az).astype(float)
    el = np.atleast_1d(el).astype(float)
    x = np.sin(el)  # cos(colatitude)
    Y = np.zeros((az.size, (order + 1) ** 2))
    for n in range(order + 1):
        for m in range(-n, n + 1):
            am = abs(m)
            P = lpmv(am, n, x) * (-1) ** am  # remove Condon-Shortley phase
            K = np.sqrt((2 * n + 1) / (4 * np.pi) * factorial(n - am) / factorial(n + am))
            if norm == 'sn3d':
                K = K / np.sqrt(2 * n + 1)
            if m > 0:
                v = np.sqrt(2) * K * P * np.cos(m * az)
            elif m < 0:
                v = np.sqrt(2) * K * P * np.sin(am * az)
            else:
                v = K * P
            Y[:, n * (n + 1) + m] = v
    return Y


def real_sh_branch_bug(order, az, el):
    """Exact port of local_getRealSH_N3D in beam_filter.m / steerAmbiSOFA.m.

    MATLAB legendre(n,x,'sch') already includes sqrt(2 (n-m)!/(n+m)!) for m>0;
    the code multiplies by K (which contains sqrt((n-m)!/(n+m)!)) and sqrt(2)
    again, so every m != 0 term is scaled by an extra sqrt(2 (n-m)!/(n+m)!).
    """
    x = np.sin(el)
    Y = np.zeros((order + 1) ** 2)
    for n in range(order + 1):
        for m in range(-n, n + 1):
            am = abs(m)
            P = lpmv(am, n, x) * (-1) ** am
            if am > 0:
                P = P * np.sqrt(2 * factorial(n - am) / factorial(n + am))  # 'sch'
            K = np.sqrt((2 * n + 1) / (4 * np.pi) * factorial(n - am) / factorial(n + am))
            if m > 0:
                Y[n * (n + 1) + m] = np.sqrt(2) * K * P
            elif m < 0:
                Y[n * (n + 1) + m] = np.sqrt(2) * K * P
            else:
                Y[n * (n + 1) + m] = K * P
    return Y


def steer_vec_branch(order, az, el):
    """Branch steering vector (with double normalisation bug), unit norm."""
    Yabs = real_sh_branch_bug(order, az, el)
    # apply azimuth terms
    out = np.zeros_like(Yabs)
    for n in range(order + 1):
        for m in range(-n, n + 1):
            i = n * (n + 1) + m
            if m > 0:
                out[i] = Yabs[i] * np.cos(m * az)
            elif m < 0:
                out[i] = Yabs[i] * np.sin(-m * az)
            else:
                out[i] = Yabs[i]
    return out / np.linalg.norm(out)


def order_vec(order):
    return np.concatenate([[n] * (2 * n + 1) for n in range(order + 1)])


# rotation ----------------------------------------------------------------
def _fib_grid(n=2000):
    i = np.arange(n) + 0.5
    el = np.arcsin(1 - 2 * i / n)
    az = np.mod(np.pi * (1 + 5 ** 0.5) * i, 2 * np.pi)
    return az, el


_GRID = _fib_grid()


def sh_rot_matrix(R, order, norm='sn3d'):
    """M such that a plane wave encoded at u maps to one encoded at R u.

    hoasig_rot = hoasig @ M.T (rows are samples)."""
    az, el = _GRID
    u = np.stack([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)], 1)
    v = u @ R.T
    Yu = real_sh(order, az, el, norm)
    Yv = real_sh(order, np.arctan2(v[:, 1], v[:, 0]), np.arcsin(np.clip(v[:, 2], -1, 1)), norm)
    M, *_ = np.linalg.lstsq(Yu, Yv, rcond=None)  # Yu @ M = Yv  -> M is (C x C)
    return M.T


def rot_politis(yaw, pitch, roll):
    """Exact port of euler2rotationMatrix(-yaw,-pitch,roll,'zyx') (degrees)."""
    a, b, g = np.deg2rad([-yaw, -pitch, roll])
    Rx = lambda t: np.array([[1, 0, 0], [0, np.cos(t), np.sin(t)], [0, -np.sin(t), np.cos(t)]])
    Ry = lambda t: np.array([[np.cos(t), 0, -np.sin(t)], [0, 1, 0], [np.sin(t), 0, np.cos(t)]])
    Rz = lambda t: np.array([[np.cos(t), np.sin(t), 0], [-np.sin(t), np.cos(t), 0], [0, 0, 1]])
    return Rx(g) @ Ry(b) @ Rz(a)


def rotate_hoa_politis(sig, yaw, pitch, roll=0.0):
    order = int(round(np.sqrt(sig.shape[1]))) - 1
    return sig @ sh_rot_matrix(rot_politis(yaw, pitch, roll), order).T


def unit(azel_deg):
    az, el = np.deg2rad(azel_deg[0]), np.deg2rad(azel_deg[1])
    return np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])


def rot_between(a, b):
    """Minimal rotation taking unit vector a to b (Rodrigues)."""
    v = np.cross(a, b)
    s = np.linalg.norm(v)
    c = float(np.dot(a, b))
    if s < 1e-12:
        if c > 0:
            return np.eye(3)
        p = np.array([1, 0, 0]) if abs(a[0]) < 0.9 else np.array([0, 1, 0])
        k = np.cross(a, p); k /= np.linalg.norm(k)
        return 2 * np.outer(k, k) - np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * ((1 - c) / s ** 2)


def rotate_hoa_between(sig, dir_from, dir_to):
    order = int(round(np.sqrt(sig.shape[1]))) - 1
    return sig @ sh_rot_matrix(rot_between(unit(dir_from), unit(dir_to)), order).T


def angdiff_deg(x, y):
    d = np.deg2rad(np.asarray(y) - np.asarray(x))
    return np.rad2deg(np.mod(d + np.pi, 2 * np.pi) - np.pi)


# --------------------------------------------------------------------------
# signal helpers
# --------------------------------------------------------------------------
def crossover_hi(fc, fs, order=128, ripple=50):
    """fir1(128, fc, 'high', chebwin(129,50), 'noscale')."""
    return firwin(order + 1, fc / (fs / 2), window=('chebwin', ripple), pass_zero=False, scale=False)


def find_direct_sound(ir, fs):
    h = crossover_hi(5000, fs)
    y = np.convolve(ir, h)[:len(ir)]
    y = np.roll(y, -(len(h) // 2))
    return int(np.argmax(np.abs(y))) + 1  # MATLAB 1-based index


def doa_iv(seg):
    d = seg[:, [0]] * seg[:, [3, 1, 2]]
    nz = np.any(d != 0, axis=1)
    v = d[nz].mean(0) if nz.any() else d.mean(0)
    v = v / (np.linalg.norm(v) + 1e-30)
    return np.rad2deg([np.arctan2(v[1], v[0]), np.arctan2(v[2], np.hypot(v[0], v[1]))])


# --------------------------------------------------------------------------
# subspace decomposition (Deppisch et al.), port of srirSubspaceDecomp.m
# --------------------------------------------------------------------------
def subspace_decomp(srir, fs, blockLen=32, kappa=2.5, nAvg=32, resMs=20, limMs=100):
    hop = blockLen // 8
    Ns, C = srir.shape
    nValid = hop
    nRes = int(resMs / 1000 * fs)
    limSmp = limMs / 1000 * fs
    win = 0.5 - 0.5 * np.cos(2 * np.pi * np.arange(blockLen) / (blockLen - 1))
    ov = blockLen - hop
    pad = np.vstack([np.zeros((ov // 2, C)), srir])
    nBlocks = int(np.ceil((pad.shape[0] - ov) / hop))
    need = (nBlocks - 1) * hop + blockLen
    if pad.shape[0] < need:
        pad = np.vstack([pad, np.zeros((need - pad.shape[0], C))])
    nNoise = int(round((nRes - blockLen) / nValid + 1))
    off = ov // 2
    noise = np.zeros((nRes, C))
    dirS = np.zeros_like(srir)
    resS = srir.copy()
    nS = min(C, blockLen)
    numComp = np.zeros(nBlocks + 2, int)
    buf = np.zeros(nAvg)
    avg = np.zeros(nBlocks + 2)
    sd = np.zeros(nBlocks + 2)
    for ii in range(nBlocks, 0, -1):  # 1-based
        bs = (ii - 1) * hop  # 0-based start
        X = pad[bs:bs + blockLen] * win[:, None]
        gsum = None
        if ii <= nBlocks - nNoise:
            Rn = noise.T @ noise + 1e-12 * np.eye(C) * (np.trace(noise.T @ noise) / C + 1e-30)
            L = np.linalg.cholesky(Rn)
            Aw = np.linalg.solve(L, X.T).T  # X L^{-T}
            U, s, Vt = np.linalg.svd(Aw, full_matrices=False)
            g = np.sort(s ** 2)  # increasing
            gsum = g.sum()
            if bs + 1 <= limSmp:
                if gsum > avg[ii + 1] + kappa * sd[ii + 1]:
                    nNoiseSub = np.sum(np.cumsum(g) * nS / np.arange(1, nS + 1) < avg[ii + 1])
                    numComp[ii] = nS - nNoiseSub
                else:
                    numComp[ii] = 0
                k = numComp[ii]
                seg = slice(off, off + nValid)
                if k > 0:
                    Dw = (U[seg, :k] * s[:k]) @ Vt[:k]
                    D = Dw @ L.T
                else:
                    D = np.zeros((nValid, C))
                o0 = bs  # blockStartSmpIdx-1 in original (unpadded) coords
                e0 = min(o0 + nValid, Ns)
                if e0 > o0:
                    dirS[o0:e0] = D[:e0 - o0]
                    resS[o0:e0] = (pad[bs + off:bs + off + nValid] - D)[:e0 - o0]
        if numComp[ii] == 0:
            noise = np.roll(noise, nValid, axis=0)
            noise[:nValid] = pad[bs + off:bs + off + nValid]
        if ii <= nBlocks - nNoise:
            if numComp[ii] == 0:
                buf = np.roll(buf, 1); buf[0] = gsum
                avg[ii] = buf.mean(); sd[ii] = buf.std(ddof=1)
            else:
                avg[ii] = avg[ii + 1]; sd[ii] = sd[ii + 1]
    return dirS, resS


# --------------------------------------------------------------------------
# image sources (port of imgsrc_calculate, order 2 branch)
# --------------------------------------------------------------------------
def imgsrc(rec, src, dim, fs, order=2):
    Lx, Ly, Lz = dim
    x, y, z = src
    xyz_src = np.array([[-x, -y, -z], [-x, -y, z], [-x, y, -z], [-x, y, z],
                        [x, -y, -z], [x, -y, z], [x, y, -z], [x, y, z]]).T
    nv = range(-(order - 1), order)
    lim = np.array([min(nv) * 2 * Lx, min(nv) * 2 * Ly, min(nv) * 2 * Lz])
    tot = []
    for n in nv:
        for l in nv:
            for m in nv:
                cs = np.array([[n * 2 * Lx], [l * 2 * Ly], [m * 2 * Lz]]) - xyz_src
                keep = ~np.any(cs < lim[:, None], axis=0)
                tot.append(cs[:, keep])
    cs = np.hstack(tot)
    dvec = cs - np.asarray(rec)[:, None]
    dist = np.linalg.norm(dvec, axis=0)
    delay = np.round(fs / C_SOUND * dist)
    az = np.arctan2(dvec[1], dvec[0])
    el = np.arctan(dvec[2] / (np.hypot(dvec[0], dvec[1]) + 1e-16))
    dvd = np.asarray(src) - np.asarray(rec)
    distDS = np.linalg.norm(dvd)
    dirDS = np.rad2deg([np.arctan2(dvd[1], dvd[0]), np.arctan(dvd[2] / (np.hypot(dvd[0], dvd[1]) + 1e-16))])
    imgsrc.last_coords = cs
    return dist, delay, np.rad2deg(np.vstack([az, el])), distDS, np.round(fs / C_SOUND * distDS), dirDS


# ---- source directivity (model from branch claude/project-thread-sw205g) ----
DIR_F = np.array([20, 100, 200, 400, 800, 1600, 3200, 6400, 12800, 24000])
DIR_A = np.array([0, -1, -3, -7, -10, -12, -14, -16, -20, -22])
SOURCE_VIEW = np.array([0.0, -1.0, 0.0])


def emission_vecs(coords, src, rec, dim):
    out = []
    for p in coords.T:
        flip = np.ones(3)
        for d in range(3):
            k = (p[d] - src[d]) / (2 * dim[d])
            if abs(k - round(k)) > 1e-6:
                flip[d] = -1
        v = (np.asarray(rec) - p) * flip
        out.append(v / np.linalg.norm(v))
    return np.array(out)


def dir_fir(th_o, th_t, fs, A, Ff, ntaps=255, clamp=20):
    from scipy.signal import firwin2
    f = np.linspace(0, fs / 2, 257)
    a = lambda th: np.interp(np.log(np.maximum(f, 1)), np.log(Ff), A) * ((1 - np.cos(th)) / 2)
    g = np.clip(a(th_t) - a(th_o), -clamp, clamp)
    return firwin2(ntaps, f, 10 ** (g / 20), fs=fs)


def emis_angle(e):
    return float(np.arccos(np.clip(np.dot(e, SOURCE_VIEW), -1, 1)))


# --------------------------------------------------------------------------
# extraction window
# --------------------------------------------------------------------------
def arrival_window(fs, dur_ms, C):
    n = int(round(dur_ms / 1000 * fs))
    w = np.ones(n)
    w[:5] = np.linspace(0, 1, 5)
    w[-10:] = np.linspace(1, 0, 10)
    return w


def arrival_remove(s_in, fs, t0, dur_ms):
    """t0 = time_arrival_samp (MATLAB); window covers t0+1..t0+n (1-based)."""
    w = arrival_window(fs, dur_ms, s_in.shape[1])
    n = len(w)
    out = s_in.copy()
    arr = s_in[t0:t0 + n] * w[:, None]
    out[t0:t0 + n] *= (1 - w[:, None])
    return arr, out


# --------------------------------------------------------------------------
# beam filters
# --------------------------------------------------------------------------
def beam_component(chunk, az, el, sigma, variant):
    """Return the 'beam' (plane-wave re-encoded) part of a chunk."""
    order = int(round(np.sqrt(chunk.shape[1]))) - 1
    nvec = order_vec(order)
    if variant == 'branch':  # exact branch behaviour (double-normalised SH)
        Y = steer_vec_branch(order, np.deg2rad(az), np.deg2rad(el))
        Yw = Y * np.exp(-nvec / sigma)
        Yw /= np.linalg.norm(Yw)
        return np.outer(chunk @ Yw, Yw)
    # correct SH for SN3D data: decode with N3D-domain projection
    # beam s(t) = sum_n w_n * sum_m Y_nm(u) a_nm(N3D)  ; re-encode to SN3D
    y_sn3d = real_sh(order, np.deg2rad(az), np.deg2rad(el), 'sn3d')[0]
    if variant == 'fixsh':  # correct SH, keep branch's unit-norm projector form
        Y = real_sh(order, np.deg2rad(az), np.deg2rad(el), 'n3d')[0]
        Yw = Y * np.exp(-nvec / sigma)
        Yw /= np.linalg.norm(Yw)
        return np.outer(chunk @ Yw, Yw)
    if variant in ('maxre', 'pwd'):  # axisymmetric beam, unity gain at look dir, re-encoded as plane wave
        from scipy.special import eval_legendre
        if variant == 'maxre':
            r = float(np.max(np.real(np.polynomial.legendre.legroots([0] * (order + 1) + [1]))))
            g = np.array([eval_legendre(n, r) for n in range(order + 1)])[nvec]
        else:
            g = np.ones(len(nvec))
        y_n3d = real_sh(order, np.deg2rad(az), np.deg2rad(el), 'n3d')[0]
        dvec = g * y_n3d * np.sqrt(2 * nvec + 1)  # acts directly on SN3D coefficients
        dvec = dvec / np.dot(dvec, y_sn3d)  # unity gain for a plane wave from (az, el)
        s = chunk @ dvec
        return np.outer(s, y_sn3d)
    raise ValueError(variant)


# --------------------------------------------------------------------------
# full extrapolation
# --------------------------------------------------------------------------
DIM_ROOM = (7.87, 5.75, 2.91)


def prepare_orig(srir, fs, src, rec):
    """Per-original-measurement cache: DS detection + subspace decomposition."""
    dDS = find_direct_sound(srir[:, 0], fs)
    s0 = int(dDS - 0.001 * fs)
    seg = srir[s0 - 1:s0 - 1 + int(0.004 * fs) + 1]
    dirDS = doa_iv(seg)
    dirS, resS = subspace_decomp(srir, fs)
    return dict(dDS=dDS, dirDS=dirDS, dir=dirS, res=resS)


def extrapolate(srir, prep, fs, pos_o, pos_t, method='lac', beta=0.8, sigma=1.2,
                bf_variant='branch', rot='politis', dim=DIM_ROOM, bf_ds=True, fixed_align=None):
    """method: 'lac' | 'bf_branch' (window removed, (1-b)X + bXbeam moved)
               | 'bf_sub' (only beta*beam moved; rest left in place)."""
    src_o, rec_o = pos_o
    src_t, rec_t = pos_t
    dO, tO, dirO, dDSo, tDSo, dirDSo = imgsrc(rec_o, src_o, dim, fs)
    dT, tT, dirT, dDSt, tDSt, dirDSt = imgsrc(rec_t, src_t, dim, fs)
    idx = np.argsort(np.mean([dO, dT], 0), kind='stable')[1:]
    dO, tO, dirO = dO[idx], tO[idx], dirO[:, idx]
    dT, tT, dirT = dT[idx], tT[idx], dirT[:, idx]
    dirDSo = dirDSo.copy(); dirDSt = dirDSt.copy()
    dd = angdiff_deg(prep['dirDS'], dirDSo)
    if fixed_align is not None:  # use the known array orientation instead of the data-driven DS DoA
        dd = np.array([fixed_align, 0.0])
    if abs(dd[0]) > 30:
        r = 30 * np.round(dd / 30)
        dirDSo -= r; dirDSt -= r; dirO = dirO - r[:, None]; dirT = dirT - r[:, None]
    ddel = prep['dDS'] - tDSo
    if abs(ddel) > 0.1 / 1000 * fs:
        k = round(ddel)
        tDSo += k; tO = tO + k; tDSt += k; tT = tT + k
    gO = dO / dT
    gDS = dDSo / dDSt
    cur = prep['dir'].copy()
    resid = prep['res'].copy()
    Ns = cur.shape[0]

    def rotate(x, a, b):
        if rot == 'politis':
            dr = angdiff_deg(a, b)
            return rotate_hoa_politis(x, dr[0], dr[1], 0)
        return rotate_hoa_between(x, a, b)

    def process(t_from, t_to, dur, a_from, a_to, gain):
        nonlocal cur
        t_from, t_to = int(t_from), int(t_to)
        if t_from < 0 or t_to < 0:
            return
        w = arrival_window(fs, dur, cur.shape[1]); n = len(w)
        if t_from + n > Ns or t_to + n > Ns:
            return
        chunk = cur[t_from:t_from + n] * w[:, None]
        if method == 'lac':
            moved = chunk
            cur[t_from:t_from + n] *= (1 - w[:, None])
        elif method == 'bf_branch':
            beam = beam_component(chunk, a_from[0], a_from[1], sigma, bf_variant)
            moved = (1 - beta) * chunk + beta * beam
            cur[t_from:t_from + n] *= (1 - w[:, None])
        elif method == 'bf_sub':
            beam = beam_component(chunk, a_from[0], a_from[1], sigma, bf_variant)
            moved = beta * beam
            cur[t_from:t_from + n] -= moved
        else:
            raise ValueError(method)
        cur[t_to:t_to + n] += rotate(moved, a_from, a_to) * gain
        return n

    for i in range(len(tO)):
        process(tO[i] - 10, tT[i] - 10, 1, dirO[:, i], dirT[:, i], gO[i])
    # direct sound
    n = int(round(0.004 * fs))
    t_from, t_to = int(tDSo - 50), int(tDSt - 50)
    w = arrival_window(fs, 4, cur.shape[1])
    chunk = cur[t_from:t_from + n] * w[:, None]
    if method == 'lac' or not bf_ds:
        moved = chunk; cur[t_from:t_from + n] *= (1 - w[:, None])
    elif method == 'bf_branch':
        beam = beam_component(chunk, dirDSo[0], dirDSo[1], sigma, bf_variant)
        moved = (1 - beta) * chunk + beta * beam; cur[t_from:t_from + n] *= (1 - w[:, None])
    else:
        beam = beam_component(chunk, dirDSo[0], dirDSo[1], sigma, bf_variant)
        moved = beta * beam; cur[t_from:t_from + n] -= moved
    rmoved = rotate(moved, dirDSo, dirDSt)
    cur[:t_to + 1] = 0
    resid[:t_to + 1] = 0
    cur[t_to:t_to + n] += rmoved * gDS
    return cur + resid


# --------------------------------------------------------------------------
# metrics
# --------------------------------------------------------------------------
_BIN = {}


def binaural_filters(fs, order=4, nfft=2 ** 16):
    key = (fs, order, nfft)
    if key in _BIN:
        return _BIN[key]
    files = sorted(glob.glob(os.path.join(REPO, 'external', 'binaural_ambisonic_preprocessing', 'hrirs', '*_DFC.wav')))
    az, el, H = [], [], []
    for f in files:
        b = os.path.basename(f).split('_')
        az.append(float(b[1])); el.append(float(b[3]))
        h, fsh = sf.read(f)
        H.append(h)
    H = np.stack(H)  # L x n x 2
    Y = real_sh(order, np.deg2rad(az), np.deg2rad(el), 'sn3d')  # L x C
    D = np.linalg.pinv(Y)  # C x L ; spk_sig = a @ D
    Hf = np.fft.rfft(H, nfft, axis=1)  # L x F x 2
    F = np.einsum('cl,lfe->cfe', D, Hf)  # C x F x 2
    _BIN[key] = F
    return F


def binaural(srir, fs, nfft=2 ** 16):
    F = binaural_filters(fs, nfft=nfft)
    S = np.fft.rfft(srir, nfft, axis=0)  # F x C
    return np.einsum('fc,cfe->fe', S, F)  # F x 2 spectra


def erb_band_db(spec, fs, nfft, fmin=50, fmax=16000):
    f = np.arange(spec.shape[0]) * fs / nfft
    erbn = lambda x: 21.4 * np.log10(1 + 0.00437 * x)
    e = np.arange(erbn(fmin), erbn(fmax), 1.0)
    fc = (10 ** (e / 21.4) - 1) / 0.00437
    out = []
    P = np.abs(spec) ** 2
    for c in fc:
        bw = 24.7 * (4.37 * c / 1000 + 1)
        sel = (f >= c - bw / 2) & (f < c + bw / 2)
        out.append(10 * np.log10(P[sel].mean(0) + 1e-30))
    return fc, np.array(out)


def colouration(srir, tar, fs, nfft=2 ** 16):
    """ERB-band binaural spectral difference (dB), mean over bands & ears.
    Proxy for PBC (mckenzie2025 not publicly available)."""
    _, A = erb_band_db(binaural(srir, fs, nfft), fs, nfft)
    _, B = erb_band_db(binaural(tar, fs, nfft), fs, nfft)
    return float(np.mean(np.abs(A - B)))


_PWD = {}


def pwd_map(srir, fs, dur=0.3, fhp=3000, deg=4):
    order = int(round(np.sqrt(srir.shape[1]))) - 1
    key = (order, deg)
    if key not in _PWD:
        az = np.deg2rad(np.arange(0, 360, deg))
        el = np.deg2rad(np.arange(-90 + deg / 2, 90, deg))
        A, E = np.meshgrid(az, el)
        Yg = real_sh(order, A.ravel(), E.ravel(), 'n3d')
        wts = np.cos(E.ravel())
        _PWD[key] = (Yg, A.ravel(), E.ravel(), wts)
    Yg, A, E, wts = _PWD[key]
    h = crossover_hi(fhp, fs)
    x = fftconvolve(srir[:int(dur * fs)], h[:, None], axes=0)[:int(dur * fs)]
    x = x * np.sqrt(2 * order_vec(order) + 1)  # SN3D -> N3D
    Cv = x.T @ x + np.eye(x.shape[1]) / (4 * np.pi)
    st = 4 * np.pi / (order + 1) ** 2 * Yg
    P = np.einsum('gc,cd,gd->g', st, Cv, st)
    return P, A, E, wts


def localisation(srir, tar, fs):
    """Two spatial errors vs target:
    - pwd_l1: L1 distance of area-weighted, normalised PWD maps (0..2)
    - ds_err: great-circle error (deg) of the direct-sound DoA (first 2.5 ms after onset)"""
    P1, A, E, w = pwd_map(srir, fs)
    P2, *_ = pwd_map(tar, fs)
    p1 = P1 * w / np.sum(P1 * w)
    p2 = P2 * w / np.sum(P2 * w)
    return float(np.sum(np.abs(p1 - p2)))


def ds_doa(srir, fs):
    t = find_direct_sound(srir[:, 0], fs) - 1
    return doa_iv(srir[max(t - 24, 0):t + 96])


def great_circle(a, b):
    return float(np.rad2deg(np.arccos(np.clip(np.dot(unit(a), unit(b)), -1, 1))))


def rms_db_diff(srir, tar):
    r = lambda x: 20 * np.log10(np.sqrt(np.mean(x[:, 0] ** 2)))
    return float(abs(r(srir) - r(tar)))


def extrapolate_tomstyle(srir, prep, fs, pos_o, pos_t, beam='pwd', rot='between', win_ms=3.0,
                         pre_ms=0.75, dim=DIM_ROOM, use_subspace=False, fixed_align=None, directivity=None):
    """Variant following the description of Tom McKenzie's extrapolate_srir (May 2026):
    - no subspace split: residual = original with every arrival window carved out
      (only the beam part is carved out for reflections; the rest stays in place)
    - single sharp beam (all order weights = 1, unity gain), re-encoded as a plane wave
    - direct sound: whole window moved, no beam
    - pure 1/r gain, 3 ms windows opened 0.75 ms early, 5/10-sample fades
    - DS alignment: ToA shift if > 0.1 ms, DoA counter-rotation in 45 deg steps
    Source directivity filters (8331A fit, high-shelf on 1st-order reflections)
    are NOT implemented here.
    """
    src_o, rec_o = pos_o
    src_t, rec_t = pos_t
    dO, tO, dirO, dDSo, tDSo, dirDSo = imgsrc(rec_o, src_o, dim, fs)
    eO = emission_vecs(imgsrc.last_coords, src_o, rec_o, dim)
    dT, tT, dirT, dDSt, tDSt, dirDSt = imgsrc(rec_t, src_t, dim, fs)
    eT = emission_vecs(imgsrc.last_coords, src_t, rec_t, dim)
    idx = np.argsort(np.mean([dO, dT], 0), kind='stable')[1:]
    dO, tO, dirO = dO[idx], tO[idx], dirO[:, idx]
    dT, tT, dirT = dT[idx], tT[idx], dirT[:, idx]
    eO, eT = eO[idx], eT[idx]
    eDSo = (np.asarray(rec_o) - src_o) / dDSo
    eDSt = (np.asarray(rec_t) - src_t) / dDSt

    def dfilt(x, e_o, e_t):
        if directivity is None:
            return x, 0
        h = dir_fir(emis_angle(e_o), emis_angle(e_t), fs, *directivity)
        return fftconvolve(x, h[:, None], axes=0), (len(h) - 1) // 2

    def add(buf, start, seg):
        s0 = max(start, 0); e0 = min(start + len(seg), buf.shape[0])
        if e0 > s0:
            buf[s0:e0] += seg[s0 - start:e0 - start]
    dd = angdiff_deg(prep['dirDS'], dirDSo)
    if fixed_align is not None:
        dd = np.array([fixed_align, 0.0])
    if abs(dd[0]) > 45:
        r = 45 * np.round(dd / 45)
        dirDSo = dirDSo - r; dirDSt = dirDSt - r; dirO = dirO - r[:, None]; dirT = dirT - r[:, None]
    ddel = prep['dDS'] - tDSo
    if abs(ddel) > 0.1 / 1000 * fs:
        k = round(ddel)
        tDSo += k; tO = tO + k; tDSt += k; tT = tT + k
    base = srir.copy() if not use_subspace else prep['dir'].copy()
    resid_extra = np.zeros_like(srir) if not use_subspace else prep['res'].copy()
    Ns, C = srir.shape
    pre = int(round(pre_ms / 1000 * fs))
    w = arrival_window(fs, win_ms, C); n = len(w)
    out_early = np.zeros_like(srir)
    rotf = (lambda x, a, b: rotate_hoa_between(x, a, b)) if rot == 'between' else \
           (lambda x, a, b: rotate_hoa_politis(x, *angdiff_deg(a, b), 0))
    # direct sound: whole window
    a = int(tDSo) - pre; b = int(tDSt) - pre
    chunk = base[a:a + n] * w[:, None]
    base[a:a + n] -= chunk
    seg, dl = dfilt(rotf(chunk, dirDSo, dirDSt) * (dDSo / dDSt), eDSo, eDSt)
    add(out_early, b - dl, seg)
    for i in range(len(tO)):
        a = int(tO[i]) - pre; b = int(tT[i]) - pre
        if a < 0 or b < 0 or a + n > Ns or b + n > Ns:
            continue
        chunk = base[a:a + n] * w[:, None]
        bm = chunk if beam is None else beam_component(chunk, dirO[0, i], dirO[1, i], 1.0, beam)
        base[a:a + n] -= bm
        seg, dl = dfilt(rotf(bm, dirO[:, i], dirT[:, i]) * (dO[i] / dT[i]), eO[i], eT[i])
        add(out_early, b - dl, seg)
    y = base + resid_extra + out_early
    y[:max(int(tDSt) - pre, 0)] = 0
    return y
