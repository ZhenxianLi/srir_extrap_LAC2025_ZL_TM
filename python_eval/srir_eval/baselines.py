"""Baseline extrapolation methods with a common signature:

    method(srir_orig, fs, geom) -> srir_est        (T x Q)

geom is a dict with room-frame positions 'src_o','lis_o','src_t','lis_t', 'room_dim',
and a callable 'to_mic' mapping room-frame vectors into the SH frame.
Any new method (beamforming, Treble10 variants, ...) just needs this signature.
"""
import numpy as np
from .sh import sh_rotation, rot_between

C = 343.0


def no_extrap(srir, fs, geom):
    """Baseline 0: use the original SRIR unchanged at the target position."""
    return srir.copy()


def image_sources(lis, src, dim, order=2):
    """Shoebox image sources up to `order` reflections (excluding the direct path)."""
    out = []
    rng = range(-order, order + 1)
    for nx in rng:
        for ny in rng:
            for nz in rng:
                for px in (0, 1):
                    for py in (0, 1):
                        for pz in (0, 1):
                            refl = abs(2 * nx - px) + abs(2 * ny - py) + abs(2 * nz - pz)
                            if refl == 0 or refl > order:
                                continue
                            p = np.array([(1 - 2 * px) * src[0] + 2 * nx * dim[0],
                                          (1 - 2 * py) * src[1] + 2 * ny * dim[1],
                                          (1 - 2 * pz) * src[2] + 2 * nz * dim[2]])
                            out.append(p)
    return np.array(out)


def _window(n, ramp=(5, 10)):
    w = np.ones(n)
    w[:ramp[0]] = np.linspace(0, 1, ramp[0])
    w[-ramp[1]:] = np.linspace(1, 0, ramp[1])
    return w


def lac(srir, fs, geom, ord_imgsrc=2, pre=10, dur_ms=1.0, pre_ds=50, dur_ds_ms=4.0,
        align_time=True):
    """Python port of the LAC-25 method (srir_extrap_imgSrc_subspace_LAC.m) with
    flag_subspace_decomp = false: for each image source (sorted by mean distance),
    window out the arrival at its original delay, rotate it to the target direction,
    delay it to the target delay, scale by 1/r, re-insert; then the direct sound
    (4 ms window). Differences from MATLAB: minimal rotation between directions
    (instead of separate az/el rotations), mic-frame alignment via known ListenerView
    instead of 30-deg quantised DoA correction, subspace decomposition omitted."""
    T, Q = srir.shape
    order = int(np.sqrt(Q)) - 1
    to_mic = geom["to_mic"]
    so, lo, st, lt, dim = geom["src_o"], geom["lis_o"], geom["src_t"], geom["lis_t"], geom["room_dim"]
    img_o = image_sources(lo, so, dim, ord_imgsrc)  # same image set (source fixed per path)
    img_t = image_sources(lt, st, dim, ord_imgsrc)
    d_o = np.linalg.norm(img_o - lo, axis=1); d_t = np.linalg.norm(img_t - lt, axis=1)
    idx = np.argsort((d_o + d_t) / 2)
    dds_o, dds_t = np.linalg.norm(so - lo), np.linalg.norm(st - lt)
    shift = 0
    if align_time:  # align measured DS arrival with geometric DS delay
        a = np.abs(srir[:, 0]); t_meas = int(np.argmax(a >= 0.2 * a.max()))
        shift = t_meas - int(round(dds_o / C * fs))
    dly = lambda d: int(round(d / C * fs)) + shift

    out = srir.copy(); unalt = srir

    def move(out, t_o, t_t, v_o, v_t, gain, pre, dur_ms):
        n = int(dur_ms * fs / 1000); w = _window(n)[:, None]
        a = t_o - pre
        if a < 0 or a + n > T:
            return out
        arr = out[a:a + n] * w
        out[a:a + n] -= arr
        R = rot_between(to_mic(v_o), to_mic(v_t))
        arr = arr @ sh_rotation(order, R).T
        b = t_t - pre
        if b < 0 or b + n > T:
            return out
        out[b:b + n] += arr * gain
        return out

    for i in idx:
        out = move(out, dly(d_o[i]), dly(d_t[i]), img_o[i] - lo, img_t[i] - lt,
                   d_o[i] / d_t[i], pre, dur_ms)
    # direct sound (MATLAB also zeros everything before the new DS window)
    n_ds = int(dur_ds_ms * fs / 1000)
    a = dly(dds_o) - pre_ds; w = _window(n_ds)[:, None]
    arr = out[a:a + n_ds] * w; out[a:a + n_ds] -= arr
    R = rot_between(to_mic(so - lo), to_mic(st - lt))
    arr = arr @ sh_rotation(order, R).T
    b = dly(dds_t) - pre_ds
    out[:max(b + 1, 0)] = 0
    out[b:b + n_ds] += arr * dds_o / dds_t
    return out


METHODS = {"no_extrap": no_extrap, "lac": lac}
