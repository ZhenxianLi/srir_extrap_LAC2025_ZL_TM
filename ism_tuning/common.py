"""Shared helpers: SOFA loading, real SN3D/ACN SH, PWD DOA, shoebox ISM."""
import numpy as np, h5py
from scipy.special import lpmv, factorial

ORDER = 4
FS = 48000

def load_sofa(path):
    f = h5py.File(path, 'r')
    ir = np.array(f['Data.IR'])            # (21, 25, N)
    src = np.array(f['SourcePosition']); rec = np.array(f['ListenerPosition'])
    return ir, src, rec

def sh_real_sn3d(order, az, el):
    """Real SH, ACN ordering, SN3D, no Condon-Shortley. az/el in rad, shape (P,) -> (P,(N+1)^2)"""
    az = np.atleast_1d(az); el = np.atleast_1d(el)
    Y = np.zeros((az.size, (order + 1) ** 2))
    x = np.sin(el)
    for n in range(order + 1):
        for m in range(-n, n + 1):
            am = abs(m)
            P = lpmv(am, n, x) * (-1) ** am          # remove CS phase
            N = np.sqrt((2 - (m == 0)) * factorial(n - am) / factorial(n + am))
            Y[:, n * n + n + m] = N * P * (np.cos(am * az) if m >= 0 else np.sin(am * az))
    return Y

def fib_grid(n=2000):
    i = np.arange(n) + 0.5
    el = np.arcsin(1 - 2 * i / n)
    az = np.mod(np.pi * (1 + 5 ** 0.5) * i, 2 * np.pi)
    az[az > np.pi] -= 2 * np.pi
    return az, el

_GAZ, _GEL = fib_grid(2000)
_GY = sh_real_sn3d(ORDER, _GAZ, _GEL)
# N3D-ish weighting for a maxDI (hypercardioid) steering beam on SN3D input
_W = np.concatenate([[2 * n + 1] * (2 * n + 1) for n in range(ORDER + 1)])

def pwd_doa(seg):
    """seg: (T, 25) SN3D segment -> (az, el, peak-to-mean ratio) of max steered power."""
    beams = seg @ (_GY * _W).T            # (T, G)
    P = np.sum(beams ** 2, axis=0)
    k = np.argmax(P)
    return _GAZ[k], _GEL[k], P[k] / P.mean()

def unitvec(az, el):
    return np.stack([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)], -1)

def angle_between(az1, el1, az2, el2):
    d = np.clip(np.sum(unitvec(az1, el1) * unitvec(az2, el2), -1), -1, 1)
    return np.degrees(np.arccos(d))

def image_sources(src, L, max_order=2):
    """Shoebox [0,L]: returns list of (pos(3,), order, label)."""
    out = []
    R = max_order
    for nx in range(-R, R + 1):
        for ny in range(-R, R + 1):
            for nz in range(-R, R + 1):
                for px in (0, 1):
                    for py in (0, 1):
                        for pz in (0, 1):
                            o = abs(2 * nx - px) + abs(2 * ny - py) + abs(2 * nz - pz)
                            if o > max_order: continue
                            p = np.array([(1 - 2 * px) * src[0] + 2 * nx * L[0],
                                          (1 - 2 * py) * src[1] + 2 * ny * L[1],
                                          (1 - 2 * pz) * src[2] + 2 * nz * L[2]])
                            out.append((p, o, (nx, ny, nz, px, py, pz)))
    return out

def predict(src, rec, L, c, t0, yaw, max_order=2):
    """Predicted arrivals: arrays time[s], az, el (mic frame), order, labels."""
    ims = image_sources(src, L, max_order)
    P = np.array([p for p, _, _ in ims]); o = np.array([q for _, q, _ in ims])
    d = P - rec
    r = np.linalg.norm(d, axis=1)
    az = np.arctan2(d[:, 1], d[:, 0]) - yaw
    az = np.angle(np.exp(1j * az))
    el = np.arcsin(d[:, 2] / r)
    idx = np.argsort(r)
    return r[idx] / c + t0, az[idx], el[idx], o[idx], [ims[i][2] for i in idx], r[idx]
