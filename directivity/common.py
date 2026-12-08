"""Shared helpers for the source-directivity study (Python port of the LAC-25 core).
声源指向性研究的公共函数（LAC-25 核心流程的 Python 移植，简化版）。"""
import numpy as np, h5py
from scipy.special import lpmv, factorial
from scipy.signal import firwin2

FS = 48000
ROOM = np.array([7.87, 5.75, 2.91])  # same as LAC script / 与 LAC 脚本一致
C = 343.0

def load_arni(path):
    f = h5py.File(path, 'r')
    return dict(ir=f['Data.IR'], sp=f['SourcePosition'][:], lp=f['ListenerPosition'][:],
                sv=f['SourceView'][0], fs=float(f['Data.SamplingRate'][0]))

def real_sh(order, azi, ele):
    """ACN / SN3D real SH, no Condon-Shortley. azi, ele in rad (arrays). -> (len, (N+1)^2)"""
    azi = np.atleast_1d(azi); ele = np.atleast_1d(ele)
    out = np.zeros((azi.size, (order+1)**2))
    x = np.sin(ele)
    for n in range(order+1):
        for m in range(-n, n+1):
            am = abs(m)
            norm = np.sqrt((2 - (m == 0)) * factorial(n-am) / factorial(n+am))
            P = lpmv(am, n, x) * (-1)**am   # undo scipy's CS phase
            trig = np.cos(am*azi) if m >= 0 else np.sin(am*azi)
            out[:, n*n+n+m] = norm * P * trig
    return out

def fib_grid(n=400):
    i = np.arange(n) + 0.5
    ele = np.arcsin(1 - 2*i/n)
    azi = np.mod(np.pi*(1+5**0.5)*i, 2*np.pi)
    return azi, ele

def sph2vec(azi, ele):
    return np.stack([np.cos(ele)*np.cos(azi), np.cos(ele)*np.sin(azi), np.sin(ele)], -1)

def vec2sph(v):
    v = v/np.linalg.norm(v, axis=-1, keepdims=True)
    return np.arctan2(v[..., 1], v[..., 0]), np.arcsin(np.clip(v[..., 2], -1, 1))

_G = fib_grid(400)
_GV = sph2vec(*_G)
def rot_matrix_from_to(u, v):
    """Smallest rotation taking unit vector u to v."""
    u = u/np.linalg.norm(u); v = v/np.linalg.norm(v)
    w = np.cross(u, v); s = np.linalg.norm(w); c = np.dot(u, v)
    if s < 1e-9:
        if c > 0: return np.eye(3)
        a = np.cross(u, [1, 0, 0] if abs(u[0]) < .9 else [0, 1, 0]); a /= np.linalg.norm(a)
        return 2*np.outer(a, a) - np.eye(3)
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])/s
    return np.eye(3) + s*K + (1-c)*K@K

def sh_rotation(order, R):
    """SH-domain matrix T s.t. a_rot = T @ a for field f'(x) = f(R^T x)."""
    Y = real_sh(order, *_G)
    Yr = real_sh(order, *vec2sph(_GV @ R))   # rows: R^T x_g  (x_g @ R == (R^T x_g)^T)
    return np.linalg.pinv(Y) @ Yr

def image_sources(src, rec, order=2, room=ROOM):
    """Returns list of (img_pos, emission_unit_vec_at_real_source, order). Emission vector:
    direction the ray leaves the REAL source (mirror the img->rec vector back)."""
    out = []
    rng = range(-order, order+1)
    for nx in rng:
        for ny in rng:
            for nz in rng:
                if abs(nx)+abs(ny)+abs(nz) > order: continue
                pos = np.empty(3); flip = np.ones(3)
                for d, n in enumerate((nx, ny, nz)):
                    if n % 2 == 0: pos[d] = n*room[d] + src[d]
                    else: pos[d] = (n+1)*room[d] - src[d]; flip[d] = -1  # odd: mirrored
                v = rec - pos
                out.append((pos, (v*flip)/np.linalg.norm(v), abs(nx)+abs(ny)+abs(nz)))
    return out

def onset(w, fs=FS):
    """Direct-sound onset: first sample within 20 dB of the peak (high-passed omni)."""
    from scipy.signal import butter, sosfiltfilt
    h = sosfiltfilt(butter(4, 2000, 'hp', fs=fs, output='sos'), w)
    a = np.abs(h); pk = np.argmax(a)
    return int(np.argmax(a[:pk+1] > a[pk]*0.1))

# ---------- Directivity model / 指向性模型 ----------
# Parametric model of a coaxial 2-/3-way monitor (Genelec 8331A class):
# off-axis level in dB  = A(f) * ((1 - cos th)/2)^p
# A(f): rear (180 deg) attenuation, interpolated in log-f.  Values chosen to follow the
# shape of the published 8331A directivity (DI ~ 2-3 dB at 100 Hz rising to ~8-10 dB
# above 2 kHz); NOT measured data -- see README in this folder.
MODEL_F = np.array([20, 100, 200, 400, 800, 1600, 3200, 6400, 12800, 24000])
MODEL_A = np.array([0, -1, -3, -7, -10, -12, -14, -16, -20, -22])
def directivity_db(theta, f, A=MODEL_A, Ff=MODEL_F, p=1.0):
    a = np.interp(np.log(np.maximum(f, 1)), np.log(Ff), A)
    return a * ((1-np.cos(theta))/2)**p

def correction_fir(th_o, th_t, ntaps=255, A=MODEL_A, Ff=MODEL_F, clamp=20):
    f = np.linspace(0, FS/2, 257)
    g = directivity_db(th_t, f, A, Ff) - directivity_db(th_o, f, A, Ff)
    g = np.clip(g, -clamp, clamp)
    return firwin2(ntaps, f, 10**(g/20), fs=FS)  # linear-phase, delay (ntaps-1)/2
