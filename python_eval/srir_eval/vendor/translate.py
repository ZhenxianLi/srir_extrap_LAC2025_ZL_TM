"""Single-point HOA sound-field translation baselines (C4 candidates).

M1  'pw'     : plane-wave translation. Decode order-N SH to a dense grid of plane
               waves, apply exp(+j k u.d) per direction, re-encode to order N.
               This equals the order-truncated SH translation operator.
M2  'pw_eq'  : regularised version: M1 + per-frequency energy normalisation
               (restores the power lost when translation pushes energy into
               orders > N; identity at d = 0).
M3  'pw_maxre': M2 with a max-rE taper on the decode side (suppresses the
               spatial side-lobes before shifting; smoother but blurrier).
Both are purely physical, need no room geometry, and only use one SRIR.
"""
import numpy as np
from . import sht

C = 343.0

class Translator:
    def __init__(self, N=4, ngrid=900):
        self.N = N
        a, c = sht.fib_grid(ngrid)
        self.Y = sht.real_sh(N, a, c)                       # (G, Q)
        self.E = np.linalg.pinv(self.Y)                     # (Q, G)
        self.u = np.stack([np.sin(c) * np.cos(a), np.sin(c) * np.sin(a), np.cos(c)], 1)
        self.w = sht.maxre_weights(N)
        self.n3d = sht.sn3d_to_n3d(N)

    def __call__(self, srir_sn3d, d, fs, method='pw'):
        """srir_sn3d: (Q, T) ACN/SN3D; d: translation (3,) metres in array frame."""
        Q, T = srir_sn3d.shape
        nfft = 2 * T
        B = np.fft.rfft(srir_sn3d * self.n3d[:, None], nfft, axis=1)   # N3D
        f = np.fft.rfftfreq(nfft, 1 / fs)
        k = 2 * np.pi * f / C
        proj = self.u @ np.asarray(d, float)                          # (G,)
        P = np.exp(1j * np.outer(proj, k))                            # (G, F)
        Bw = B * self.w[:, None] if method == 'pw_maxre' else B
        Bo = self.E @ ((self.Y @ Bw) * P)
        if method in ('pw_eq', 'pw_maxre'):
            # energy normalisation per frequency (1/3-octave smoothed power ratio)
            pin = smooth_oct(np.sum(np.abs(B) ** 2, 0), f)
            pout = smooth_oct(np.sum(np.abs(Bo) ** 2, 0), f)
            Bo = Bo * np.sqrt(pin / np.maximum(pout, 1e-30))[None, :]
        elif method != 'pw':
            raise ValueError(method)
        # caller must zero-pad the input at the front by >= |d|/c so the time
        # advance (moving towards the source) does not wrap around.
        out = np.fft.irfft(Bo, nfft, axis=1)[:, :T]
        return out / self.n3d[:, None]


def smooth_oct(p, f, frac=3):
    out = np.empty_like(p)
    cs = np.concatenate([[0], np.cumsum(p)])
    lo = np.searchsorted(f, f * 2 ** (-1 / (2 * frac)))
    hi = np.searchsorted(f, f * 2 ** (1 / (2 * frac)), side='right')
    hi = np.maximum(hi, lo + 1)
    return (cs[hi] - cs[lo]) / (hi - lo)
