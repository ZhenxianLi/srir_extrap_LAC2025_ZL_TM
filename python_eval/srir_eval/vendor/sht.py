"""Real SH (ACN, N3D, no Condon-Shortley) + plane-wave translation operators."""
import numpy as np
from scipy.special import sph_harm_y  # scipy>=1.15

def real_sh(N, azi, col):
    """Y[g, acn] real N3D (|Y|^2 integrates to 4pi). azi, col in rad."""
    Y = np.zeros((len(azi), (N + 1) ** 2))
    for n in range(N + 1):
        for m in range(-n, n + 1):
            c = sph_harm_y(n, abs(m), col, azi)  # orthonormal complex, includes CS phase
            c = c * np.sqrt(4 * np.pi) * ((-1) ** abs(m))  # N3D, remove CS
            if m > 0:
                v = np.sqrt(2) * c.real
            elif m < 0:
                v = np.sqrt(2) * c.imag
            else:
                v = c.real
            Y[:, n * n + n + m] = v
    return Y

def fib_grid(n):
    i = np.arange(n) + 0.5
    col = np.arccos(1 - 2 * i / n)
    azi = np.pi * (1 + 5 ** 0.5) * i
    return np.mod(azi, 2 * np.pi), col

def sn3d_to_n3d(N):
    return np.concatenate([np.full(2 * n + 1, np.sqrt(2 * n + 1)) for n in range(N + 1)])

def maxre_weights(N):
    from numpy.polynomial import legendre
    x = np.cos(np.deg2rad(137.9 / (N + 1.51)))
    return np.concatenate([np.full(2 * n + 1, legendre.legval(x, [0] * n + [1])) for n in range(N + 1)])
