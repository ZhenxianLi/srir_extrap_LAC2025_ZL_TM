"""Real spherical harmonics (ACN / SN3D, no Condon-Shortley phase) and SH rotation.

Rotation matrices are obtained by least-squares projection on a dense quadrature
(exact for band-limited functions), so no closed-form Wigner recursion is needed.
The block-diagonal rotation is identical for SN3D and N3D (they differ only by a
per-order constant), so this is a drop-in for rotateHOA_N3D in the MATLAB code.
"""
import numpy as np
from scipy.special import lpmv, factorial


def real_sh(order, azi, ele):
    """azi, ele in radians (ele = elevation from horizontal). Returns (len(azi), (N+1)^2)."""
    azi = np.atleast_1d(azi); ele = np.atleast_1d(ele)
    x = np.sin(ele)  # cos(colatitude)
    Y = np.zeros((azi.size, (order + 1) ** 2))
    for n in range(order + 1):
        for m in range(-n, n + 1):
            am = abs(m)
            # remove Condon-Shortley phase included by scipy lpmv
            P = lpmv(am, n, x) * (-1) ** am
            norm = np.sqrt((2 - (m == 0)) * factorial(n - am) / factorial(n + am))
            if m > 0:
                trig = np.cos(am * azi)
            elif m < 0:
                trig = np.sin(am * azi)
            else:
                trig = np.ones_like(azi)
            Y[:, n * n + n + m] = norm * P * trig
    return Y


def fibonacci_grid(n=2000):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    ele = np.arcsin(z)
    azi = np.mod(np.pi * (1 + 5 ** 0.5) * i, 2 * np.pi)
    return azi, ele


def unit(azi, ele):
    return np.stack([np.cos(ele) * np.cos(azi), np.cos(ele) * np.sin(azi), np.sin(ele)], -1)


def cart2sph(v):
    v = np.atleast_2d(v)
    azi = np.arctan2(v[:, 1], v[:, 0])
    ele = np.arctan2(v[:, 2], np.hypot(v[:, 0], v[:, 1]))
    return azi, ele


def rot_between(u, v):
    """Minimal rotation matrix mapping unit vector u onto unit vector v (Rodrigues)."""
    u = u / np.linalg.norm(u); v = v / np.linalg.norm(v)
    k = np.cross(u, v); s = np.linalg.norm(k); c = np.dot(u, v)
    if s < 1e-12:
        if c > 0:
            return np.eye(3)
        a = np.array([1, 0, 0]) if abs(u[0]) < 0.9 else np.array([0, 1, 0])
        k = np.cross(u, a); k /= np.linalg.norm(k)
        K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
        return np.eye(3) + 2 * K @ K
    k = k / s
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + s * K + (1 - c) * K @ K


_GRID = {}


def sh_rotation(order, R):
    """Matrix M (Q x Q) such that SH signal x (T x Q) rotated by R is x @ M.T.
    A plane wave from direction d becomes a plane wave from R d."""
    if order not in _GRID:
        az, el = fibonacci_grid(max(2000, 20 * (order + 1) ** 2))
        Y = real_sh(order, az, el)
        _GRID[order] = (az, el, Y, np.linalg.pinv(Y))
    az, el, Y, Yp = _GRID[order]
    d = unit(az, el)
    # f_rot(d) = f(R^T d)  ->  coefficients
    a2, e2 = cart2sph(d @ R)  # rows: R^T d
    Yr = real_sh(order, a2, e2)
    return Yp @ Yr
