"""Path-continuity study of SRIR extrapolation (simulation, NOT measured data).

Reviewer concern (LAC-25): processing image-source arrivals sorted by
propagation distance may cause sudden changes when extrapolating
continuously along a path.  This script

  1. synthesises a ground-truth 4th-order SRIR (ACN/N3D, 48 kHz) at every
     point of a straight walking path in a shoebox room (image sources to
     order 3 + a decaying diffuse tail),
  2. extrapolates from ONE fixed "measured" SRIR to every path point with
       A) a faithful Python port of the LAC-25 algorithm
          (FinalCode/srir_extrap_imgSrc_subspace_LAC.m, no subspace step):
          arrivals sorted by mean(dist_orig, dist_tar), sequential hard
          1 ms windows cut from (and re-inserted into) the same buffer,
          integer-sample delays, rotate + 1/r gain;
       B) a joint DOA+TOA method: every predicted arrival is matched to
          the measured SRIR by its arrival time AND direction; all arrivals
          whose windows overlap are separated jointly by per-sample
          least-squares on their SH steering vectors (order-independent),
          then re-encoded at the target direction with a fractional delay;
       B+track) B plus a local DOA/TOA refinement ("tracking") of each
          arrival against the measured SRIR, for the case where the room
          model is wrong (geometry mismatch);
  3. measures continuity between neighbouring path steps and single-point
     accuracy against the truth.

Run:  python3 path_continuity/path_continuity.py   (numpy, scipy, matplotlib)
"""
import itertools, json, os, sys
import numpy as np
from scipy.special import sph_harm_y
from scipy.signal import fftconvolve

FS = 48000
C = 343.0
ORD = 4
NCH = (ORD + 1) ** 2
LEN = int(0.06 * FS)              # 60 ms analysed
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- SH utils
def sh_real_n3d(az, el, order=ORD):
    """Real SH, ACN order, N3D. az, el in rad (arrays). returns (len, NCH)."""
    az = np.atleast_1d(az); el = np.atleast_1d(el)
    pol = np.pi / 2 - el
    Y = np.zeros((az.size, (order + 1) ** 2))
    for n in range(order + 1):
        for m in range(-n, n + 1):
            acn = n * n + n + m
            y = sph_harm_y(n, abs(m), pol, az)  # orthonormal complex
            if m > 0:
                v = np.sqrt(2) * (-1) ** m * y.real
            elif m < 0:
                v = np.sqrt(2) * (-1) ** m * y.imag
            else:
                v = y.real
            Y[:, acn] = v * np.sqrt(4 * np.pi)  # orthonormal -> N3D
    return Y


def dir_of(vec):
    v = np.asarray(vec, float)
    return np.arctan2(v[..., 1], v[..., 0]), np.arctan2(v[..., 2], np.hypot(v[..., 0], v[..., 1]))


def fib_grid(n=400):
    i = np.arange(n) + 0.5
    el = np.arcsin(1 - 2 * i / n)
    az = np.mod(np.pi * (1 + 5 ** 0.5) * i, 2 * np.pi)
    return az, el

G_AZ, G_EL = fib_grid(400)
G_Y = sh_real_n3d(G_AZ, G_EL)
G_YP = np.linalg.pinv(G_Y)
G_XYZ = np.stack([np.cos(G_EL) * np.cos(G_AZ), np.cos(G_EL) * np.sin(G_AZ), np.sin(G_EL)], 1)


def rot_matrix_between(d0, d1):
    """Minimal rotation mapping unit vector d0 -> d1."""
    v = np.cross(d0, d1); s = np.linalg.norm(v); c = np.dot(d0, d1)
    if s < 1e-12:
        return np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]) / s
    th = np.arctan2(s, c)
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def sh_rotation(R):
    """SH-domain rotation matrix via dense grid resampling (exact to ~1e-6 at N=4)."""
    xyz = G_XYZ @ R  # sample field at R^T x  -> field rotated by R
    az, el = dir_of(xyz)
    return (G_YP @ sh_real_n3d(az, el)).T  # (NCH,NCH) applied as x @ M


def unit(az, el):
    return np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])

# ------------------------------------------------------------- room model
def image_sources(src, dim, order):
    """All image sources with reflection count <= order. returns pos (K,3), nrefl (K,)."""
    Lx, Ly, Lz = dim
    out, nref = [], []
    rng = range(-order, order + 1)
    for nx, ny, nz in itertools.product(rng, rng, rng):
        for px, py, pz in itertools.product((0, 1), repeat=3):
            k = abs(2 * nx - px) + abs(2 * ny - py) + abs(2 * nz - pz)
            if k > order:
                continue
            p = np.array([(1 - 2 * px) * src[0] + 2 * nx * Lx,
                          (1 - 2 * py) * src[1] + 2 * ny * Ly,
                          (1 - 2 * pz) * src[2] + 2 * nz * Lz])
            out.append(p); nref.append(k)
    return np.array(out), np.array(nref)


def frac_pulse(delay, n=LEN, half=24):
    """Band-limited (Hann-windowed sinc) unit impulse at fractional delay."""
    t = np.arange(n)
    lo, hi = int(np.floor(delay)) - half, int(np.floor(delay)) + half + 1
    lo = max(lo, 0); hi = min(hi, n)
    h = np.zeros(n)
    tt = t[lo:hi] - delay
    w = 0.5 * (1 + np.cos(np.pi * tt / (half + 1)))
    h[lo:hi] = np.sinc(tt * 0.9) * 0.9 * w
    return h


RNG = np.random.default_rng(1)
DIFF_DIRS = fib_grid(64)
DIFF_SIG = RNG.standard_normal((LEN, 64))


def truth_srir(src, rec, dim, order=3, beta=0.8, diffuse=True):
    pos, nref = image_sources(src, dim, order)
    x = np.zeros((LEN, NCH))
    for p, k in zip(pos, nref):
        d = np.linalg.norm(p - rec); dl = d / C * FS
        if dl > LEN - 30:
            continue
        az, el = dir_of(p - rec)
        x += np.outer(frac_pulse(dl) * beta ** k / d, sh_real_n3d(az, el)[0])
    if diffuse:  # spatially diffuse exponentially decaying tail after the DS
        t0 = np.linalg.norm(src - rec) / C * FS
        t = np.arange(LEN)
        env = np.where(t > t0 + 48, np.exp(-(t - t0) / (0.25 * FS / 6.9)), 0.0) * 0.004
        x += (DIFF_SIG * env[:, None]) @ sh_real_n3d(*DIFF_DIRS) / 8
    return x


def model_arrivals(src, rec, dim, order=2):
    """What the LAC code computes: dist/delay/dir of image sources (order<=2 here) + DS."""
    pos, nref = image_sources(src, dim, order)
    d = np.linalg.norm(pos - rec, axis=1)
    az, el = dir_of(pos - rec)
    return d, az, el, nref

# -------------------------------------------------------------- method A
def lac_extrap(x, src, rec_o, rec_t, dim, ret_order=False, sort_key="mean"):
    d_o, az_o, el_o, nr = model_arrivals(src, rec_o, dim)
    d_t, az_t, el_t, _ = model_arrivals(src, rec_t, dim)
    ds = np.where(nr == 0)[0][0]
    refl = np.where(nr > 0)[0]
    # sort by mean distance (LAC line: sort(mean([dist_orig; dist_tar])))
    key = {"mean": (d_o + d_t) / 2, "orig": d_o, "reverse": -(d_o + d_t) / 2}[sort_key]
    order = refl[np.argsort(key[refl], kind="stable")]
    dly_o = np.round(d_o / C * FS).astype(int); dly_t = np.round(d_t / C * FS).astype(int)
    buf = x.copy()
    def cut(t0, dur):
        L = dur
        w = np.ones(L); w[:5] = np.linspace(0, 1, 5); w[-10:] = np.linspace(1, 0, 10)
        W = np.zeros(LEN); W[t0 + 1:t0 + 1 + L] = w
        seg = buf[t0 + 1:t0 + 1 + L] * w[:, None]
        buf[:] = buf * (1 - W)[:, None]
        return seg
    for i in order:
        seg = cut(dly_o[i] - 10, 48)
        M = sh_rotation(rot_matrix_between(unit(az_o[i], el_o[i]), unit(az_t[i], el_t[i])))
        s = dly_t[i] - 10 + 1
        if 0 <= s and s + 48 <= LEN:
            buf[s:s + 48] += (seg @ M) * (d_o[i] / d_t[i])
    seg = cut(dly_o[ds] - 50, 192)
    M = sh_rotation(rot_matrix_between(unit(az_o[ds], el_o[ds]), unit(az_t[ds], el_t[ds])))
    buf[:dly_t[ds] - 50 + 1] = 0
    s = dly_t[ds] - 50 + 1
    buf[s:s + 192] += (seg @ M) * (d_o[ds] / d_t[ds])
    return (buf, order) if ret_order else buf

# -------------------------------------------------------------- method B
def frac_shift(sig, shift):
    n = 1 << int(np.ceil(np.log2(len(sig) * 2)))
    S = np.fft.rfft(sig, n)
    f = np.fft.rfftfreq(n)
    return np.fft.irfft(S * np.exp(-2j * np.pi * f * shift), n)[:len(sig)]


def refine_arrival(x, t, az, el, srch_t=24, srch_deg=10):
    """Tracking: refine TOA/DOA of one arrival by maximising the steered
    (max-energy over a 0.5 ms window) response near the model prediction."""
    best = (-1, t, az, el)
    cand = [(az + da, el + de) for da in np.deg2rad(np.arange(-srch_deg, srch_deg + 1, 2.5))
            for de in np.deg2rad(np.arange(-srch_deg, srch_deg + 1, 5))]
    Yc = sh_real_n3d(np.array([c[0] for c in cand]), np.array([c[1] for c in cand]))
    lo, hi = max(int(t) - srch_t, 0), min(int(t) + srch_t, LEN - 12)
    seg = x[lo:hi + 12] @ Yc.T / NCH                      # beam outputs
    e = fftconvolve(seg ** 2, np.ones((12, 1)), "valid")  # 0.25 ms energy
    k, j = np.unravel_index(np.argmax(e), e.shape)
    pk = lo + k + np.argmax(np.abs(seg[k:k + 12, j]))
    return pk, cand[j][0], cand[j][1]


def joint_extrap(x, src, rec_o, rec_t, dim, track=False, lam=1e-2):
    d_o, az_o, el_o, nr = model_arrivals(src, rec_o, dim)
    d_t, az_t, el_t, _ = model_arrivals(src, rec_t, dim)
    keep = np.where(d_o / C * FS < LEN - 200)[0]
    t_o = d_o / C * FS; t_t = d_t / C * FS
    a_o, e_o = az_o.copy(), el_o.copy()
    if track:  # match each model arrival to the measured SRIR by DOA+TOA
        for i in keep:
            t_o[i], a_o[i], e_o[i] = refine_arrival(x, t_o[i], az_o[i], el_o[i])
        # carry the measured-vs-model offsets over to the target prediction
        dt = t_o - d_o / C * FS; t_t = t_t + dt
        R_off = [rot_matrix_between(unit(az_o[i], el_o[i]), unit(a_o[i], e_o[i])) for i in range(len(d_o))]
    # support of each arrival: DS 4 ms (from -1 ms), reflections 1 ms (from -0.2 ms)
    pre = np.where(nr == 0, 48, 10); dur = np.where(nr == 0, 192, 48)
    Y = sh_real_n3d(a_o, e_o)
    act = np.zeros((LEN, len(d_o)), bool)
    for i in keep:
        s = int(round(t_o[i])) - pre[i]
        act[max(s, 0):s + dur[i], i] = True
    S = np.zeros((LEN, len(d_o)))
    for n in np.where(act.any(1))[0]:
        idx = np.where(act[n])[0]
        A = Y[idx].T  # (NCH, k)
        S[n, idx] = np.linalg.solve(A.T @ A + lam * np.eye(len(idx)), A.T @ x[n])
    resid = x - S @ Y
    out = resid.copy()
    ds = np.where(nr == 0)[0][0]
    out[:max(int(round(t_t[ds])) - 48, 0)] = 0
    for i in keep:
        s_i = S[:, i]
        if not s_i.any():
            continue
        if track:
            dt_ = unit(az_t[i], el_t[i]) @ R_off[i].T
            at, et = dir_of(dt_)
        else:
            at, et = az_t[i], el_t[i]
        sh = frac_shift(s_i, t_t[i] - t_o[i]) * (d_o[i] / d_t[i])
        out += np.outer(sh, sh_real_n3d(at, et)[0])
    return out

# -------------------------------------------------------------- metrics
def iv_doa(x):
    """Energy-weighted intensity-vector direction (unit vector)."""
    I = (x[:, [0]] * x[:, [3, 1, 2]]).sum(0)  # X,Y,Z in ACN: 3,1,2
    return I / (np.linalg.norm(I) + 1e-20)


def early_win(x, t0):
    return x[max(t0 - 48, 0):t0 + int(0.03 * FS)]


def etc_db(x, t0, frame=96, nfr=15):
    """Energy-time curve (2 ms frames, W channel) from 1 ms before the DS."""
    seg = x[max(t0 - 48, 0):max(t0 - 48, 0) + frame * nfr, 0]
    return 10 * np.log10((seg.reshape(nfr, frame) ** 2).sum(1) + 1e-12)


def kendall_flips(a, b):
    pos = {v: k for k, v in enumerate(b)}
    seq = [pos[v] for v in a]
    return sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])


def nmse_db(a, b):
    return 10 * np.log10(np.sum((a - b) ** 2) / np.sum(b ** 2))


def band_nmse_db(a, b, lo, hi):
    A = np.fft.rfft(a[:, 0], 4 * LEN); B = np.fft.rfft(b[:, 0], 4 * LEN)
    f = np.fft.rfftfreq(4 * LEN, 1 / FS); m = (f >= lo) & (f < hi)
    return 10 * np.log10(np.sum(np.abs(A[m] - B[m]) ** 2) / np.sum(np.abs(B[m]) ** 2))


def run(case, dim_true, dim_model, src, p0, p1, step=0.01):
    n = int(round(np.linalg.norm(p1 - p0) / step)) + 1
    path = np.linspace(p0, p1, n)
    x0 = truth_srir(src, p0, dim_true)
    res = {k: [] for k in ["truth", "lac", "joint", "joint_track"]}
    orders = []
    for k, r in enumerate(path):
        res["truth"].append(truth_srir(src, r, dim_true))
        y, od = lac_extrap(x0, src, p0, r, dim_model, ret_order=True)
        res["lac"].append(y); orders.append(od)
        res["joint"].append(joint_extrap(x0, src, p0, r, dim_model))
        res["joint_track"].append(joint_extrap(x0, src, p0, r, dim_model, track=True))
        if k % 25 == 0:
            print(f"[{case}] step {k}/{n}", flush=True)
    flips = [kendall_flips(list(orders[k]), list(orders[k + 1])) for k in range(n - 1)]
    t_ds = [int(round(np.linalg.norm(src - r) / C * FS)) for r in path]
    stats = {"case": case, "n_steps": n, "step_m": step,
             "sort_flips_total": int(sum(flips)),
             "steps_with_flip": int(np.sum(np.array(flips) > 0))}
    curves = {"s": (np.linalg.norm(path - p0, axis=1)).tolist(), "flips": flips}
    for m, ys in res.items():
        E = np.array([10 * np.log10(np.sum(early_win(y, t)[:, 0] ** 2)) for y, t in zip(ys, t_ds)])
        D = np.array([iv_doa(early_win(y, t)) for y, t in zip(ys, t_ds)])
        dE = np.abs(np.diff(E))
        dD = np.degrees(np.arccos(np.clip((D[1:] * D[:-1]).sum(1), -1, 1)))
        # step-to-step change of the whole 60 ms SRIR, relative to its energy
        dX = np.array([nmse_db(ys[k + 1], ys[k]) for k in range(n - 1)])
        curves[m] = {"E": E.tolist(), "dX": dX.tolist(), "dD": dD.tolist()}
        st = {"max_dE_dB": float(dE.max()), "p95_dE_dB": float(np.percentile(dE, 95)),
              "max_dDOA_deg": float(dD.max()), "p95_dDOA_deg": float(np.percentile(dD, 95)),
              "median_step_change_dB": float(np.median(dX)), "max_step_change_dB": float(dX.max()),
              "n_jumps_dE_gt_0p5dB": int(np.sum(dE > 0.5))}
        if m != "truth":
            err = np.array([nmse_db(y, t) for y, t in zip(ys, res["truth"])])
            el = np.array([band_nmse_db(y, t, 50, 500) for y, t in zip(ys, res["truth"])])
            eh = np.array([band_nmse_db(y, t, 2000, 16000) for y, t in zip(ys, res["truth"])])
            doa_err = np.array([np.degrees(np.arccos(np.clip(iv_doa(early_win(y, tt)) @ iv_doa(early_win(t, tt)), -1, 1)))
                                for y, t, tt in zip(ys, res["truth"], t_ds)])
            curves[m]["err"] = err.tolist()
            st.update({"mean_NMSE_dB": float(err.mean()), "NMSE_dB_at_1m": float(err[min(100, n - 1)]),
                       "mean_NMSE_50-500Hz_dB": float(el.mean()),
                       "mean_NMSE_2-16kHz_dB": float(eh.mean()),
                       "mean_DOA_err_deg": float(doa_err.mean())})
        stats[m] = st
    if os.environ.get("SAVE_SRIRS"): np.savez_compressed(os.path.join(OUT, f"{case}_srirs.npz"),
                        **{m: np.array(v)[::10] for m, v in res.items()})
    return stats, curves


if __name__ == "__main__":
    dim = np.array([7.87, 5.75, 2.91])   # room of the LAC paper
    src = np.array([2.0, 3.2, 1.5])
    p0 = np.array([3.6, 2.2, 1.5]); p1 = np.array([5.6, 3.4, 1.5])
    cases = [("exact_geometry", dim, dim),
             ("geometry_mismatch", dim * np.array([1.04, 0.97, 1.02]), dim)]
    if len(sys.argv) > 1:
        cases = [c for c in cases if c[0] in sys.argv[1:]]
    allstats = {}
    for name, dt, dm in cases:
        st, cv = run(name, dt, dm, src, p0, p1)
        allstats[name] = st
        json.dump(cv, open(os.path.join(OUT, f"{name}_curves.json"), "w"))
        json.dump(st, open(os.path.join(OUT, f"{name}_stats.json"), "w"), indent=1)
        print(json.dumps(st, indent=1))
