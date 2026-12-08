"""Band-resolved objective metrics for SRIR extrapolation.

All metrics compare an estimated SRIR `est` against the measured target `ref`
(both T x Q, ACN/SN3D, same fs). Equivalents of functions missing from the repo:
  * freqplot_smooth  -> smoothed_spectrum_db (fractional-octave power smoothing)
  * mckenzie2025 PBC -> colouration_db: mean |Δ| of 1/3-oct smoothed, level-normalised
    spectra (omni channel), 50 Hz–16 kHz. This is a *proxy* for the perceptual
    binaural colouration model (PBC); it is NOT the auditory model itself.
"""
import numpy as np
from scipy.signal import butter, sosfiltfilt

OCT_BANDS = np.array([63, 125, 250, 500, 1000, 2000, 4000, 8000])


def octave_filter(x, fs, fc, axis=0):
    lo, hi = fc / np.sqrt(2), min(fc * np.sqrt(2), 0.95 * fs / 2)
    sos = butter(4, [lo, hi], btype="band", fs=fs, output="sos")
    return sosfiltfilt(sos, x, axis=axis)


def onset(w, fs, hp=None, thresh=0.2):
    """Direct-sound arrival (samples): first sample reaching thresh*max of |w|.
    The MATLAB findDirectSound uses the largest 5 kHz-high-passed peak; the
    first-above-threshold rule is more robust when a reflection exceeds the DS."""
    a = np.abs(w)
    if hp:
        sos = butter(4, hp, btype="high", fs=fs, output="sos")
        a = np.abs(sosfiltfilt(sos, w))
    return int(np.argmax(a >= thresh * a.max()))


def iv_doa(seg):
    """Intensity-vector DoA (unit vector) of a SH segment (ACN: W,Y,Z,X)."""
    w = seg[:, 0]
    v = np.array([np.sum(w * seg[:, 3]), np.sum(w * seg[:, 1]), np.sum(w * seg[:, 2])])
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


def ang_deg(u, v):
    return np.degrees(np.arccos(np.clip(np.dot(u, v), -1, 1)))


def smoothed_spectrum_db(x, fs, nfft=None, frac=3, fmin=20, fmax=20000, npts=200):
    """Fractional-octave power-smoothed magnitude spectrum (dB) on a log grid."""
    nfft = nfft or int(2 ** np.ceil(np.log2(len(x))))
    P = np.abs(np.fft.rfft(x, nfft)) ** 2
    f = np.fft.rfftfreq(nfft, 1 / fs)
    fg = np.geomspace(fmin, min(fmax, fs / 2 * 0.99), npts)
    c = np.cumsum(P); out = np.empty(npts)
    for i, fc in enumerate(fg):
        lo, hi = np.searchsorted(f, [fc * 2 ** (-0.5 / frac), fc * 2 ** (0.5 / frac)])
        hi = max(hi, lo + 1)
        out[i] = (c[hi - 1] - (c[lo - 1] if lo else 0)) / (hi - lo)
    return fg, 10 * np.log10(out + 1e-30)


def evaluate(est, ref, fs, ds_dir_true=None, t_early_ms=50, t_tail_ms=1000):
    """Return dict of scalar metrics. Band metrics are keyed e.g. 'E_err_500'."""
    L = min(len(est), len(ref), int(t_tail_ms * fs / 1000))
    est, ref = est[:L], ref[:L]
    m = {}
    # --- direct-sound time of arrival error (ms)
    t_ref, t_est = onset(ref[:, 0], fs), onset(est[:, 0], fs)
    m["toa_err_ms"] = (t_est - t_ref) / fs * 1000
    # --- broadband level error (dB, omni), 'Difference in RMS' analogue
    rms = lambda x: 10 * np.log10(np.mean(x ** 2) + 1e-30)
    m["level_err_db"] = rms(est[:, 0]) - rms(ref[:, 0])
    # --- direct sound DoA error (2 ms window around each IR's own onset)
    def ds(x, t):
        a, b = max(t - int(0.0005 * fs), 0), t + int(0.0015 * fs)
        return x[a:b]
    d_ref, d_est = iv_doa(ds(ref, t_ref)), iv_doa(ds(est, t_est))
    m["ds_doa_err_deg"] = ang_deg(d_ref, d_est)
    if ds_dir_true is not None:
        m["ds_doa_err_vs_geom_deg"] = ang_deg(d_est, ds_dir_true)
        m["ref_doa_vs_geom_deg"] = ang_deg(d_ref, ds_dir_true)
    # --- per octave band
    e0 = int(t_early_ms * fs / 1000)
    t0 = max(t_ref - int(0.001 * fs), 0)
    for fc in OCT_BANDS:
        if fc * np.sqrt(2) >= fs / 2:
            continue
        rb, eb = octave_filter(ref, fs, fc), octave_filter(est, fs, fc)
        en = lambda x, a, b: 10 * np.log10(np.sum(x[a:b, 0] ** 2) + 1e-30)
        m[f"E_err_{fc}"] = en(eb, 0, L) - en(rb, 0, L)                      # total energy
        m[f"Eearly_err_{fc}"] = en(eb, t0, t0 + e0) - en(rb, t0, t0 + e0)    # first 50 ms
        # energy-weighted early-reflection DoA error: compare IV DoA in
        # 2.5 ms frames over the early window, weight by ref energy
        hop = int(0.0025 * fs); errs, wts = [], []
        for a in range(t0, t0 + e0 - hop, hop):
            ur, ue = iv_doa(rb[a:a + hop]), iv_doa(eb[a:a + hop])
            if np.linalg.norm(ur) == 0 or np.linalg.norm(ue) == 0:
                continue
            errs.append(ang_deg(ur, ue)); wts.append(np.sum(rb[a:a + hop, 0] ** 2))
        m[f"doa_err_{fc}"] = float(np.average(errs, weights=wts)) if wts else np.nan
    # --- colouration proxy (omni, 1/3 oct), broadband and low/mid/high
    f, Sr = smoothed_spectrum_db(ref[:, 0], fs)
    _, Se = smoothed_spectrum_db(est[:, 0], fs)
    sel = (f >= 50) & (f <= 16000)
    d = Se - Sr; d -= np.mean(d[sel])  # level-normalised
    m["colouration_db"] = float(np.mean(np.abs(d[sel])))
    for name, lo, hi in [("low", 50, 500), ("mid", 500, 4000), ("high", 4000, 16000)]:
        s = (f >= lo) & (f < hi)
        m[f"colouration_{name}_db"] = float(np.mean(np.abs(d[s])))
    return m
