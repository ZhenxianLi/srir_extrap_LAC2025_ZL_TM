"""Evaluate single-point HOA translation baselines on the Arni 6DoF SRIRs.

For every source and every ordered pair of receiver positions (orig -> target)
the orig SRIR is translated by d = L_tar - L_orig and compared with the
measured target SRIR.  Output: results/metrics.csv + figures.
"""
import numpy as np, csv, os, sys
import load, translate as tr

PAD = 1536            # 32 ms front zero-pad so time advances do not wrap
T = 16384             # 0.34 s analysed (early + most of the energetic tail)
ROT = np.deg2rad(-90) # room frame -> Eigenmike frame (az_array = az_room - 90 deg),
                      # verified from direct-sound intensity vectors (see README)
OCT = [63, 125, 250, 500, 1000, 2000, 4000, 8000]
METHODS = ['orig', 'pw', 'pw_eq', 'pw_maxre']

def room2arr(v):
    c, s = np.cos(ROT), np.sin(ROT)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]])

def band_metrics(est, tar, fs, t_ds):
    """est/tar: (25, T') SN3D, same time origin. Returns dict per octave."""
    n = est.shape[1]; nfft = 2 * n
    out = {}
    for win, (a, b) in {'early': (0, int((t_ds + 0.05) * fs)), 'full': (0, n)}.items():
        E = np.fft.rfft(est[:, a:b], nfft, axis=1); Tt = np.fft.rfft(tar[:, a:b], nfft, axis=1)
        f = np.fft.rfftfreq(nfft, 1 / fs)
        for fc in OCT:
            m = (f >= fc / 2 ** 0.5) & (f < fc * 2 ** 0.5)
            err = np.sum(np.abs(E[:, m] - Tt[:, m]) ** 2); ref = np.sum(np.abs(Tt[:, m]) ** 2)
            out[f'nmse_{win}_{fc}'] = 10 * np.log10(err / ref)
            # level (colouration) error on W, energy in band
            out[f'lvl_{win}_{fc}'] = 10 * np.log10(np.sum(np.abs(E[0, m]) ** 2) / np.sum(np.abs(Tt[0, m]) ** 2))
    return out

def ds_doa(x, fs, t):
    i = int(t * fs); seg = x[:, i - int(0.0005 * fs): i + int(0.0015 * fs)]
    I = np.array([(seg[0] * seg[3]).sum(), (seg[0] * seg[1]).sum(), (seg[0] * seg[2]).sum()])
    return I / np.linalg.norm(I)

def main():
    ir, S, L, fs = load.load(T)
    ir = np.concatenate([np.zeros((21, 25, PAD)), ir], 2)
    trn = tr.Translator(N=4)
    srcs = np.unique(S, axis=0)
    rows = []
    for s in srcs:
        idx = [m for m in range(21) if np.allclose(S[m], s)]
        for mo in idx:
            for mt in idx:
                if mo == mt: continue
                d_room = L[mt] - L[mo]
                d = room2arr(d_room)
                tar = ir[mt]
                # target direct-sound time from geometry (+ measured system latency)
                t_ds = PAD / fs + np.linalg.norm(S[mt] - L[mt]) / 343 + 0.0003
                doa_t = ds_doa(tar, fs, t_ds)
                for meth in METHODS:
                    est = ir[mo] if meth == 'orig' else trn(ir[mo], d, fs, meth)
                    r = dict(src=str(s), orig=str(L[mo]), tar=str(L[mt]), dist=np.linalg.norm(d_room),
                             r_src_orig=np.linalg.norm(S[mo] - L[mo]), method=meth)
                    r.update(band_metrics(est, tar, fs, t_ds))
                    r['rms_db'] = 10 * np.log10(np.mean((est - tar) ** 2) / np.mean(tar ** 2))
                    doa_e = ds_doa(est, fs, t_ds)
                    r['doa_err_deg'] = np.degrees(np.arccos(np.clip(doa_e @ doa_t, -1, 1)))
                    rows.append(r)
                print(f'src {s} {L[mo]} -> {L[mt]} d={np.linalg.norm(d_room):.2f}', flush=True)
    os.makedirs('results', exist_ok=True)
    with open('results/metrics.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, rows[0].keys()); w.writeheader(); w.writerows(rows)

if __name__ == '__main__':
    main()
