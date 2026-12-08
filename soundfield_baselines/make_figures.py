import csv, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import load, sht
R = list(csv.DictReader(open('results/metrics.csv')))
OCT = [63, 125, 250, 500, 1000, 2000, 4000, 8000]
COL = {'orig': '#888888', 'pw': '#1f77b4', 'pw_eq': '#d62728', 'pw_maxre': '#2ca02c'}
LAB = {'orig': 'C1 original (no extrap.)', 'pw': 'M1 plane-wave translation', 'pw_eq': 'M2 + energy norm.', 'pw_maxre': 'M3 + max-rE'}
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for m in COL:
    x = []; y = []; z = []
    for r in R:
        if r['method'] != m: continue
        for fc in OCT:
            x.append(2 * np.pi * fc / 343 * float(r['dist'])); y.append(float(r[f'nmse_early_{fc}'])); z.append(abs(float(r[f'lvl_full_{fc}'])))
    x, y, z = map(np.array, (x, y, z)); edges = np.logspace(-0.5, 3, 22); c = np.sqrt(edges[1:] * edges[:-1])
    med = lambda v: [np.median(v[(x >= a) & (x < b)]) if np.any((x >= a) & (x < b)) else np.nan for a, b in zip(edges[:-1], edges[1:])]
    ax[0].semilogx(c, med(y), 'o-', color=COL[m], label=LAB[m]); ax[1].semilogx(c, med(z), 'o-', color=COL[m])
for a in ax: a.axvline(4, ls='--', color='k'); a.set_xlabel('k·d  (d = translation distance)'); a.grid(alpha=.3)
ax[0].set_ylabel('complex NMSE, all 25 ch, early 50 ms [dB]'); ax[1].set_ylabel('|W band level error|, full [dB]')
ax[0].text(4.3, ax[0].get_ylim()[0] + .3, 'kd = N = 4'); ax[0].legend(fontsize=8)
fig.suptitle('Arni 6DoF, 3 sources × 42 receiver pairs, octave bands 63 Hz–8 kHz (median)'); fig.tight_layout()
fig.savefig('results/error_vs_kd.png', dpi=130)
# per-order energy of measured SRIRs -> effective SH order of the Eigenmike encoding
ir, S, L, fs = load.load(16384)
B = np.fft.rfft(ir * sht.sn3d_to_n3d(4)[None, :, None], axis=2); f = np.fft.rfftfreq(16384, 1 / fs)
P = np.mean(np.abs(B) ** 2, 0)
fig, a = plt.subplots(figsize=(6, 3.5))
from translate import smooth_oct
for n in range(5):
    pn = smooth_oct(P[n * n:(n + 1) ** 2].mean(0), f)
    a.semilogx(f[1:], 10 * np.log10(pn[1:] / smooth_oct(P[0], f)[1:]), label=f'order {n}')
a.set_xlim(20, 20000); a.set_ylim(-60, 10); a.grid(alpha=.3); a.legend(fontsize=8)
a.set_xlabel('Hz'); a.set_ylabel('per-channel power re W [dB]'); a.set_title('Arni Eigenmike SRIRs: energy per SH order (diffuse ≈ 0 dB)')
fig.tight_layout(); fig.savefig('results/order_energy.png', dpi=130)
for n in range(5):
    pn = smooth_oct(P[n * n:(n + 1) ** 2].mean(0), f) / smooth_oct(P[0], f)
    print('order', n, ' '.join(f'{fc}:{10*np.log10(pn[np.argmin(abs(f-fc))]):.0f}' for fc in OCT))
