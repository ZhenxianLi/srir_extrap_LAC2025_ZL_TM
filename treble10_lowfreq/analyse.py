import json, sys, numpy as np, matplotlib
D = sys.argv[1] if len(sys.argv) > 1 else 'results'
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R = json.load(open(D + '/metrics_raw.json'))
dists = list(R.keys())
methods = list(R[dists[0]].keys())
bands = list(R[dists[0]][methods[0]][0].keys())
cols = {'none': '#888888', 'direct': '#1f77b4', 'sdm': '#d62728', 'sdm_eq': '#ff7f0e', 'hybrid': '#2ca02c', 'gf20': '#9467bd'}
rows = []
fig, ax = plt.subplots(3, len(dists), figsize=(4.2 * len(dists), 9), sharex=True)
for j, d in enumerate(dists):
    for m in methods:
        for i, (key, f) in enumerate((('nmse_w', lambda x: x), ('dL', abs), ('dL_early', abs))):
            v = np.array([[f(p[b][key]) for b in bands] for p in R[d][m]])
            med = np.median(v, 0); q1, q3 = np.percentile(v, [25, 75], 0)
            x = np.arange(len(bands))
            ax[i, j].plot(x, med, 'o-', color=cols.get(m), label=m)
            ax[i, j].fill_between(x, q1, q3, color=cols.get(m), alpha=0.12)
            if i < 2:
                rows.append((d, m, key, med))
    ax[0, j].set_title(f'extrapolation distance {d} m')
    ax[0, j].set_ylabel('W NMSE [dB]'); ax[1, j].set_ylabel('|band level err| [dB]')
    ax[2, j].set_ylabel('|early(0-50ms) level err| [dB]')
    for i in range(3):
        ax[i, j].axvspan(-0.5, 1.5, color='k', alpha=0.05)
        ax[i, j].grid(alpha=.3)
    ax[2, j].set_xticks(range(len(bands))); ax[2, j].set_xticklabels(bands); ax[2, j].set_xlabel('octave band [Hz]')
ax[0, 0].legend(fontsize=8)
REAL = 'treble10' in D
fig.suptitle('SRIR extrapolation error by octave band (' + ('REAL Treble10 rir_hoa8 ' + D if REAL else 'SIMULATED shoebox ISM stand-in for Treble10') + ')', fontsize=9)
fig.tight_layout()
fig.savefig(D + '/band_errors.png', dpi=130)

with open(D + '/summary.md', 'w') as f:
    f.write('Median over pairs (n per distance in metrics_raw.json). ' + ('REAL Treble10 rir_hoa8.' if REAL else 'SIMULATED data, not Treble10.') + '\n\n')
    for key in ('nmse_w', 'dL'):
        f.write(f'\n### {key} (dB){" — absolute" if key=="dL" else ""}\n\n| dist | method | ' + ' | '.join(bands) + ' |\n|' + '---|' * (len(bands) + 2) + '\n')
        for d, m, k, med in rows:
            if k == key:
                f.write(f'| {d} | {m} | ' + ' | '.join(f'{v:.1f}' for v in med) + ' |\n')
print(open(D + '/summary.md').read())
