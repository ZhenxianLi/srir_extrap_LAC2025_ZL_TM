"""Summarise results.json -> table (markdown) + figure. / 汇总结果。"""
import json, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open(sys.argv[1])); out = sys.argv[2]
M = ['orig', 'lac', 'dir_prior', 'dir_fit']
names = {'orig': 'Original (no extrap.)', 'lac': 'LAC', 'dir_prior': 'LAC + directivity (prior model)',
         'dir_fit': 'LAC + directivity (LOSO-fitted)'}
groups = {'all': lambda r: True,
          'front->side/rear (th_o<45, th_t>90)': lambda r: r['th_o'] < 45 and r['th_t'] > 90,
          'rear->front (th_o>90, th_t<45)': lambda r: r['th_o'] > 90 and r['th_t'] < 45,
          'small angle change (|dth|<20)': lambda r: abs(r['th_t']-r['th_o']) < 20}
lines = []
for g, f in groups.items():
    sel = [r for r in R if f(r)]
    lines.append(f'\n### {g}  (n = {len(sel)})\n')
    lines.append('| Method | Direct-sound spectral err (dB) | Early 0–50 ms spectral err (dB) | Early HF spatial-map err (dB) | Early level bias (dB) |')
    lines.append('|---|---|---|---|---|')
    for m in M:
        a = lambda k: np.array([r[m][k] for r in sel])
        lines.append(f'| {names[m]} | {a("ds").mean():.2f} ± {a("ds").std():.2f} | {a("er").mean():.2f} ± {a("er").std():.2f} | '
                     f'{a("sp").mean():.2f} | {a("lvl").mean():+.2f} |')
    # paired win rate vs lac
    for m in ['dir_prior', 'dir_fit']:
        w = np.mean([r[m]['ds'] < r['lac']['ds'] for r in sel]); w2 = np.mean([r[m]['er'] < r['lac']['er'] for r in sel])
        lines.append(f'\n{names[m]} beats LAC in {100*w:.0f}% of pairs (direct sound), {100*w2:.0f}% (early).')
txt = '\n'.join(lines); print(txt); open(out + '/summary.md', 'w').write(txt)
# figure: per-band DS error for front->rear
sel = [r for r in R if r['th_o'] < 45 and r['th_t'] > 90]
B = [125, 250, 500, 1000, 2000, 4000, 8000]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
for i, key in enumerate(['ds_bands', 'er_bands']):
    for m, c in zip(M[1:], ['C0', 'C1', 'C2']):
        e = np.array([r[m][key] for r in sel])
        ax[i].semilogx(B, e.mean(0), 'o-', color=c, label=names[m])
        ax[i].fill_between(B, e.mean(0)-e.std(0), e.mean(0)+e.std(0), color=c, alpha=.15)
    ax[i].set_xticks(B, ['125','250','500','1k','2k','4k','8k']); ax[i].minorticks_off(); ax[i].axhline(0, color='k', lw=.8); ax[i].set_xlabel('Octave band (Hz)'); ax[i].grid(alpha=.3)
    ax[i].set_title(['Direct sound', 'Early 0–50 ms'][i] + f' (front→side/rear, n={len(sel)})')
ax[0].set_ylabel('Extrapolated − target (dB)'); ax[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(out + '/band_error_front_to_rear.png', dpi=150)
# scatter DS error vs angle change
fig, ax = plt.subplots(figsize=(5, 3.6))
d = np.array([r['th_t']-r['th_o'] for r in R])
ax.scatter(d, [r['lac']['ds'] for r in R], s=10, label='LAC')
ax.scatter(d, [r['dir_fit']['ds'] for r in R], s=10, label='LAC + directivity (fitted)')
ax.set_xlabel('Emission angle change target − orig (deg)'); ax.set_ylabel('Direct-sound spectral err (dB)')
ax.legend(fontsize=8); ax.grid(alpha=.3); plt.tight_layout(); plt.savefig(out + '/ds_err_vs_angle.png', dpi=150)
