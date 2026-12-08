import json, numpy as np
from scipy.stats import wilcoxon
R = json.load(open('results.json'))
ms = list(dict.fromkeys(r['method'] for r in R))
keys = ['env', 'col', 'col_lo', 'col_hi', 'loc']
lines = ['| method | n_arr | env dB | colour dB | colour <500Hz | colour >=500Hz | loc deg |', '|---|---|---|---|---|---|---|']
M = {m: {k: np.array([r[k] for r in R if r['method'] == m]) for k in keys + ['narr', 'dist']} for m in ms}
for m in ms:
    lines.append(f"| {m} | {M[m]['narr'].mean():.1f} | " + ' | '.join(f"{M[m][k].mean():.2f}" for k in keys) + ' |')
lines.append('')
for a, b in [('gf20', 'lac'), ('gf20', 'orig'), ('lac', 'orig'), ('lac', 'lac-window')]:
    lines.append(f'Paired Wilcoxon, {a} vs {b} (negative median diff = {a} better):')
    for k in keys:
        d = M[a][k] - M[b][k]
        lines.append(f"- {k}: median diff {np.median(d):+.2f}, {a} better in {(d<0).mean():.0%} of pairs, p={wilcoxon(d).pvalue:.2g}")
    lines.append('')
lines.append('')
lines.append('By receiver displacement (env dB / colour dB / loc deg):')
for lo, hi in [(0, 1.3), (1.3, 2.6), (2.6, 9)]:
    sel = (M['lac']['dist'] >= lo) & (M['lac']['dist'] < hi)
    lines.append(f"- {lo}-{hi} m (n={sel.sum()}): " + '; '.join(f"{m}: {M[m]['env'][sel].mean():.2f}/{M[m]['col'][sel].mean():.2f}/{M[m]['loc'][sel].mean():.1f}" for m in ['orig', 'gfds', 'lac', 'gf20']))
open('summary.md', 'w').write('\n'.join(lines)); print('\n'.join(lines))
