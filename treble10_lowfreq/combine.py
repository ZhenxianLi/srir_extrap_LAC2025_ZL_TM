"""Pool rooms: median W-NMSE and |dL| per (distance, band, method); improvement vs 'none'."""
import json, numpy as np
rooms = {'A 7.9x5.8x2.9 b=.85': 'results', 'B 5.2x4.1x2.7 b=.90': 'results_roomB', 'C 11.5x8.3x3.4 b=.80': 'results_roomC'}
R = {k: json.load(open(v + '/metrics_raw.json')) for k, v in rooms.items()}
r0 = next(iter(R.values()))
dists = list(r0); methods = list(r0[dists[0]]); bands = list(r0[dists[0]][methods[0]][0])
L = ['Pooled over 3 simulated rooms (SIMULATED shoebox ISM, NOT Treble10). Median over all pairs.\n']
for key, f, title in (('nmse_w', lambda x: x, 'W-channel band NMSE (dB, lower=better, 0 dB = error as large as signal)'),
                      ('dL', abs, '|band level error| (dB)')):
    L.append(f'\n### {title}\n\n| dist m | method | ' + ' | '.join(bands) + ' |\n|' + '---|' * (len(bands) + 2))
    for d in dists:
        for m in methods:
            v = np.array([[f(p[b][key]) for b in bands] for r in R.values() for p in r[d][m]])
            L.append(f'| {d} | {m} | ' + ' | '.join(f'{x:.1f}' for x in np.median(v, 0)) + ' |')
# win rate vs none on nmse_w
L.append('\n### Share of pairs where method beats no-extrapolation (W NMSE), %\n\n| dist m | method | ' + ' | '.join(bands) + ' |\n|' + '---|' * (len(bands) + 2))
for d in dists:
    base = np.array([[p[b]['nmse_w'] for b in bands] for r in R.values() for p in r[d]['none']])
    for m in methods:
        if m == 'none': continue
        v = np.array([[p[b]['nmse_w'] for b in bands] for r in R.values() for p in r[d][m]])
        L.append(f'| {d} | {m} | ' + ' | '.join(f'{x:.0f}' for x in 100 * (v < base).mean(0)) + ' |')
n = sum(len(r[dists[0]]['none']) for r in R.values())
L.append(f'\nn = {n} pairs per distance ({n // len(R)} per room).')
open('summary_pooled.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
