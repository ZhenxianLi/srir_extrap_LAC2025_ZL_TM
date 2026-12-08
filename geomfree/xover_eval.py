"""Sweep crossover frequency for band-split geometry-free extrapolation on Arni (126 same-source pairs).
Usage: python3 xover_eval.py <arni.sofa>  -> xover_results.md"""
import sys, itertools, numpy as np
import gf_extrap as g
from scipy.stats import wilcoxon
IR, SP, LP, fs = g.load() if len(sys.argv) < 2 else (lambda f: (f, None))(None) or g.load()
IR = IR.transpose(0, 2, 1)[:, :int(0.3 * fs)]
B = [63, 125, 250, 500, 1000, 2000, 4000, 8000]
conds = {'orig': None, 'lac': None, 'gf20': None}
for fc in (125, 250, 500):
    for low in ('orig', 'ds'):
        conds[f'gf20|{fc}|low={low}'] = (fc, low, 'gf')
conds['lac|250|low=ds'] = (250, 'ds', 'lac')
res = {k: {'oct': [], 'env': [], 'loc': []} for k in conds}
for io, it in itertools.permutations(range(len(SP)), 2):
    if not np.allclose(SP[io], SP[it]): continue
    src = SP[io]; ref = IR[it]; dr = g.ds_time(src, LP[it], fs)
    for k, c in conds.items():
        if c is None:
            y, _ = g.extrapolate(IR[io], fs, src, LP[io], LP[it], {'orig': 'orig', 'lac': 'lac', 'gf20': 'gf'}[k], K=20)
        else:
            y, _ = g.extrapolate_xover(IR[io], fs, src, LP[io], LP[it], fc=c[0], low=c[1], K=20, high_method=c[2])
        res[k]['oct'].append(np.abs(g.octave_err(y, ref, fs, dr, bands=B)))
        res[k]['env'].append(g.env_err(y, ref, fs, dr)); res[k]['loc'].append(g.loc_err(y, ref, fs, dr))
O = {k: np.array(v['oct']) for k, v in res.items()}
L = ['## 倍频带 |dB| 误差（前 100 ms，W 通道，126 对均值）', '',
     '| 条件 | ' + ' | '.join(f'{b}' for b in B) + ' | env dB | loc deg |', '|---' * (len(B) + 3) + '|']
for k in conds:
    L.append(f'| {k} | ' + ' | '.join(f'{v:.2f}' for v in O[k].mean(0)) + f" | {np.mean(res[k]['env']):.2f} | {np.mean(res[k]['loc']):.1f} |")
for base in ('orig', 'lac'):
    L += ['', f'## 胜过 {base} 的点对比例（括号内：Wilcoxon p<0.05 且均值更差的频带标 ✗）', '',
          '| 条件 | ' + ' | '.join(f'{b}' for b in B) + ' |', '|---' * (len(B) + 1) + '|']
    for k in conds:
        if k == base: continue
        cells = []
        for j in range(len(B)):
            d = O[k][:, j] - O[base][:, j]
            p = wilcoxon(d).pvalue if np.any(d != 0) else 1.0
            mark = ' ✗' if (p < 0.05 and d.mean() > 0) else (' ✓' if (p < 0.05 and d.mean() < 0) else '')
            cells.append(f'{(d < 0).mean():.0%}{mark}')
        L.append(f'| {k} | ' + ' | '.join(cells) + ' |')
open('xover_results.md', 'w').write('\n'.join(L)); print('\n'.join(L))
