import json, sys, numpy as np
from scipy.stats import wilcoxon
d = json.load(open(sys.argv[1]))
src = np.array(d['src']); M = d['methods']; P = d['pairs']
def table(pairs, title):
    print(f'\n### {title}  (n={len(pairs)} pairs)\n')
    print('| method | ΔRMS dB | colouration dB | PWD-map L1 | DS DoA err ° | rel. to orig (RMS/col/PWD) | beats LAC on col / PWD |')
    print('|---|---|---|---|---|---|---|')
    A = {m: {k: np.array([p['res'][m][k] for p in pairs]) for k in ['rms','col','pwd','ds']} for m in M}
    for m in M:
        a = A[m]; o = A['orig']; l = A['lac']
        rel = '/'.join(f"{a[k].mean()/o[k].mean():.2f}" for k in ['rms','col','pwd'])
        if m in ('orig','lac'):
            beat = '–'
        else:
            def b(k):
                w = np.mean(a[k] < l[k]); pv = wilcoxon(a[k], l[k]).pvalue
                return f"{100*w:.0f}% (p={pv:.1g})"
            beat = b('col') + ' / ' + b('pwd')
        print(f"| {m} | {a['rms'].mean():.2f} | {a['col'].mean():.2f} | {a['pwd'].mean():.3f} | {np.median(a['ds']):.1f} (median) | {rel} | {beat} |")
table(P, 'All ordered pairs (source and/or receiver change)')
same = [p for p in P if np.allclose(src[p['io']], src[p['it']])]
table(same, 'Same source, receiver moves (6DoF listener)')
