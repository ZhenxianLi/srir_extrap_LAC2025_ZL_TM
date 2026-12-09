"""Pool REAL Treble10 results over rooms -> results_treble10/summary.md (+ per-room table).

Tables: W-NMSE median, |dL| median, share of pairs beating no-extrapolation, all per distance x octave
band; the same for the 'shadowed' subset (direct path of origin or target >= 6 dB below the room's
median 1/r-normalised direct level => furniture diffraction zone) vs the clear subset; crossover check.
"""
import json, glob, os, sys
import numpy as np

R = 'results_treble10'
rooms = sorted(os.path.basename(os.path.dirname(p)) for p in glob.glob(f'{R}/*/metrics_raw.json'))
rooms = sorted(rooms, key=lambda r: int(r[4:]) if r[4:].isdigit() else 99)
D = {r: json.load(open(f'{R}/{r}/metrics_raw.json')) for r in rooms}
P = {r: json.load(open(f'{R}/{r}/pairs.json')) for r in rooms}
K = {r: json.load(open(f'{R}/{r}/checks.json')) for r in rooms}
r0 = D[rooms[0]]
dists = list(r0); methods = list(r0[dists[0]]); bands = list(r0[dists[0]][methods[0]][0])
SHADOW_DB = -6.0


def arr(d, m, key, f=lambda x: x, mask=None):
    v, s = [], []
    for r in rooms:
        for p, pr in zip(D[r][d][m], P[r][d]):
            sh = min(pr['deficit_o'], pr['deficit_t']) <= SHADOW_DB
            if mask is None or mask == sh:
                v.append([f(p[b][key]) for b in bands])
    return np.array(v)


def hdr(title):
    return [f'\n### {title}\n', '| dist m | method | ' + ' | '.join(bands) + ' |', '|' + '---|' * (len(bands) + 2)]


def tables(mask, label, meths=methods):
    L = []
    L += hdr(f'W-channel band NMSE, median dB (lower = better; 0 dB = error as large as signal){label}')
    for d in dists:
        for m in meths:
            v = arr(d, m, 'nmse_w', mask=mask)
            L.append(f'| {d} | {m} | ' + ' | '.join(f'{x:.1f}' for x in np.median(v, 0)) + ' |')
    L += hdr(f'|band level error| over 0.3 s, median dB{label}')
    for d in dists:
        for m in meths:
            v = arr(d, m, 'dL', abs, mask=mask)
            L.append(f'| {d} | {m} | ' + ' | '.join(f'{x:.1f}' for x in np.median(v, 0)) + ' |')
    L += hdr(f'Share of pairs beating no-extrapolation on W-NMSE, %{label}')
    for d in dists:
        base = arr(d, 'none', 'nmse_w', mask=mask)
        for m in meths:
            if m == 'none': continue
            v = arr(d, m, 'nmse_w', mask=mask)
            L.append(f'| {d} | {m} | ' + ' | '.join(f'{x:.0f}' for x in 100 * (v < base).mean(0)) + ' |')
    L.append('\nn per distance: ' + ', '.join(f'{d} m: {len(arr(d, "none", "nmse_w", mask=mask))}' for d in dists))
    return L


L = [f'# Treble10 rir_hoa8 (REAL data) — SRIR extrapolation error by octave band and distance\n',
     f'Rooms: {", ".join(rooms)}. Pairs: same source, same height, axis-aligned grid steps; both points >= 1 m from source. '
     'All metrics on 0.3 s at 16 kHz, octave bands zero-phase Butterworth. Medians pooled over rooms.\n',
     '\n## Rooms and convention checks\n',
     '| room | type | V m³ | T30 s | f_Schroeder Hz | latency ms | DS DOA err ° | normalisation | shadowed pairs % |',
     '|---|---|---|---|---|---|---|---|---|']
for r in rooms:
    k = K[r]
    try:
        V = float(k['volume']); T = float(k['T30']); fs_ = 2000 * np.sqrt(T / V)
    except Exception:
        V = T = fs_ = float('nan')
    sh = np.mean([min(p['deficit_o'], p['deficit_t']) <= SHADOW_DB for d in dists for p in P[r][d]]) * 100
    L.append(f"| {r} | {k.get('desc')} | {V:.0f} | {T:.2f} | {fs_:.0f} | {k['latency_ms_median']:.3f} | "
             f"{k['doa_err_deg_median']:.1f} | {k['normalisation']} ({k['dev_from_SN3D_dB']:.1f} dB off SN3D) | {sh:.0f} |")
L += ['\n## All pairs'] + tables(None, '')
core = ['none', 'direct', 'sdm', 'sdm_eq', 'gf20', 'gf20_x125', 'gf20_x250']
L += [f'\n## Diffraction zone: direct path of origin or target shadowed (>= {-SHADOW_DB:.0f} dB below 1/r)'] + tables(True, ' — shadowed', core)
L += ['\n## Clear line of sight (both points)'] + tables(False, ' — clear', core)

# per-room 63/125 Hz at 0.5 m
L += ['\n## Per room, 0.5 m, W-NMSE median at 63 / 125 / 250 Hz (none | sdm_eq | gf20 | gf20_x125)\n',
      '| room | none | sdm_eq | gf20 | gf20_x125 |', '|---|---|---|---|---|']
for r in rooms:
    cells = []
    for m in ('none', 'sdm_eq', 'gf20', 'gf20_x125'):
        v = np.median(np.array([[p[b]['nmse_w'] for b in bands[:3]] for p in D[r]['0.5'][m]]), 0)
        cells.append(' / '.join(f'{x:.1f}' for x in v))
    L.append(f'| {r} | ' + ' | '.join(cells) + ' |')
open(f'{R}/summary.md', 'w', encoding='utf8').write('\n'.join(L) + '\n')
print('\n'.join(L))


# ---------------------------------------------------------------- extra analyses (coordinator questions)
def fschroeder(r):
    try:
        return 2000 * np.sqrt(float(K[r]['T30']) / float(K[r]['volume']))
    except Exception:
        return float('nan')


FS_R = {r: fschroeder(r) for r in rooms}
X = []
X += ['\n## Q1: >= 1 kHz, does geometry-free extrapolation beat no-extrapolation in every room?\n',
      'Share of pairs where W-NMSE is lower than `none` (%), pooled over 1k/2k/4k bands; and median NMSE gain (dB, none minus method).\n',
      '| room | f_S Hz | gf20 0.5 m | gf20 1.0 m | gf20 1.5 m | gain 0.5 / 1.0 / 1.5 dB | gf20_x125 0.5 m |', '|---|---|---|---|---|---|---|']
hb = [b for b in bands if int(b) >= 1000]
for r in rooms:
    cells, gains = [], []
    for d in dists:
        n = np.array([[p[b]['nmse_w'] for b in hb] for p in D[r][d]['none']])
        g = np.array([[p[b]['nmse_w'] for b in hb] for p in D[r][d]['gf20']])
        cells.append(f'{100 * (g < n).mean():.0f}'); gains.append(f'{np.median(n - g):.1f}')
    n = np.array([[p[b]['nmse_w'] for b in hb] for p in D[r]['0.5']['none']])
    x = np.array([[p[b]['nmse_w'] for b in hb] for p in D[r]['0.5']['gf20_x125']])
    X.append(f'| {r} | {FS_R[r]:.0f} | ' + ' | '.join(cells) + ' | ' + ' / '.join(gains) + f' | {100 * (x < n).mean():.0f} |')


def pool(rs, d, m, b, key='nmse_w'):
    return np.array([p[b][key] for r in rs for p in D[r][d][m]])


X += ['\n## Q2: low frequencies relative to each room\'s Schroeder frequency\n',
      'Every room has f_S = 180-450 Hz, so 63 and 125 Hz are always in the modal region. Rooms are split into '
      'f_S < 250 Hz (larger / drier: ' + ', '.join(r for r in rooms if FS_R[r] < 250) + ') and f_S >= 250 Hz (small / reverberant: '
      + ', '.join(r for r in rooms if FS_R[r] >= 250) + '). Cells: median W-NMSE dB (share of pairs beating `none`, %).\n']
ML = ['none', 'sdm_eq', 'gf20', 'gf20_x125', 'gf20_x250']
for grp, rs in (('f_S < 250 Hz', [r for r in rooms if FS_R[r] < 250]), ('f_S >= 250 Hz', [r for r in rooms if FS_R[r] >= 250])):
    X += [f'\n### {grp}\n', '| dist | band | ' + ' | '.join(ML) + ' |', '|' + '---|' * (len(ML) + 2)]
    for d in dists:
        for b in ('63', '125', '250'):
            base = pool(rs, d, 'none', b)
            cells = []
            for m in ML:
                v = pool(rs, d, m, b)
                cells.append(f'{np.median(v):.1f}' + ('' if m == 'none' else f' ({100 * (v < base).mean():.0f})'))
            X.append(f'| {d} | {b} | ' + ' | '.join(cells) + ' |')
# band below vs above room's f_S, pooled over all bands
X += ['\n### All bands, labelled per room as modal (band centre < f_S) or diffuse (>= f_S)\n',
      'Share of pairs beating `none` (%), pooled over bands and distances.\n',
      '| region | n | ' + ' | '.join(ML[1:]) + ' |', '|' + '---|' * (len(ML) + 1)]
for lab, cond in (('modal', lambda fc, fs: fc < fs), ('diffuse', lambda fc, fs: fc >= fs)):
    wins = {m: [] for m in ML[1:]}; n = 0
    for r in rooms:
        for b in bands:
            if not cond(int(b), FS_R[r]): continue
            for d in dists:
                base = np.array([p[b]['nmse_w'] for p in D[r][d]['none']]); n += len(base)
                for m in ML[1:]:
                    wins[m] += list(np.array([p[b]['nmse_w'] for p in D[r][d][m]]) < base)
    X.append(f'| {lab} | {n} | ' + ' | '.join(f'{100 * np.mean(wins[m]):.0f}' for m in ML[1:]) + ' |')

X += ['\n## Q3: diffraction zone (direct path shadowed by furniture) vs clear line of sight\n',
      'Median W-NMSE dB and median |band level error| dB of `none` and `gf20_x125`; shadowed = origin or target direct sound >= 6 dB below 1/r.\n',
      '| dist | subset | n | NMSE none 63/125/250/1k/4k | NMSE gf20_x125 | abs dL none | abs dL gf20_x125 |', '|---|---|---|---|---|---|---|']
SB = ['63', '125', '250', '1000', '4000']
for d in dists:
    for lab, mask in (('clear', False), ('shadowed', True)):
        a = arr(d, 'none', 'nmse_w', mask=mask); g = arr(d, 'gf20_x125', 'nmse_w', mask=mask)
        la = arr(d, 'none', 'dL', abs, mask=mask); lg = arr(d, 'gf20_x125', 'dL', abs, mask=mask)
        ix = [bands.index(b) for b in SB]
        f = lambda v: ' / '.join(f'{x:.1f}' for x in np.median(v, 0)[ix])
        X.append(f'| {d} | {lab} | {len(a)} | {f(a)} | {f(g)} | {f(la)} | {f(lg)} |')
open(f'{R}/summary.md', 'a', encoding='utf8').write('\n'.join(X) + '\n')
print('\n'.join(X))
