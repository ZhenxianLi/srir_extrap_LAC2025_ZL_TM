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
