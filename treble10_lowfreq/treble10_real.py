"""Run the band x distance extrapolation benchmark on REAL Treble10 (rir_hoa8).

Usage (on a machine that can reach huggingface.co):
    python3 treble10_real.py fetch  <data_dir> [ROOM_NAME ...]   # stream rir_hoa8, keep chosen rooms (wav + meta.json)
    python3 treble10_real.py run    <data_dir> [npairs_per_dist]  # -> results_treble10/metrics_raw.json
    python3 analyse.py results_treble10

Treble10 card schema (viewer): audio, Room, Source Label, Source Position ("[x, y, z]" text),
Receiver Label, Receiver Position, Direct Path Length [m], ... Splits rir_mono / rir_6ch / rir_hoa8.
The full rir_hoa8 split is tens of GB, so fetch streams rows and keeps only the requested rooms
(default: first room seen). Data are CC BY-NC-SA 4.0: never commit data_dir.

Conventions that MUST be checked on first run (printed by `run`):
  * SH normalisation (SN3D vs N3D) and channel order: compare direct-sound intensity DOA with the
    known source direction; the script reports the median angle error.
  * time zero: estimated latency = t_direct - DirectPathLength/c is printed; it is removed before
    extrapolation so that t=0 is source emission (all methods assume this).
"""
import sys, os, json, io
import numpy as np
from scipy.signal import resample_poly
import sim_extrap as S

C = S.C


def parse_vec(s):
    return np.array(json.loads(s) if isinstance(s, str) else s, float)


def fetch(data_dir, rooms):
    from datasets import load_dataset, Audio
    import soundfile as sf
    os.makedirs(data_dir, exist_ok=True)
    ds = load_dataset('treble-technologies/Treble10-RIR', split='rir_hoa8', streaming=True)
    ds = ds.cast_column('audio', Audio(decode=False))
    meta, keep, done = [], set(rooms), set()
    for i, row in enumerate(ds):
        room = row['Room']
        if not keep:
            keep.add(room)
        if room not in keep:
            if done and done >= keep:
                break           # rows appear grouped by room; stop once our rooms are passed
            continue
        done.add(room)
        a = row['audio']
        x, fs = sf.read(io.BytesIO(a['bytes']), always_2d=True)
        fn = f'{len(meta):05d}.npy'
        np.save(os.path.join(data_dir, fn), x.T.astype(np.float32))
        m = {k: row[k] for k in row if k != 'audio'}
        m.update(file=fn, fs=fs, nch=x.shape[1])
        meta.append(m)
        if len(meta) % 20 == 0:
            print('kept', len(meta), 'rows', room, x.shape, fs, flush=True)
    json.dump(meta, open(os.path.join(data_dir, 'meta.json'), 'w'), default=str, indent=0)
    print('saved', len(meta), 'rows from rooms', sorted(done))


def load_rir(data_dir, m, latency_s=None):
    x = np.load(os.path.join(data_dir, m['file'])).astype(float)
    fs = int(m['fs'])
    if fs != S.FS:
        x = resample_poly(x, S.FS, fs, axis=1)
    if x.shape[0] != S.NCH:
        raise ValueError(f'expected {S.NCH} channels, got {x.shape[0]}')
    d = float(m['Direct Path Length [m]'])
    n_ds = int(np.argmax(np.abs(x[0, : int(0.2 * S.FS)])))
    lat = n_ds / S.FS - d / C
    if latency_s is None:
        latency_s = lat
    sh = int(round(latency_s * S.FS))
    x = np.roll(x, -sh, axis=1)
    if sh > 0:
        x[:, -sh:] = 0
    out = np.zeros((S.NCH, S.NLEN)); L = min(S.NLEN, x.shape[1]); out[:, :L] = x[:, :L]
    return out, lat


def run(data_dir, npairs=30, seed=0):
    meta = json.load(open(os.path.join(data_dir, 'meta.json')))
    rng = np.random.default_rng(seed)
    for m in meta:
        m['src'] = parse_vec(m['Source Position']); m['rcv'] = parse_vec(m['Receiver Position'])
    groups = {}
    for i, m in enumerate(meta):
        groups.setdefault((m['Room'], m['Source Label'], round(m['rcv'][2], 2)), []).append(i)
    # candidate pairs by horizontal distance
    cands = {0.5: [], 1.0: [], 1.5: []}
    for g, idx in groups.items():
        P = np.array([meta[i]['rcv'] for i in idx])
        for a in range(len(idx)):
            for b in range(len(idx)):
                if a == b: continue
                dh = np.linalg.norm(P[a, :2] - P[b, :2])
                for d in cands:
                    if abs(dh - d) < 0.05:   # axis-aligned steps (diagonals give 0.71 / 1.41)
                        cands[d].append((idx[a], idx[b]))
    print({d: len(v) for d, v in cands.items()}, 'candidate pairs')
    cache, lats, doaerr = {}, [], []

    def get(i):
        if i not in cache:
            A, lat = load_rir(data_dir, meta[i]); lats.append(lat)
            w, n = S.direct_window(A); u = S.intensity_doa(A)[n]
            v = meta[i]['src'] - meta[i]['rcv']
            doaerr.append(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(v), -1, 1))))
            cache[i] = A
        return cache[i]

    res = {}
    for d, C_ in cands.items():
        res[d] = {k: [] for k in ('none', 'direct', 'sdm', 'sdm_eq', 'hybrid', 'gf20')}
        sel = rng.permutation(len(C_))[:npairs]
        for k, j in enumerate(sel):
            i0, i1 = C_[j]
            A0, A1 = get(i0), get(i1)
            p0, p1, src = meta[i0]['rcv'], meta[i1]['rcv'], meta[i0]['src']
            Ad = S.extrap_direct(A0, p0, p1, src)
            As = S.extrap_sdm(A0, p0, p1)
            Ae = S.extrap_sdm_eq(As, A0)
            Ah = S.extrap_hybrid(Ad, Ae)
            Ag = S.extrap_gf(A0, p0, p1, src)
            for name, E in (('none', A0), ('direct', Ad), ('sdm', As), ('sdm_eq', Ae), ('hybrid', Ah), ('gf20', Ag)):
                res[d][name].append(S.metrics(E, A1))
            print(f'd={d} pair {k + 1}/{len(sel)}', flush=True)
        if len(doaerr) > 3:
            print(f'[check] direct-sound DOA error median {np.median(doaerr):.1f} deg '
                  f'(>20 deg => SH convention / axis mismatch); latency median {np.median(lats) * 1e3:.2f} ms')
    os.makedirs('results_treble10', exist_ok=True)
    json.dump({str(d): {m: [{str(b): v for b, v in r.items()} for r in L] for m, L in dd.items()}
               for d, dd in res.items()}, open('results_treble10/metrics_raw.json', 'w'))
    json.dump(dict(doa_err_deg_median=float(np.median(doaerr)), latency_ms_median=float(np.median(lats) * 1e3),
                   rooms=sorted({m['Room'] for m in meta})), open('results_treble10/checks.json', 'w'))


if __name__ == '__main__':
    cmd, data_dir = sys.argv[1], sys.argv[2]
    if cmd == 'fetch':
        fetch(data_dir, sys.argv[3:])
    else:
        run(data_dir, int(sys.argv[3]) if len(sys.argv) > 3 else 30)
