"""Band x distance SRIR extrapolation benchmark on REAL Treble10 (rir_hoa8, ACN/SN3D, 32 kHz).

Treble10 rir_hoa8 is hybrid-simulated: DG-FEM wave solver below 5 kHz, GA above, furnished rooms,
receivers on 0.5 m horizontal grids at heights 0.5 / 1.0 / 1.5 m, 5 sources per room.
Data are CC BY-NC-SA 4.0: keep data_dir OUTSIDE the repository, never commit it.

Usage (Windows paths fine):
    python treble10_real.py fetch   <raw_dir> [first_shard last_shard]   # hf_hub_download parquet shards
    python treble10_real.py extract <raw_dir> <data_dir> [Room1 Room2 ...] # -> data_dir/<Room>/{*.npy, meta.json}
    python treble10_real.py run     <data_dir> <Room> [npairs_per_dist] [nproc]
                                         # -> results_treble10/<Room>/{metrics_raw.json, pairs.json, checks.json}
    python summarize_real.py                                               # pooled tables over all rooms run

Checks done by `run` before any extrapolation (stored in checks.json, run aborts if they fail):
  * channel order / axes: intensity DOA of the direct sound vs known source direction (median error);
  * SH normalisation: per-order energy of the direct-sound plane wave relative to order 0
    (SN3D -> ~1 for every order, N3D -> 2n+1);
  * time zero: latency = t_onset - DirectPathLength/c; the room median is removed from every RIR.
"""
import sys, os, json, io, glob
import numpy as np
from scipy.signal import resample_poly
import sim_extrap as S

C = S.C
KEEP_S = 0.5          # seconds kept per RIR at native fs when extracting
MIN_SRC_DIST = 1.0    # pairs with either point closer than this to the source are skipped (as in sim)
METHODS = ('none', 'direct', 'sdm', 'sdm_eq', 'hybrid', 'gf20', 'gf20_x125', 'gf20_x250', 'gf20_x500', 'gf20_x250ds')


def parse_vec(s):
    return np.array(json.loads(s) if isinstance(s, str) else s, float)


# ---------------------------------------------------------------- data
def fetch(raw_dir, a=0, b=27):
    from huggingface_hub import hf_hub_download
    for i in range(a, b + 1):
        p = hf_hub_download('treble-technologies/Treble10-RIR', f'data/rir_hoa8-{i:05d}-of-00028.parquet',
                            repo_type='dataset', local_dir=raw_dir)
        print('have', p, flush=True)


def extract(raw_dir, data_dir, rooms):
    import pyarrow.parquet as pq
    import soundfile as sf
    files = sorted(glob.glob(os.path.join(raw_dir, 'data', 'rir_hoa8-*.parquet')))
    metas = {}
    for fn in files:
        f = pq.ParquetFile(fn)
        cols = [c for c in f.schema_arrow.names if c != 'audio']
        for rg in range(f.num_row_groups):
            t = f.read_row_group(rg, columns=cols)
            rr = t.column('Room').to_pylist()
            if rooms and not set(rr) & set(rooms):
                continue
            aud = f.read_row_group(rg, columns=['audio']).column('audio')
            rows = t.to_pylist()
            for k, m in enumerate(rows):
                room = m['Room']
                if rooms and room not in rooms:
                    continue
                d = os.path.join(data_dir, room); os.makedirs(d, exist_ok=True)
                name = f"{m['Source Label']}_{m['Receiver Label']}.npy"
                a = aud[k].as_py()
                x, fs = sf.read(io.BytesIO(a['bytes']), always_2d=True)
                np.save(os.path.join(d, name), x[: int(KEEP_S * fs)].T.astype(np.float32))
                m.update(file=name, fs=fs, nch=x.shape[1], nsamp=x.shape[0])
                metas.setdefault(room, []).append(m)
        print(os.path.basename(fn), {r: len(v) for r, v in metas.items()}, flush=True)
    for room, L in metas.items():
        json.dump(L, open(os.path.join(data_dir, room, 'meta.json'), 'w'), indent=0)
    print('extracted', {r: len(v) for r, v in metas.items()})


def onset(w, rel=0.3):
    """First local max above rel*max in the first 50 ms (argmax alone can pick a reflection)."""
    a = np.abs(w[: int(0.05 * S.FS)]); i = int(np.argmax(a > rel * a.max()))
    return i + int(np.argmax(a[i:i + 8]))


def load_raw(room_dir, m):
    x = np.load(os.path.join(room_dir, m['file'])).astype(float)
    fs = int(m['fs'])
    if fs != S.FS:
        x = resample_poly(x, S.FS, fs, axis=1)
    if x.shape[0] != S.NCH:
        raise ValueError(f'expected {S.NCH} channels, got {x.shape[0]}')
    return x


def align(x, latency_s):
    sh = int(round(latency_s * S.FS))
    x = np.roll(x, -sh, axis=1)
    if sh > 0:
        x[:, -sh:] = 0
    out = np.zeros((S.NCH, S.NLEN)); L = min(S.NLEN, x.shape[1]); out[:, :L] = x[:, :L]
    return out


# ---------------------------------------------------------------- checks
def conventions(room_dir, meta, n=40, seed=1):
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(meta))[:n]
    lats, doa, ordE = [], [], []
    for i in idx:
        m = meta[i]; x = load_raw(room_dir, m)
        d = float(m['Direct Path Length [m]'])
        n0 = onset(x[0]); lats.append(n0 / S.FS - d / C)
        v = m['src'] - m['rcv']; v /= np.linalg.norm(v)
        u = S.intensity_doa(x)[n0]
        doa.append(np.degrees(np.arccos(np.clip(u @ v, -1, 1))))
        seg = x[:, max(0, n0 - 3): n0 + 4]            # +-0.2 ms around the direct peak
        e = (seg ** 2).sum(1)
        ordE.append([e[k * k:(k + 1) ** 2].sum() / e[0] for k in range(S.ORDER + 1)])
    ordE = np.median(np.array(ordE), 0)
    sn3d = float(np.median(np.abs(10 * np.log10(ordE[1:]))))
    n3d = float(np.median(np.abs(10 * np.log10(ordE[1:] / (2 * np.arange(1, S.ORDER + 1) + 1)))))
    return dict(latency_ms_median=float(np.median(lats) * 1e3), latency_ms_iqr=[float(q * 1e3) for q in np.percentile(lats, [25, 75])],
                doa_err_deg_median=float(np.median(doa)), doa_err_deg_p90=float(np.percentile(doa, 90)),
                order_energy_rel_order0=[float(v) for v in ordE],
                dev_from_SN3D_dB=sn3d, dev_from_N3D_dB=n3d,
                normalisation='SN3D' if sn3d < n3d else 'N3D')


def direct_deficit(A, m):
    """Direct-sound level vs free-field 1/r (dB, un-normalised; the room median is subtracted later).
    Strongly negative => direct path shadowed by furniture (diffraction zone)."""
    d = float(m['Direct Path Length [m]']); n = int(round(d / C * S.FS))
    e = np.sum(A[0, max(0, n - 4): n + 5] ** 2)
    return 10 * np.log10(e + 1e-30) + 20 * np.log10(d)


# ---------------------------------------------------------------- run
def _pair(args):
    A0, A1, p0, p1, src = args
    out = {}
    Ad = S.extrap_direct(A0, p0, p1, src)
    As = S.extrap_sdm(A0, p0, p1)
    Ae = S.extrap_sdm_eq(As, A0)
    est = dict(none=A0, direct=Ad, sdm=As, sdm_eq=Ae, hybrid=S.extrap_hybrid(Ad, Ae),
               gf20=S.extrap_gf(A0, p0, p1, src))
    for fc in (125, 250, 500):
        est[f'gf20_x{fc}'] = S.extrap_gf_xover(A0, p0, p1, src, fc, 'orig')
    est['gf20_x250ds'] = S.extrap_gf_xover(A0, p0, p1, src, 250, 'ds')
    for k in METHODS:
        out[k] = {str(b): v for b, v in S.metrics(est[k], A1).items()}
    return out


def run(data_dir, room, npairs=30, nproc=6, seed=0):
    room_dir = os.path.join(data_dir, room)
    meta = json.load(open(os.path.join(room_dir, 'meta.json')))
    for m in meta:
        m['src'] = parse_vec(m['Source Position']); m['rcv'] = parse_vec(m['Receiver Position'])
    outdir = os.path.join('results_treble10', room); os.makedirs(outdir, exist_ok=True)

    chk = conventions(room_dir, meta)
    chk.update(room=room, n_rirs=len(meta), fs_native=int(meta[0]['fs']),
               T30=meta[0].get('Avg T30'), volume=meta[0].get('Room Volume [m³]'), desc=meta[0].get('Room Description'))
    print('[check]', json.dumps(chk), flush=True)
    json.dump(chk, open(os.path.join(outdir, 'checks.json'), 'w'), indent=1)
    if chk['doa_err_deg_median'] > 20 or chk['normalisation'] != 'SN3D' or abs(chk['latency_ms_median']) > 20:
        raise SystemExit('convention check FAILED, see checks.json (fix axes/normalisation/latency before running)')
    # Treble10 t=0 is source emission: measured latency is |median| < 0.015 ms in 9/10 rooms. Room4 (hallway,
    # many occluded direct paths) gives 0.47 ms only because the onset picker lands on a diffracted/reflected
    # arrival, so the latency is fixed at 0 (override with env LATENCY_MS) and the estimate kept as a check only.
    lat = float(os.environ.get('LATENCY_MS', '0')) / 1e3

    groups = {}
    for i, m in enumerate(meta):
        groups.setdefault((m['Source Label'], round(m['rcv'][2], 2)), []).append(i)
    cands = {0.5: [], 1.0: [], 1.5: []}
    for g, idx in groups.items():
        P = np.array([meta[i]['rcv'] for i in idx])
        for a in range(len(idx)):
            for b in range(len(idx)):
                if a == b: continue
                if min(np.linalg.norm(P[a] - meta[idx[a]]['src']), np.linalg.norm(P[b] - meta[idx[a]]['src'])) < MIN_SRC_DIST:
                    continue
                dh = np.linalg.norm(P[a, :2] - P[b, :2])
                for d in cands:
                    if abs(dh - d) < 0.05:   # axis-aligned grid steps only
                        cands[d].append((idx[a], idx[b]))
    print({d: len(v) for d, v in cands.items()}, 'candidate pairs', flush=True)

    rng = np.random.default_rng(seed)
    sel = {d: [C_[j] for j in rng.permutation(len(C_))[:npairs]] for d, C_ in cands.items()}
    need = sorted({i for L in sel.values() for p in L for i in p})
    cache = {i: align(load_raw(room_dir, meta[i]), lat) for i in need}
    defi = {i: direct_deficit(cache[i], meta[i]) for i in need}
    ref = np.median(list(defi.values()))
    defi = {i: float(v - ref) for i, v in defi.items()}

    jobs, keys = [], []
    for d, L in sel.items():
        for (i0, i1) in L:
            jobs.append((cache[i0], cache[i1], meta[i0]['rcv'], meta[i1]['rcv'], meta[i0]['src']))
            keys.append((d, i0, i1))
    if nproc > 1:
        from multiprocessing import Pool
        with Pool(nproc) as pool:
            outs = []
            for k, o in enumerate(pool.imap(_pair, jobs)):
                outs.append(o); print(f'{room} pair {k + 1}/{len(jobs)}', flush=True)
    else:
        outs = [_pair(j) for j in jobs]

    res = {str(d): {m: [] for m in METHODS} for d in cands}
    pairs = {str(d): [] for d in cands}
    for (d, i0, i1), o in zip(keys, outs):
        for m in METHODS:
            res[str(d)][m].append(o[m])
        pairs[str(d)].append(dict(o=meta[i0]['file'], t=meta[i1]['file'], src=meta[i0]['Source Label'],
                                  z=float(meta[i0]['rcv'][2]), deficit_o=defi[i0], deficit_t=defi[i1]))
    json.dump(res, open(os.path.join(outdir, 'metrics_raw.json'), 'w'))
    json.dump(pairs, open(os.path.join(outdir, 'pairs.json'), 'w'), indent=0)
    print('done', room)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'fetch':
        fetch(sys.argv[2], *map(int, sys.argv[3:5]))
    elif cmd == 'extract':
        extract(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        run(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 30,
            int(sys.argv[5]) if len(sys.argv) > 5 else 6)
