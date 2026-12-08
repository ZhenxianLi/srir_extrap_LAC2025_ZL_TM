"""Extract + run every Treble10 room whose parquet shards are all downloaded and that has no results yet.
    python run_all_rooms.py <raw_dir> <data_dir> [npairs] [nproc]
A room counts as complete when a later shard starts with another room, or all 28 shards are present."""
import sys, os, glob, subprocess
import pyarrow.parquet as pq

raw, data = sys.argv[1], sys.argv[2]
npairs = sys.argv[3] if len(sys.argv) > 3 else '60'
nproc = sys.argv[4] if len(sys.argv) > 4 else '7'
files = sorted(glob.glob(os.path.join(raw, 'data', 'rir_hoa8-*.parquet')))
idx = [int(os.path.basename(f)[9:14]) for f in files]
contiguous = [f for k, f in zip(range(len(files)), files) if idx[k] == k]
order = []
for f in contiguous:
    for r in pq.ParquetFile(f).read(columns=['Room']).column(0).to_pylist():
        if not order or order[-1] != r:
            order.append(r)
complete = order if len(contiguous) == 28 else order[:-1]
py = sys.executable
for room in complete:
    if os.path.exists(os.path.join('results_treble10', room, 'metrics_raw.json')):
        continue
    if not os.path.exists(os.path.join(data, room, 'meta.json')):
        subprocess.run([py, 'treble10_real.py', 'extract', raw, data, room], check=True)
    subprocess.run([py, 'treble10_real.py', 'run', data, room, npairs, nproc], check=True)
    subprocess.run([py, 'analyse.py', f'results_treble10/{room}'], check=True, stdout=subprocess.DEVNULL)
print('complete rooms:', complete)
