"""Batch objective benchmark for SRIR extrapolation on Arni 6DoF.

Usage:
  python run_benchmark.py --sofa path/to/6DoF_..._enabled.sofa --out results/ [--same-source-only]
Adds rows (one per origin->target pair per method) to results/metrics.csv and plots
error vs extrapolation distance. Register new methods in srir_eval.baselines.METHODS
(or pass --methods module:function).
"""
import argparse, os, sys, importlib, itertools, csv
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from srir_eval.data_arni import Arni, ROOM_DIM
from srir_eval.metrics import evaluate
from srir_eval.baselines import METHODS
from srir_eval.methods_extra import EXTRA
METHODS.update(EXTRA)

A = None


def init(p):
    global A
    A = Arni(p)


def job(args):
    i, j, mnames = args
    a = A
    geom = dict(src_o=a.src[i], lis_o=a.lis[i], src_t=a.src[j], lis_t=a.lis[j],
                room_dim=ROOM_DIM, to_mic=a.to_mic)
    xo, xt = a.ir(i), a.ir(j)
    rel = np.linalg.norm((a.lis[j] - a.src[j]) - (a.lis[i] - a.src[i]))
    rows = []
    for mn in mnames:
        est = METHODS[mn](xo, a.fs, geom)
        m = evaluate(est, xt, a.fs, ds_dir_true=a.ds_dir(j))
        rows.append(dict(method=mn, orig=a.label(i), target=a.label(j),
                         same_source=int(i % 3 == j % 3),
                         rec_dist_m=round(float(np.linalg.norm(a.lis[j] - a.lis[i])), 3),
                         rel_dist_m=round(float(rel), 3), **m))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sofa", required=True)
    ap.add_argument("--out", default="results")
    ap.add_argument("--methods", default="no_extrap,lac",
                    help="comma list of names in METHODS, or module:function")
    ap.add_argument("--same-source-only", action="store_true")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    args = ap.parse_args()
    names = []
    for m in args.methods.split(","):
        if ":" in m:
            mod, fn = m.split(":"); METHODS[m] = getattr(importlib.import_module(mod), fn)
        names.append(m)
    os.makedirs(args.out, exist_ok=True)
    n = Arni(args.sofa).n
    pairs = [(i, j, names) for i, j in itertools.permutations(range(n), 2)
             if not args.same_source_only or i % 3 == j % 3]
    with Pool(args.jobs, initializer=init, initargs=(args.sofa,)) as p:
        rows = [r for rr in p.imap_unordered(job, pairs, chunksize=4) for r in rr]
    keys = list(rows[0].keys())
    with open(os.path.join(args.out, "metrics.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
    print(f"wrote {len(rows)} rows to {args.out}/metrics.csv")


if __name__ == "__main__":
    main()
