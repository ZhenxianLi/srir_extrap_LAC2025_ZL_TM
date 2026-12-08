"""Multi-position evaluation of LAC vs beamforming variants on the Arni 6DoF set."""
import sys, json, time, itertools, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, srirx as S
from multiprocessing import Pool

SOFA = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/data/sofa/50pct.sofa'
OUT = sys.argv[2] if len(sys.argv) > 2 else 'results_50pct.json'
METHODS_FULL = {
    'orig': None,
    'lac': dict(method='lac'),
    'lac_rotfix': dict(method='lac', rot='between'),
    'bf_branch': dict(method='bf_branch', bf_variant='branch', beta=0.8, sigma=1.2),
    'bf_branch_fixsh': dict(method='bf_branch', bf_variant='fixsh', beta=0.8, sigma=1.2),
    'bf_sub_maxre': dict(method='bf_sub', bf_variant='maxre', beta=1.0, bf_ds=False),
    'bf_sub_pwd': dict(method='bf_sub', bf_variant='pwd', beta=1.0, bf_ds=False),
    'bf_sub_maxre_rotfix': dict(method='bf_sub', bf_variant='maxre', beta=1.0, bf_ds=False, rot='between'),
    'tom_style_pwd': ('tom', dict(beam='pwd')),
    'tom_style_maxre': ('tom', dict(beam='maxre')),
    'tom_style_nobeam': ('tom', dict(beam=None)),
}
METHODS_ALIGN = {
    'orig': None,
    'lac': dict(method='lac'),
    'lac_fixedalign': dict(method='lac', fixed_align=90.0),
    'tom_style_pwd': ('tom', dict(beam='pwd')),
    'tom_style_pwd_fixedalign': ('tom', dict(beam='pwd', fixed_align=90.0)),
    'tom_style_nobeam_fixedalign': ('tom', dict(beam=None, fixed_align=90.0)),
}
METHODS = METHODS_ALIGN if os.environ.get('ALIGN_RUN') else METHODS_FULL
SAME_SRC_ONLY = bool(os.environ.get('ALIGN_RUN'))
G = {}

def init():
    ir, fs, src, lst = S.load_sofa(SOFA)
    G.update(ir=ir, fs=fs, src=src, lst=lst)

def prep_one(i):
    return S.prepare_orig(G['ir'][i], G['fs'], G['src'][i], G['lst'][i])

def run_pair(args):
    io, it, prep = args
    ir, fs, src, lst = G['ir'], G['fs'], G['src'], G['lst']
    tar = ir[it]
    ds_t = S.ds_doa(tar, fs)
    res = {}
    for name, kw in METHODS.items():
        if kw is None:
            y = ir[io]
        elif isinstance(kw, tuple):
            y = S.extrapolate_tomstyle(ir[io], prep, fs, (src[io], lst[io]), (src[it], lst[it]), **kw[1])
        else:
            y = S.extrapolate(ir[io], prep, fs, (src[io], lst[io]), (src[it], lst[it]), **kw)
        res[name] = dict(rms=S.rms_db_diff(y, tar), col=S.colouration(y, tar, fs),
                         pwd=S.localisation(y, tar, fs), ds=S.great_circle(S.ds_doa(y, fs), ds_t))
    return dict(io=int(io), it=int(it), res=res)

if __name__ == '__main__':
    t0 = time.time()
    init()
    M = G['ir'].shape[0]
    with Pool(4, initializer=init) as p:
        preps = p.map(prep_one, range(M))
        print('prep done', time.time() - t0, flush=True)
        pairs = [(a, b, preps[a]) for a, b in itertools.permutations(range(M), 2)
                 if not SAME_SRC_ONLY or np.allclose(G['src'][a], G['src'][b])]
        out = []
        for k, r in enumerate(p.imap(run_pair, pairs, chunksize=2)):
            out.append(r)
            if k % 20 == 0: print(k, time.time() - t0, flush=True)
    json.dump(dict(methods=list(METHODS), pairs=out, src=G['src'].tolist(), lst=G['lst'].tolist()), open(OUT, 'w'))
    print('done', time.time() - t0)
