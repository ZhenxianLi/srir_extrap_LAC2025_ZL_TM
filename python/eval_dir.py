"""Tom-style sharp beam + source directivity, 126 same-source pairs."""
import sys, os, json, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, srirx as S
from multiprocessing import Pool
from scipy.signal import butter, sosfiltfilt
SOFA = sys.argv[1]; OUT = sys.argv[2]
G = {}
BANDS = [125, 250, 500, 1000, 2000, 4000, 8000]

def init():
    ir, fs, src, lst = S.load_sofa(SOFA); G.update(ir=ir, fs=fs, src=src, lst=lst)

def fit_A(train):
    """Leave-one-source-out fit of rear attenuation A(f) per octave (same model as sw205g)."""
    ir, fs, src, lst = G['ir'], G['fs'], G['src'], G['lst']
    sos = {fc: butter(3, [fc / 2 ** .5, min(fc * 2 ** .5, fs / 2.1)], 'bp', fs=fs, output='sos') for fc in BANDS}
    th, lv, ss = [], [], []
    for k in train:
        v = lst[k] - src[k]; d = np.linalg.norm(v)
        w = ir[k, :, 0]; h = sosfiltfilt(butter(4, 2000, 'hp', fs=fs, output='sos'), w)
        a = np.abs(h); pk = np.argmax(a); t0 = int(np.argmax(a[:pk + 1] > a[pk] * 0.1))
        seg = w[max(t0 - 48, 0):t0 + 96]
        th.append(S.emis_angle(v / d)); ss.append(tuple(src[k]))
        lv.append([10 * np.log10(np.sum(sosfiltfilt(sos[fc], np.pad(seg, 2048)) ** 2) + 1e-20) for fc in BANDS] + 20 * np.log10(d))
    x = (1 - np.cos(np.array(th))) / 2; lv = np.array(lv); us = sorted(set(ss))
    X = np.zeros((len(x), len(us) + 1)); X[:, -1] = x
    for i, s_ in enumerate(ss): X[i, us.index(s_)] = 1
    A = np.array([np.linalg.lstsq(X, lv[:, b], rcond=None)[0][-1] for b in range(len(BANDS))])
    Ff = np.r_[20, BANDS, 24000]; Aa = np.r_[0, A, A[-1]]
    return np.minimum(Aa, 0), Ff

def prep_one(i):
    return S.prepare_orig(G['ir'][i], G['fs'], G['src'][i], G['lst'][i])

def run_pair(args):
    io, it, prep, Aloso = args
    ir, fs, src, lst = G['ir'], G['fs'], G['src'], G['lst']; tar = ir[it]
    po, pt = (src[io], lst[io]), (src[it], lst[it])
    meths = {'orig': lambda: ir[io],
             'lac': lambda: S.extrapolate(ir[io], prep, fs, po, pt, method='lac'),
             'tom_style_pwd': lambda: S.extrapolate_tomstyle(ir[io], prep, fs, po, pt, beam='pwd'),
             'tom_style_pwd_dir_prior': lambda: S.extrapolate_tomstyle(ir[io], prep, fs, po, pt, beam='pwd', directivity=(S.DIR_A, S.DIR_F)),
             'tom_style_pwd_dir_loso': lambda: S.extrapolate_tomstyle(ir[io], prep, fs, po, pt, beam='pwd', directivity=Aloso)}
    res = {}
    for k, f in meths.items():
        y = f()
        res[k] = dict(rms=S.rms_db_diff(y, tar), col=S.colouration(y, tar, fs), pwd=S.localisation(y, tar, fs), ds=0.0)
    return dict(io=int(io), it=int(it), res=res)

if __name__ == '__main__':
    t0 = time.time(); init(); M = G['ir'].shape[0]
    srcs = sorted(set(map(tuple, G['src'])))
    with Pool(4, initializer=init) as p:
        preps = p.map(prep_one, range(M))
        A = {s_: fit_A([k for k in range(M) if tuple(G['src'][k]) != s_]) for s_ in srcs}
        pairs = [(a, b, preps[a], A[tuple(G['src'][a])]) for a, b in itertools.permutations(range(M), 2)
                 if np.allclose(G['src'][a], G['src'][b])]
        out = p.map(run_pair, pairs, chunksize=2)
    json.dump(dict(methods=['orig', 'lac', 'tom_style_pwd', 'tom_style_pwd_dir_prior', 'tom_style_pwd_dir_loso'],
                   pairs=out, src=G['src'].tolist(), lst=G['lst'].tolist(), A_loso={str(k): v[0].tolist() for k, v in A.items()}), open(OUT, 'w'))
    print('done', time.time() - t0)
