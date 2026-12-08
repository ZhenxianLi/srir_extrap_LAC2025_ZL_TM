import h5py, numpy as np
PATH = '/home/claude/data/arni.sofa'
def load(nsamp=32768):
    f = h5py.File(PATH, 'r')
    ir = f['Data.IR'][:, :, :nsamp]          # (21, 25, T) SN3D ACN
    return ir, f['SourcePosition'][:], f['ListenerPosition'][:], float(f['Data.SamplingRate'][0])
