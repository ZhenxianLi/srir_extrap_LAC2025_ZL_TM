"""Loader for the Arni 6DoF eigenmike SH SOFA set (21 = 7 receivers x 3 sources, 4th-order ACN/SN3D, 48 kHz).
Flat index follows the MATLAB code: idx = (rec-1)*3 + src  (1-based rec/src)."""
import h5py, numpy as np

ROOM_DIM = np.array([7.87, 5.75, 2.91])


class Arni:
    def __init__(self, path):
        f = h5py.File(path, "r")
        self.f = f
        self.fs = float(f["Data.SamplingRate"][0])
        self.src = np.array(f["SourcePosition"])
        self.lis = np.array(f["ListenerPosition"])
        self.n = self.src.shape[0]
        self._cache = {}

    def ir(self, i, nsamp=48000):
        if i not in self._cache:
            self._cache[i] = np.array(self.f["Data.IR"][i, :, :nsamp]).T  # T x 25
        return self._cache[i]

    def label(self, i):
        return f"S{i % 3 + 1}R{i // 3 + 1}"

    # The eigenmike faces ListenerView = +y, so mic-frame azimuth = room azimuth - 90 deg
    # (checked: intensity-vector DoA of the direct sound matches geometry within ~5 deg
    # at 18/21 positions after this rotation). R_ROOM2MIC maps room vectors to mic frame.
    R_ROOM2MIC = np.array([[0., 1, 0], [-1, 0, 0], [0, 0, 1]])

    def to_mic(self, v):
        return v @ self.R_ROOM2MIC.T

    def ds_dir(self, i):
        """Geometric direct-sound direction in the microphone (SH) frame."""
        v = self.to_mic(self.src[i] - self.lis[i])
        return v / np.linalg.norm(v)
