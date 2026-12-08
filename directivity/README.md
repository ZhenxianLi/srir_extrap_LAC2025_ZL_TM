# Source-directivity correction for LAC-25 SRIR extrapolation / 声源指向性修正

**Branch:** `claude/project-thread-sw205g` (from `2026-beamforming`). Python, no MATLAB needed.

## What / 做了什么
LAC-25 moves every arrival (direct sound + image sources up to order 2) to the target
position with only a rotation and a 1/r gain. The loudspeaker radiates differently in
different directions, so when the emission angle changes (e.g. listener moves from in
front of the speaker to behind it) the extrapolated direct sound/early reflections keep
the *on-axis* spectrum. Here each arrival gets an extra linear-phase FIR
`H(f) = D(θ_tar, f) / D(θ_orig, f)` where θ is the angle between the source's view
vector and the ray leaving the source (for image sources the ray is mirrored back to
the real source).

LAC-25 只对每个到达做旋转和 1/r 增益。这里额外对每个到达（直达声与 2 阶以内镜像源）
施加 `D(θ_目标,f)/D(θ_原始,f)` 的线性相位 FIR，θ 为出射方向与声源朝向的夹角。

## Source orientation / 声源朝向
The SOFA file stores one `SourceView = (0,-1,0)` for all three sources.
`check_orientation.py` verifies it against the data: direct-sound level (×distance)
drops by 25–30 dB at 8 kHz and ~12 dB at 1 kHz for listeners behind the speaker
(θ > 110°), and much less at low frequency — consistent with a front-facing (−y) monitor.

## Directivity models / 指向性模型
`off-axis dB = A(f)·((1−cos θ)/2)`
* **prior** – hand-set A(f) shaped like a coaxial Genelec 8331A-class monitor
  (≈−1 dB rear at 100 Hz to −16…−22 dB above 6 kHz). Parametric, *not* measured data.
* **LOSO-fitted** – A(f) per octave band fitted from direct-sound levels of the *other
  two* sources (leave-one-source-out), so the test source is never used for fitting.
  Fitted rear attenuation ≈ −2…−5 dB @125 Hz, −12 dB @1 kHz, −18 dB @2 kHz, −30 dB @8 kHz
  (more directional than the prior).

## Setup / 实验设置
Arni 6DoF SRIR (50 % absorbers, 4th-order SN3D/ACN Eigenmike), all 126 ordered
same-source listener pairs (3 sources × 7×6). Simplified port: no subspace
decomposition, no beamforming, no direction counter-rotation; onset-delay alignment kept.
Metrics vs. target SRIR (W channel unless stated): mean |octave-band level error|
125 Hz–8 kHz for the direct sound (3 ms window) and early part (0–50 ms); spatial:
mean |error| of the 2–8 kHz early (0–20 ms) energy map on 64 directions (mean removed).
These are not Tom's RMS/colouration/localisation metrics (`mckenzie2025` is not public).

## Results / 结果  (`results/summary.md`)
| Subset | Method | Direct-sound err (dB) | Early err (dB) |
|---|---|---|---|
| all (126) | LAC | 6.32 | 2.94 |
| | + directivity prior | 3.43 | 2.29 |
| | + directivity LOSO-fitted | **2.62** | **2.16** |
| front→side/rear (16) | Original, no extrap. | – | 3.57 |
| | LAC | 11.85 | 5.26 |
| | + directivity prior | 5.73 | 3.01 |
| | + directivity LOSO-fitted | **4.42** | **2.88** |

In front→rear moves plain LAC is *worse than not extrapolating at all* in the early part
(5.26 vs 3.57 dB) because it keeps the bright on-axis spectrum; the correction removes
that. Improvement over LAC: 97 % of all pairs (direct sound), 100 % of front→rear pairs.
The HF spatial-map error barely changes (directivity is a spectral, not a directional, fix).

## Run
```
pip install numpy scipy h5py matplotlib
python3 check_orientation.py <arni.sofa>
python3 extrap_dir.py <arni.sofa> results
python3 summarize.py results/results.json results
```
