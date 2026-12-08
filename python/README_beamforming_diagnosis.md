# Why the 2026-beamforming branch did not reproduce Tom's beamforming results

Sprint report, 2026-12-08. Python port of the pipeline (`srirx.py`, no MATLAB in
the cloud box), evaluated on the Arni 6DoF set (50 % absorbers, order 4, first 1 s).

## Bugs / mismatches found in the branch

1. **Spherical-harmonic double normalisation** (`utils/beam_filter.m`,
   `FinalCode/steerAmbiSOFA.m`, `steerAmbiSOFA_maxre.m`): `legendre(n,x,'sch')`
   already includes `sqrt(2(n-m)!/(n+m)!)`; the code multiplies by the N3D `K`
   and `sqrt(2)` again, so every m≠0 term is wrongly scaled and the beam is
   distorted. **Fixed in this branch** (unnormalised `legendre` with the
   Condon–Shortley phase removed). Python check: the corrected SH is
   orthonormal to 2.5e-4 on a 2000-point grid.
2. **Branch moves the whole window, Tom moves only the beam.** The branch
   zeroes the full arrival window and re-inserts `(1-β)X + βX_beam`, i.e. the
   off-beam energy is either moved with the wrong rotation or deleted. Tom's
   version (per the student repo description) subtracts only the beam
   component, leaves the rest in place, uses one sharp beam (all order weights 1),
   moves the direct sound as a whole window, and has no subspace split.
3. **Data are SN3D, code assumes N3D** for steering (Arni comment: "ACN and SN3D").
   Changes the effective beam pattern; handled in the Python beams.
4. **LAC rotation uses yaw = Δaz, pitch = Δel with `rotateHOA_N3D`**: pitch
   about the fixed y axis has the opposite sign to elevation and is only
   right for arrivals in the x–z plane. Test: (30°,20°) with yaw 70 / pitch −30
   lands at (108.6°, 12.4°) instead of (100°, −10°). Replaced by the exact
   minimal rotation (`rot='between'`). Negligible effect on Arni (all positions
   at ~1.5 m height), but would matter for data with height changes (Treble10).
5. **Measured direct-sound DoA is unreliable when the loudspeaker faces away**
   (SourceView = −y). For 8 of 21 measurements the 5 kHz-high-passed "direct
   sound" DoA is >20° from the geometric direction (receivers 6–7 behind the
   speakers, and far-lateral pairs). This feeds the 30°-step alignment and the
   DS-time alignment, and is what Tom's 8331A directivity filters address.
   Directivity is **not** implemented here yet.

## Multi-position results (see `summary_50pct.md`, `summary_50pct_align.md`)

Metrics (not identical to Tom's): ΔRMS = |dB RMS(W) − dB RMS(W_target)|;
colouration = ERB-band binaural spectral difference in dB (KU100 HRIRs from
the submodule, pinv decoder) — a proxy, PBC-2 (`mckenzie2025`) is not
available here; localisation = L1 distance between area-weighted PWD maps
(3 kHz high-pass, first 300 ms).

Same source, receiver moves (126 pairs), relative to "orig" (no extrapolation):

| method | RMS | colouration | PWD map | beats LAC (col / PWD) |
|---|---|---|---|---|
| LAC (paper) | 0.91 | 0.95 | 0.83 | – |
| branch beamforming (β 0.8, σ 1.2) | 0.91 | 0.95 | 0.78 | 37 % / 63 % |
| branch + SH fix | 0.93 | 0.95 | 0.81 | 39 % / 63 % |
| Tom-style, sharp beam | 0.91 | 0.92 | 0.80 | 55 % / 71 % (p=2e-6) |
| Tom-style, max-rE beam | 0.93 | 0.93 | 0.80 | 52 % / 73 % (p=3e-8) |
| Tom-style, no beam (window carve-out only) | 0.85 | 0.91 | 0.82 | 62 % / 58 % |

Tom's email ratios (orig = 1): LAC 0.53 / 0.76 / 0.64, new 0.25 / 0.38 / 0.36.

## Conclusions

* The Tom-style structure (move only the beam part, keep the rest, no subspace)
  beats LAC consistently on the spatial metric and slightly on colouration;
  the branch structure hurts colouration. This is the main structural reason the
  branch did not reproduce Tom's trend.
* Even so, no variant gets close to Tom's improvement factors. Remaining
  candidates, in order: (a) source directivity (8331A DS shelf + 1st-order
  reflection shelves) — item 5 shows it matters on this dataset; (b) the
  metrics themselves (PBC-2 with smGL1=1, nOctSm=3; Tom's localisation model;
  his RMS definition) and his subset of positions; (c) 0.75 ms pre-window /
  3 ms windows interacting with 2nd-order ISM timing errors.
* Recommended next step: run `run_beamforming.m` in MATLAB with the SH fix and
  the Tom-style structure, plus `mckenzie2025` from AMT, on the same pair list,
  so the numbers are directly comparable to the email.

## Reproduce

```bash
pip install numpy scipy netCDF4 soundfile
git submodule update --init external/binaural_ambisonic_preprocessing   # HRIRs
python3 python/eval_all.py <path-to-50pct.sofa> results_50pct.json      # ~15 min, 4 cores
python3 python/summarize.py results_50pct.json
ALIGN_RUN=1 python3 python/eval_all.py <sofa> results_50pct_align.json  # same-source, fixed array alignment
```

## Update: + source directivity (11:43 UTC)

Directivity model from branch `claude/project-thread-sw205g` (off-axis dB =
A(f)·(1−cos θ)/2, linear-phase FIR D(θ_tar)/D(θ_orig) per moved arrival, emission
angle of image sources mirrored back to the real source). Added to the Tom-style
sharp-beam extrapolation (`directivity=` in `extrapolate_tomstyle`). Same 126
same-source pairs (`eval_dir.py`, `summary_50pct_dir.md`), relative to orig:

| method | RMS | colouration | PWD map | beats LAC (col / PWD) |
|---|---|---|---|---|
| LAC | 0.91 | 0.95 | 0.83 | – |
| Tom-style sharp beam | 0.91 | 0.92 | 0.80 | 55 % / 71 % |
| + directivity, prior A(f) (8331A-shaped) | **0.50** | **0.74** | **0.72** | 83 % / 66 % |
| + directivity, LOSO-fitted A(f) | 0.61 | 0.79 | 0.78 | 74 % / 61 % |

Directivity is the single largest missing ingredient: it halves the RMS error and
brings our new-method ratios to about where Tom's *LAC* column was (0.53 / 0.76 / 0.64).
Still far from Tom's 0.25 / 0.38 / 0.36; his LAC column alone (0.53 vs our 0.91 RMS)
suggests his metrics or pair set differ from ours, so the absolute gap cannot be
closed without his evaluation code (PBC-2 + his localisation model) — next step in MATLAB.
