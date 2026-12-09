# MATLAB reproduction of Tom's August 2025 table / 用 MATLAB 复现 Tom 2025-08 的对比表

Date: 2026-12-10. Data: Arni 6DoF SRIRs, 50 % absorbers, 4th order, 21 measurements
(3 loudspeakers x 7 receivers), all 420 ordered position pairs.

## Result in one paragraph / 一段话结论

Tom's own code (`extrapolate_srir_180526`, all flags on: sharp single beam,
source directivity for DS and first-order reflections, no subspace split) does
reproduce his improvement factors **when the pairs only use receivers 1-5**
(the row at y = 1.3 m, in front of the loudspeakers). There the ratios to "no
extrapolation" are RMS 0.32, PBC-2 0.41, localisation 0.30-0.35, against Tom's
0.25 / 0.38 / 0.36; LAC gives 0.60 / 0.66 / 0.54-0.60 against Tom's 0.53 / 0.76 / 0.64.
With receivers 6-7 (y = 4.75 m, behind the loudspeakers, which face -y) in the
pair, Tom's method is only marginally better than doing nothing (PBC-2 ratio 0.98),
and for origins R6/R7 its colouration is worse than LAC. Over all 420 pairs the
ratios fall to 0.58 / 0.68 / 0.43. The branch's beamforming (LAC + beam_filter,
SH normalisation fixed) is still slightly worse than plain LAC (beats it on
PBC-2 in 34 % of pairs).

Tom 原版代码在只用 1-5 号接收点（扬声器正前方那一排）的位置对上，能复现他邮件里的改进比例；
一旦涉及扬声器背后的 6、7 号接收点，指向性修正失效，整体比例就降到约一半。分支波束法修完仍略差于 LAC。

## Main table (means; ratio to orig in brackets)

PBC-2 = `mckenzie2025`, smGL1 = 1, nOctSm = 3 (student/Tom setting), 4th-order
dual-band decoder without ILD optimisation. Localisation = great-circle error of the
strongest PWD peak (`loc_ds`); `loc_map` = mean |dB| difference of PWD maps.

| pairs | method | RMS diff (dB) | PBC-2 | loc_ds (deg) | loc_map |
|---|---|---|---|---|---|
| Tom's email | orig / LAC / new | 4.83 / 2.58 / 1.20 | 82.2 / 62.6 / 31.5 | 94.7 / 60.8 / 34.0 | – |
| receivers 1-5 (210) | orig | 3.20 | 82.9 | 78.8 | 3.93 |
| | LAC | 1.94 (0.60) | 54.8 (0.66) | 42.9 (0.54) | 2.36 (0.60) |
| | branch beam | 2.00 (0.63) | 57.5 (0.69) | 46.4 (0.59) | 2.67 (0.68) |
| | Tom full | **1.03 (0.32)** | **33.8 (0.41)** | **27.7 (0.35)** | **1.17 (0.30)** |
| | Tom, no directivity | 1.90 (0.59) | 50.0 (0.60) | 33.7 (0.43) | 2.45 (0.62) |
| | Tom, no beam, no dir. | 2.84 (0.89) | 71.7 (0.86) | 31.5 (0.40) | 2.38 (0.61) |
| all 420 | orig | 2.90 | 78.7 | 91.9 | 3.58 |
| | LAC | 2.53 (0.87) | 66.1 (0.84) | 49.1 (0.53) | 3.12 (0.87) |
| | Tom full | 1.68 (0.58) | 53.4 (0.68) | 39.6 (0.43) | 1.53 (0.43) |
| pairs touching R6/R7 (210) | orig | 2.60 | 74.6 | 105.0 | 3.23 |
| | LAC | 3.12 (1.20) | 77.3 (1.04) | 55.3 (0.53) | 3.88 (1.20) |
| | Tom full | 2.33 (0.90) | 73.0 (0.98) | 51.5 (0.49) | 1.88 (0.58) |

Full tables (all metrics, all subsets): `results/summary.md`; per-origin means and
win rates: `results/per_origin.txt`.

## What still differs from Tom's numbers

* **Pair set.** Tom says "many positions" without a list. Our absolute PBC-2 for
  "no extrapolation" on receivers 1-5 (82.9) matches his 82.2 almost exactly, which
  supports that he used front-row pairs; our RMS baseline is lower (3.2 vs 4.83 dB).
  Origins S1R1 and S2R4 (the paper pair) alone give an RMS baseline of ~6 dB, so a
  set weighted towards such pairs would also explain his larger RMS.
* **Localisation metric.** Unknown. `loc_ds` and `loc_map` give ratios close to his;
  the 7-peak and horizontal measures barely change between methods.
* **Directivity fit.** No Optimization Toolbox here, so `fmincon` in `ir2lowpass` is
  replaced by a bounded `fminsearch` (`shims/fmincon.m`); fitted shelves can differ slightly.
* **Room geometry correction.** Tom's driver script (not in the student repo) applies a
  room-geometry correction before calling the function; we use the nominal 7.87 x 5.75 x 2.91 m room.

## Other findings

* Tom's `getRealSH_N3D` has the same double normalisation (`'sch'` + N3D factor) that the
  earlier thread fixed in our branch, so that bug is *not* why the branch underperformed.
  The structural differences are: Tom moves only the beam part of each reflection and
  keeps the rest, moves the DS as a whole window, has no subspace split, uses one sharp beam
  (all order weights 1), and adds source directivity.
* Most of Tom's gain over LAC comes from **source directivity** (Tom without directivity is
  close to LAC). The beam alone helps inside Tom's structure (no-beam 0.86 -> beam 0.60 PBC ratio).
* Our repo renders binaurally with an **order-3 decoder plus ILD optimisation** (upstream
  `load_ambisonic_configuration` default); Tom/student use order 4 without ILD optimisation.
  For PBC-2 with smGL1 = 0 this made little difference (`pbc_sm0` vs `pbc_o3aio`), but the
  smGL1 setting does (0 vs 1 changes all values by ~15 points).
* The directivity model fails behind the loudspeaker: for origins at R6/R7 Tom's method raises
  PBC-2 to ~110 for S2/S3. Mirroring this, Arni's SourceView handling (`-90 deg` manual
  correction in Tom's code) deserves a check.

## How to run

```
cd F:\srir_work\bf
"C:\Program Files\MATLAB\R2025a\bin\matlab.exe" -batch "addpath('matlab_pbc_repro'); addpath('utils'); setupPaths(); make_decoder(pwd,4,0); make_decoder(pwd,3,1);"   % once, needs Phased Array (delayseq)
"C:\Program Files\MATLAB\R2026a\bin\matlab.exe" -batch "addpath('matlab_pbc_repro'); run_pbc_repro(k, 4, 'all')"      % k = 1..4 in parallel, ~1 h
"C:\Program Files\MATLAB\R2026a\bin\matlab.exe" -batch "addpath('matlab_pbc_repro'); summarize_pbc_repro(); per_origin_table"
```

External, not committed (`repro_paths.m`, default `F:\srir_work\ext`): a clone of
`Potat0Servers/srir_extrap_2026_demo` (Tom's function and `mckenzie2025`; the repo has no
licence) and `LS_directivity_Calibrated_GENELEC_8331A.sofa` from zenodo 10255555.
