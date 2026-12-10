# MATLAB reproduction of Tom's August 2025 table / 用 MATLAB 复现 Tom 2025-08 的对比表

Date: 2026-12-10. Data: Arni 6DoF SRIRs, 50 % absorbers, 4th order, 21 measurements
(3 loudspeakers x 7 receivers), all 420 ordered position pairs.

## Result in one paragraph / 一段话结论

Tom's own code (`extrapolate_srir_180526`, all flags on: sharp single beam,
source directivity for DS and first-order reflections, no subspace split)
reproduces his improvement factors. On pairs that only use receivers 1-5 (the row
at y = 1.3 m, in front of the loudspeakers) the ratios to "no extrapolation" are
RMS 0.32, PBC-2 0.41, localisation 0.30-0.35, against Tom's 0.25 / 0.38 / 0.36;
LAC gives 0.60 / 0.66 / 0.54-0.60 against Tom's 0.53 / 0.76 / 0.64. Over all 420
pairs Tom's version gives 0.37 / 0.47 / 0.37-0.42 and beats LAC on PBC-2 in 94 %
of pairs. Most of the gain comes from source directivity. The branch's
beamforming (LAC + beam_filter, SH normalisation fixed) is still slightly worse
than plain LAC (beats it on PBC-2 in 34 % of pairs).

Tom 原版代码能复现他邮件里的改进比例：前排（1-5 号接收点）0.32 / 0.41 / 0.30-0.35，
全部 420 对 0.37 / 0.47 / 0.37-0.42，染色上 94% 的位置对优于 LAC。收益主要来自声源指向性。
分支波束法修完仍略差于 LAC。

**Correction (v2).** A first run (`results_v1_singlestart_fit/`) suggested that the
directivity step fails for receivers 6-7 behind the loudspeakers. That was an
artifact of our `fmincon` stand-in: a single-start `fminsearch` fell into a resonant
local optimum (Q ~ 9, fc = 100 Hz, 10-15x larger fit error) for off-axis angles
>= 120 deg, boosting the high frequencies of rear direct sounds by up to ~20 dB.
`shims/fmincon.m` is now multi-start and matches a grid search at all angles
(`exp_shelf_fit.m`). `exp_directivity_parts.m` showed the error came from the DS
directivity, not the first-order reflections. The non-directivity methods
(`lac_beam`, `tom_nodir`, `tom_bare`) do not use the fit, so their v1 values are
reused (`results/chunk_v1_methods_without_fit.mat`).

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
| | branch beam | 2.63 (0.91) | 68.2 (0.87) | 54.7 (0.59) | 3.20 (0.89) |
| | Tom full | **1.07 (0.37)** | **37.4 (0.47)** | **38.3 (0.42)** | **1.34 (0.37)** |
| | Tom, no directivity | 2.20 (0.76) | 59.8 (0.76) | 52.7 (0.57) | 2.97 (0.83) |
| pairs touching R6/R7 (210) | orig | 2.60 | 74.6 | 105.0 | 3.23 |
| | LAC | 3.12 (1.20) | 77.3 (1.04) | 55.3 (0.53) | 3.88 (1.20) |
| | Tom full | 1.12 (0.43) | 40.9 (0.55) | 49.0 (0.47) | 1.50 (0.47) |

Win rates over 420 pairs, Tom full vs LAC: RMS 85 %, PBC-2 94 %, loc_map 85 %, loc_ds 56 %.
Full tables (all metrics, all subsets): `results/summary.md`; per-origin means:
`results/per_origin.txt`.

Note that LAC is *worse than no extrapolation* on pairs touching R6/R7 (RMS 1.20,
PBC-2 1.04): it keeps the on-axis spectrum when the listener moves behind the
loudspeaker. Directivity removes this.

## What still differs from Tom's numbers

* **Pair set.** Tom says "many positions" without a list. Our absolute PBC-2 for
  "no extrapolation" on receivers 1-5 (82.9) matches his 82.2 almost exactly, which
  supports that he used front-row pairs; our RMS baseline is lower (3.2 vs 4.83 dB).
  Origins S1R1 and S2R4 (the paper pair) alone give an RMS baseline of ~6 dB, so a
  set weighted towards such pairs would also explain his larger RMS.
* **Localisation metric.** Unknown. `loc_ds` and `loc_map` give ratios close to his;
  the 7-peak and horizontal measures barely change between methods.
* **Directivity fit.** No Optimization Toolbox here, so `fmincon` in `ir2lowpass` is
  replaced by a bounded multi-start `fminsearch` (`shims/fmincon.m`). It reaches the
  grid-search optimum at every angle; MATLAB's `fmincon` from Tom's start point might
  still land elsewhere at large angles.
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
* The first-order-reflection directivity in Tom's code changes PBC-2 by < 1 point
  (`exp_directivity_parts.m`); the DS directivity does all the work. Its reflection
  angle uses the arrival direction at the receiver rather than the emission direction
  from the source, which would matter only if the ER part were made stronger.

## How to run

```
cd F:\srir_work\bf
"C:\Program Files\MATLAB\R2025a\bin\matlab.exe" -batch "addpath('matlab_pbc_repro'); addpath('utils'); setupPaths(); make_decoder(pwd,4,0); make_decoder(pwd,3,1);"   % once, needs Phased Array (delayseq)
"C:\Program Files\MATLAB\R2026a\bin\matlab.exe" -batch "addpath('matlab_pbc_repro'); run_pbc_repro(k, 4, 'all')"      % k = 1..4 in parallel, ~1.5 h
"C:\Program Files\MATLAB\R2026a\bin\matlab.exe" -batch "addpath('matlab_pbc_repro'); summarize_pbc_repro(); per_origin_table"
```

External, not committed (`repro_paths.m`, default `F:\srir_work\ext`): a clone of
`Potat0Servers/srir_extrap_2026_demo` (Tom's function and `mckenzie2025`; the repo has no
licence) and `LS_directivity_Calibrated_GENELEC_8331A.sofa` from zenodo 10255555.
