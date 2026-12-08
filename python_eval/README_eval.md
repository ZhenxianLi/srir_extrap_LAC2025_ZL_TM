# python_eval: 分频段客观评估框架与基线 / band-resolved objective benchmark

Python (numpy/scipy/h5py) 实现，不依赖 MATLAB。目的：给任何 SRIR 外推方法一个统一、可批量、
可复用的客观评估，在 Arni 6DoF 数据（7 接收点 × 3 声源 = 21 条 4 阶 ACN/SN3D SRIR，48 kHz）上
跑全部 21×20 = 420 个"起点 → 目标"对。

```bash
pip install numpy scipy h5py pandas matplotlib
python run_benchmark.py --sofa ../6dof_SRIRs_eigenmike_SH/6DoF_SRIRs_eigenmike_SH_50percent_absorbers_enabled.sofa --out results
python plot_results.py results
```

## 加入新方法
写一个函数 `f(srir_orig, fs, geom) -> srir_est`（T×Q），`geom` 含房间坐标系下的
`src_o, lis_o, src_t, lis_t, room_dim` 和把房间向量转到麦克风 SH 坐标系的 `to_mic`。
然后 `--methods no_extrap,lac,mypkg.mymod:f` 即可，结果与基线同表。

## 指标（每个起点→目标对，与目标位置实测 SRIR 比较）
| 列 | 含义 |
|---|---|
| `toa_err_ms` | 直达声到达时间误差（W 通道首次超过 0.2·max） |
| `level_err_db` | 全频带电平误差（W 通道 RMS，对应 Tom 的 "Difference in RMS" 思路，定义未必相同） |
| `ds_doa_err_deg` | 直达声 DoA 误差：起始点附近 2 ms 强度向量方向，估计 vs 目标实测 |
| `ds_doa_err_vs_geom_deg` | 估计的直达声 DoA vs 几何真值 |
| `E_err_<fc>` / `Eearly_err_<fc>` | 倍频程（63 Hz–8 kHz）总能量 / 前 50 ms 能量误差 (dB) |
| `doa_err_<fc>` | 倍频程内前 50 ms 按 2.5 ms 帧的强度向量 DoA 误差，按目标能量加权 (deg) |
| `colouration_db` (+ `_low/_mid/_high`) | 染色代理：1/3 倍频程平滑谱差的平均绝对值（去掉平均电平），50 Hz–16 kHz |
| `rec_dist_m` / `rel_dist_m` | 接收点位移 / 声源-接收相对位移（外推距离，横轴用后者） |

## 替代实现说明（仓库缺失的函数）
* `mckenzie2025`（PBC 感知双耳染色模型）未公开 → 用 `colouration_db` 作代理，**不是**同一个指标，数值不能和 Tom 邮件里的 62.6/31.5 直接比。
* `freqplot_smooth` → `metrics.smoothed_spectrum_db`（分数倍频程功率平滑）。
* `rotateHOA_N3D` → `sh.sh_rotation`：在密集 Fibonacci 网格上最小二乘求 SH 旋转矩阵（已验证平面波旋转误差 1e-15）。
* Tom 的 "Difference in localisation" 定义未知 → 用直达声 DoA 与分频段早期 DoA 两个指标。

## LAC 方法的 Python 移植（`baselines.lac`）与 MATLAB 的差别
* 关闭子空间分解（相当于 MATLAB `flag_subspace_decomp=false`）。GSVD 子空间分解还没移植。
* 方向对齐：数据里 eigenmike 朝向 ListenerView=+y，麦克风方位角 = 房间方位角 − 90°（21 个点中 18 个直达声 DoA 与几何误差 ≤5°）。
  MATLAB 用 30° 量化的实测 DoA 纠正；这里直接用已知朝向。
* 旋转：从原方向到目标方向的最小旋转（MATLAB 是分别转方位角和仰角）。
* 镜像源：鞋盒 [7.87 5.75 2.91] m，2 阶，c=343，窗口/提前量与 MATLAB 相同（反射 1 ms、直达声 4 ms）。

## 首批结果（2026-12-08，420 对，`results/`）
中位数，LAC（无子空间分解）vs 不外推：直达声时延误差 0.04 vs 3.3 ms；直达声 DoA 误差 10.6° vs 78.7°；
全频带电平误差 1.8 vs 2.3 dB；染色代理 2.06 vs 2.04 dB（无改善，LAC 只赢 45% 的对）；
63 Hz 倍频程能量误差 2.24 vs 1.89 dB（低频 LAC 反而更差），125 Hz–8 kHz 均有改善。
早期分频段 DoA 误差 LAC 约 60°（不外推约 85°），指标本身对扩散声敏感，宜作相对比较。
见 `results/summary_median.csv`、`winrate.txt`、`err_vs_distance_*.png`、`per_band_summary.png`。

## 并行线程方法总表（同声源 126 对，`results_combined/`）
`python combine_same_source.py` 生成。方法：`lac_dir`（声源指向性先验模型，sw205g）、`joint`（按方向最小二乘分离 + 分数延时，zh5sih）、
`lac_tuned`（ISM 调优后的墙面位置，xfveqf）、`pw_eq`（单点平面波平移 + 能量归一 M2，a7qd0x）、`gf20`（无几何、20 个检出到达，geomfree-extrap）。
`pw_eq`、`gf20` 的代码原样放在 `srir_eval/vendor/`。`gf20` 只对同声源对有定义；`pw_eq` 对换声源的对没有物理意义，所以总表只用同声源对。
注意：`pw_eq` 在本框架里的直达声 DoA/TOA 误差异常大（114°、5.6 ms），与该分支自己"63 Hz 略优"的结论不一致，接口（平移方向/时间原点）仍需和该线程核对；`gf20` 的 TOA 误差 0.69 ms 也比其他基于几何的方法大。
