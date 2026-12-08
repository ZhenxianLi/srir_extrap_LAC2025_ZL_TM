# 不依赖房间几何的 SRIR 外推（探索性，2026-12-08 冲刺）

**问题**：LAC 方法需要鞋盒房间尺寸来算镜像源；带家具的真实房间和 Treble10 都没有几何。
**做法**：直接从测得的高阶 SRIR 里检出各个到达（时间 + 方向），把每个到达当作镜像源放在
`x = r_orig + c·(t − latency)·u`，再按目标接收点重算延迟、1/r 增益和方向，合成目标 SRIR。
声源和接收点位置是已知的（LAC 也用），**房间几何不用**。

## 用法（接口稳定，Treble10 线程可直接调用）
```python
import sys; sys.path.insert(0, 'geomfree')
import gf_extrap as g
# srir: (N, (ORDER+1)^2) ACN、SN3D 类通道；src/rec_o/rec_t: 房间坐标 (m)，形状 (3,)
y, n_arr = g.extrapolate(srir, fs, src, rec_o, rec_t, method='gf', K=20)
```
- `method`：`'gf'`（无几何，K 个检出到达）、`'lac'`（2 阶鞋盒 ISM，需要 `g.ROOM`）、`'gfds'`（只移直达声）、`'orig'`（不外推）。
- `extract`：`'beam'`（默认，只搬平面波分量）或 `'window'`（LAC 原版，整窗搬走）。
- 需要按数据集改的模块级常量：`g.ORDER`（Arni 为 4，Treble10 改 8；改后需重建 `g.GRID/YG/YG_PINV/DEG`，
  最简单的做法是改文件顶部 `ORDER` 再 import）、`g.LATENCY_S`（Arni 0.29 ms，仿真数据设 0）、
  `g.room2mic / g.mic2room`（Arni 麦克风朝 +y，即麦克风方位角 = 房间方位角 − 90°；Treble10 若与房间坐标对齐则改为恒等）、`g.C = 343`。
- 评估函数：`g.env_err / g.colour_err / g.loc_err(y, ref, fs, ds_ref)`，`ds_ref = g.ds_time(src, rec_t, fs)`。
- 整体复现：`python3 gf_extrap.py <arni.sofa> 10,20,40 && python3 summarize.py`（约 1 分钟，输出 `results.json`、`summary.md`）。
- 诊断：`check_detect.py`、`check_ism1.py`、`check_ism1b.py` → `diag.txt`。

## 方法细节
- 到达检测：0.5 ms 帧、0.125 ms 步长的 4 阶 PWD 功率图，直达声后 1.5–40 ms，取“峰值/均值 > 3”的帧里的时间峰，保留最强 K 个。
- 合成：沿用 LAC 的循环（1 ms 窗，前 10 样本），但默认 **`extract='beam'`**：每个到达只把窗内的单个平面波分量
  `s(t) = x(t)·a(u_o) / |a|²`（a 为该方向的 SH 导向向量）从原位置减去，再以 `s(t)·a(u_t)·g` 加到新时间；
  窗内其余部分（并发反射、扩散声）留在原地，因此不再留下“空洞”。直达声同理（4 ms 窗），新直达声之前置零。
- 直达声时间：用已知距离 + 系统延迟 0.29 ms（21 条 SRIR 的起点中位数）。**之前版本用 argmax 找直达声，
  对声源背向的 2/21 条 SRIR 会选到反射**，这是第一版报告里 env 误差 12–19 dB 的主要原因（评估和外推都错位）。

## 数据与指标
Arni 6DoF（50% 吸声），3 声源 × 7 接收点，同一声源下所有有序接收点对 = 126 对。
指标是自定义的，**不是** Tom 邮件里三项指标的原实现，数值不能直接对比：
env = W 通道 1 ms 能量包络在目标直达声 −2…+50 ms 的平均 |dB| 差；colour = 前 100 ms 的 1/3 倍频程电平平均 |dB| 差；
loc = 直达声后 30 ms 内每 1 ms 帧 PWD 主方向的能量加权角度误差。

## 结果（126 对）
| method | n_arr | env dB | colour dB | colour <500Hz | colour >=500Hz | loc deg |
|---|---|---|---|---|---|---|
| orig | 0.0 | 5.30 | 3.18 | 3.73 | 2.90 | 79.13 |
| gfds | 0.0 | 4.22 | 3.19 | 3.57 | 3.00 | 56.87 |
| lac | 24.0 | 3.95 | 3.20 | 3.58 | 3.02 | 52.92 |
| gf10 | 10.0 | 3.77 | 3.11 | 3.54 | 2.89 | 46.19 |
| gf20 | 20.0 | 3.70 | 3.13 | 3.61 | 2.89 | 44.31 |
| gf40 | 39.4 | 3.84 | 3.17 | 3.64 | 2.94 | 44.28 |
| lac-window | 24.0 | 9.54 | 2.92 | 3.02 | 2.87 | 56.47 |
| gf10-window | 10.0 | 7.19 | 2.78 | 3.06 | 2.65 | 51.14 |
| gf20-window | 20.0 | 9.08 | 2.75 | 3.15 | 2.55 | 51.70 |
| gf40-window | 39.4 | 12.70 | 2.74 | 3.14 | 2.54 | 53.24 |

Paired Wilcoxon, gf20 vs lac (negative median diff = gf20 better):
- env: median diff -0.23, gf20 better in 80% of pairs, p=1.2e-10
- col: median diff -0.08, gf20 better in 59% of pairs, p=0.00036
- col_lo: median diff +0.07, gf20 better in 46% of pairs, p=0.27
- col_hi: median diff -0.09, gf20 better in 67% of pairs, p=3.1e-08
- loc: median diff -6.37, gf20 better in 84% of pairs, p=1e-14

Paired Wilcoxon, gf20 vs orig (negative median diff = gf20 better):
- env: median diff -0.90, gf20 better in 89% of pairs, p=4.3e-19
- col: median diff -0.04, gf20 better in 55% of pairs, p=0.18
- col_lo: median diff +0.00, gf20 better in 50% of pairs, p=0.16
- col_hi: median diff +0.05, gf20 better in 47% of pairs, p=0.49
- loc: median diff -29.40, gf20 better in 100% of pairs, p=2e-22

Paired Wilcoxon, lac vs orig (negative median diff = lac better):
- env: median diff -0.66, lac better in 87% of pairs, p=8e-15
- col: median diff +0.02, lac better in 49% of pairs, p=0.78
- col_lo: median diff -0.11, lac better in 58% of pairs, p=0.013
- col_hi: median diff +0.12, lac better in 41% of pairs, p=0.11
- loc: median diff -21.92, lac better in 94% of pairs, p=1.1e-21

Paired Wilcoxon, lac vs lac-window (negative median diff = lac better):
- env: median diff -4.93, lac better in 99% of pairs, p=2.1e-22
- col: median diff +0.19, lac better in 43% of pairs, p=0.019
- col_lo: median diff +0.40, lac better in 31% of pairs, p=3.8e-07
- col_hi: median diff +0.17, lac better in 46% of pairs, p=0.15
- loc: median diff -3.23, lac better in 73% of pairs, p=1.4e-06


By receiver displacement (env dB / colour dB / loc deg):
- 0-1.3 m (n=24): orig: 3.91/2.62/61.6; gfds: 3.11/2.42/42.9; lac: 3.07/2.49/38.1; gf20: 3.03/2.46/29.3
- 1.3-2.6 m (n=24): orig: 4.91/2.90/76.0; gfds: 3.70/2.81/53.7; lac: 3.57/2.84/49.8; gf20: 3.34/2.81/41.9
- 2.6-9 m (n=78): orig: 5.84/3.44/85.5; gfds: 4.73/3.54/62.2; lac: 4.34/3.53/58.4; gf20: 4.02/3.43/49.7
诊断（`diag.txt`）：
- detected arrivals: 420; within 0.5 ms of an ISM arrival: 52%; median angle error of those: 50 deg; with angle<30deg: 21%
- 1st-order ISM arrivals: 126; median angle(PWD peak, ISM dir) = 69 deg; <30deg: 35%
- [B] 1st-order ISM, beam-search +-1 ms: median |dt| = 0.33 ms; global PWD peak vs ISM dir at beam peak: median 26 deg, <30deg 53%

## 结论
1. **无几何法在三项指标上都不差于用几何的 LAC，且在包络和定位上更好**（同一套 beam 合成，只换到达来源）：
   gf20 vs lac，env 中位数好 0.23 dB（80% 点对更好，p=1e-10），loc 好 6.4°（84%，p=1e-14），colour 好 0.08 dB（59%，p=4e-4）；
   只有 <500 Hz 音色打平（p=0.27）。
2. **空洞问题已解决**：改为只搬平面波分量后，所有外推法的 env 误差都低于不外推（orig 5.30 → lac 3.95 → gf20 3.70 dB，
   gf20 在 89% 点对上好于 orig）。代价是音色：整窗搬运（`*-window`）的 colour 更低（2.75 vs 3.13 dB），但 env 差很多（9 dB）。
   直达声改用平面波搬运是 env 下降的主要来源（gfds 4.22 vs orig 5.30）。
3. **对 ISM 的结论要收回一半**：第一版说“一阶镜像源方向中位差 74°”——我当时**已经做了**麦克风 +y 朝向的 90° 旋转，
   所以这不是朝向错误；但那个检查量的是“预测时刻的主方向”，会被同时到达的更强反射盖住，不能说明 ISM 方向错。
   更公平的检查（沿 ISM 方向波束在 ±1 ms 内找峰，`check_ism1b.py`）：时间偏差中位 0.33 ms，该时刻全局主方向与 ISM 方向中位差 26°，
   53% 在 30° 内。与 ISM 调优线程的结论（方向残差约 5°、外推误差主要来自窗内混叠而非几何）一致。
   因此无几何法的优势更可能来自“只搬实际存在且占主导的到达”，而不是鞋盒几何错误。
4. 增加到达数的收益很快饱和：K=10/20/40 的 loc 为 46.2/44.3/44.3°，env 在 K=20 最好。

## 局限与下一步
- 没有复现 MATLAB 的子空间分解；SH 旋转用最小二乘重采样，与 `rotateHOA_N3D` 的 yaw/pitch 旋转不同。
- 低频（<500 Hz）没有改善，正好是 Treble10 波动法低频区要检验的。
- 下一步：Treble10（8 阶、无几何）跑同一接口；到达检测改每帧多方向；用 Tom 原指标重算。

## 分频处理（2026-12-08 第三轮）
`extrapolate_xover(srir, fs, src, rec_o, rec_t, fc=500, low='ds', K=20, high_method='gf')`：零相位互补分频
（4 阶 Butterworth 前后向低通，高频 = 原信号 − 低频，完全重构）。低于 fc 只移直达声（`low='ds'`）或不动（`low='orig'`），
高于 fc 做完整到达重映射。评估：`python3 xover_eval.py` → `xover_results.md`（倍频带 |dB| 误差，前 100 ms，126 对）。

- **推荐 fc=500 Hz、低频只移直达声**：倍频带误差 63/125/250/500 Hz 从 orig 的 2.84/4.12/2.32/1.81 降到 2.63/3.78/2.20/1.65 dB，
  也全部低于 LAC（2.83/3.65*/2.46/1.77；*125 Hz 处 LAC 均值更低但逐对不显著），高频 4k/8k 显著好于 orig。
- **所有频带都没有显著差于不外推**（Wilcoxon p<0.05 且均值更差的频带：0 个）；1k/2k 均值比 orig 高 0.06–0.08 dB，不显著。
  对比：LAC 在 2 kHz 显著差于 orig。
- 低频“不动”（`low='orig'`）不如“只移直达声”：直达声在低频仍携带距离衰减和到达时间信息。
- 注：Arni 上未分频的 gf20 在 63 Hz 也并不显著差于 orig（52% 点对更好），和仿真网格线程看到的 15% 不同；分频后低频四个倍频带均值都改善。
