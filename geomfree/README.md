# 不依赖房间几何的 SRIR 外推（探索性，2026-12-08 冲刺）

**问题**：LAC 方法需要鞋盒房间尺寸来算镜像源。带家具的真实房间（以及 Treble10）没有几何。
**做法**：直接从测得的 4 阶 SRIR 里检出各个到达（时间 + 方向），把每个到达当作镜像源放到
`x = r_orig + c·(t − t_latency)·u`（延迟用直达声和已知声源距离标定），再按目标接收点重算延迟、
距离增益和方向（SH 旋转），其余步骤与 LAC 的“抠出 → 旋转 → 平移 → 加回”循环完全一样。

## 代码
- `gf_extrap.py`：Python 复现 LAC 的到达重映射（无 MATLAB 环境），四种方法：
  `orig`（不外推，C1）、`gfds`（只移直达声）、`lac`（2 阶鞋盒 ISM，24 个镜像源）、`gfK`（无几何，K 个检出到达）。
  到达检测：0.5 ms 帧、0.125 ms 步长的 4 阶 PWD 功率图，在“峰值/均值 > 3”的帧里取时间峰，取最强 K 个，0–40 ms。
- `check_detect.py`、`check_ism1.py`：检出到达与鞋盒 ISM 的一致性诊断。
- `summarize.py` → `summary.md`；原始结果 `results.json`。
- 运行：`python3 gf_extrap.py <arni.sofa> 5,10,20,40 && python3 summarize.py`（约 1 分钟）。

## 数据与评估
Arni 6DoF（50% 吸声，`6DoF_SRIRs_eigenmike_SH_50percent_absorbers_enabled.sofa`），3 个声源 × 7 个接收点，
同一声源下所有有序接收点对 = 126 对（无几何法只能移接收点，不能移声源）。
指标（自定义，**不是** Tom 邮件里那三个指标的原实现，数值不可直接对比）：
- env：W 通道 1 ms 能量包络，目标直达声 −2 ms 到 +50 ms 的平均 |dB| 差；
- colour：W 通道前 100 ms 的 1/3 倍频程电平平均 |dB| 差（63 Hz–16 kHz，另分 <500 Hz / ≥500 Hz）；
- loc：直达声后 30 ms 内每 1 ms 帧 PWD 峰值方向的角度误差（按能量加权）。

## 结果（126 对，均值）
| method | n_arr | env dB | colour dB | colour <500Hz | colour >=500Hz | loc deg |
|---|---|---|---|---|---|---|
| orig | 0.0 | 4.05 | 2.81 | 3.30 | 2.57 | 79.57 |
| gfds | 0.0 | 12.47 | 2.72 | 3.25 | 2.46 | 75.76 |
| lac | 24.0 | 15.85 | 2.69 | 3.34 | 2.36 | 74.33 |
| gf5 | 5.0 | 12.91 | 2.72 | 3.30 | 2.43 | 70.90 |
| gf10 | 10.0 | 13.41 | 2.74 | 3.38 | 2.43 | 70.59 |
| gf20 | 20.0 | 15.18 | 2.77 | 3.52 | 2.39 | 70.61 |
| gf40 | 39.6 | 18.93 | 2.79 | 3.57 | 2.40 | 71.47 |

Paired Wilcoxon p, gf20 vs lac (negative median diff = gf better):
- env: median diff -0.69, gf better in 61% of pairs, p=0.00097
- col: median diff +0.09, gf better in 46% of pairs, p=0.049
- col_lo: median diff +0.18, gf better in 42% of pairs, p=0.075
- col_hi: median diff +0.02, gf better in 47% of pairs, p=0.55
- loc: median diff -1.56, gf better in 65% of pairs, p=3.6e-07

By receiver displacement (env dB / colour dB / loc deg):
- 0-1.3 m (n=24): orig: 3.56/2.52/61.6; gfds: 5.20/2.15/48.9; lac: 8.69/2.07/45.6; gf20: 7.49/2.20/42.4
- 1.3-2.6 m (n=24): orig: 4.06/2.71/76.7; gfds: 7.03/2.46/67.1; lac: 10.98/2.43/65.6; gf20: 10.13/2.37/63.8
- 2.6-9 m (n=78): orig: 4.20/2.94/86.0; gfds: 16.38/2.97/86.7; lac: 19.55/2.95/85.8; gf20: 19.10/3.07/81.4
诊断（`diag.txt`）：
- detected arrivals: 420; within 0.5 ms of an ISM arrival: 54%; median angle error of those: 65 deg; with angle<30deg: 15%
- 1st-order ISM arrivals: 126; median angle(PWD peak, ISM dir) = 74 deg; <30deg: 29%

## 结论（如实）
1. **无几何版本可行，并且在定位上略好于用几何的 LAC**：gf20 的 loc 中位数比 LAC 好 1.6°，65% 的点对更好（Wilcoxon p = 3.6e-7）；
   env 也略好（中位数 −0.7 dB，61% 点对更好，p = 0.001）。音色基本打平（总体差 +0.09 dB，p = 0.049，偏向 LAC；<500 Hz 略差）。
2. **最值得注意的发现是鞋盒 ISM 在 Arni 上本身就不准**：在一阶 ISM 预测的到达时刻，实测 PWD 峰值方向与 ISM 方向中位差 74°，
   只有 29% 在 30° 以内；例如预测的地面反射时刻（4.9 ms）实测最强能量来自 y=0 侧墙方向。这解释了 Tom 说 “ISM 调参非常难”，
   也说明 LAC 的提升主要来自直达声的移动，反射部分基本是在错误的时间/方向上搬运。无几何法绕开了这一点。
3. **但所有外推方法的 env 误差都比不外推（orig）大得多**（4 dB → 12–19 dB）。原因是本复现没有做子空间分解：抠出到达后留下“空洞”，
   而 MATLAB 版用 subspace 残差填补。所以这里的绝对数值偏悲观，只适合方法间相对比较。到达数越多（K=40）空洞越多、env 越差，
   说明下一步必须配残差填充或改成“只加不减”的增量方式。
4. 检出到达与 ISM 时间对得上的只有约一半，方向更差——这本身无法区分“检测有噪声”还是“ISM 错”；第 2 点的直接检查倾向于后者。

## 下一步
- 加入子空间分解（或 SDM 式逐样本 DOA）把“空洞”问题去掉后重比；
- 用 Treble10（不公开几何、低频为波动法）跑同一管线，这正是无几何法的用武之地；
- 到达检测改用 sparse/SRP 多峰（每帧不止一个方向），并按距离增益校验虚源位置一致性；
- 用 Tom 的三项原指标（RMS / colouration / localisation）重算以便与邮件数字直接对比。
