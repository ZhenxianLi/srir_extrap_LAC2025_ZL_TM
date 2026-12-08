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