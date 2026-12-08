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