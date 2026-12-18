# Small-sample correction against the asymptotic inference

Simulated with small_sample_correction.R on 2026-12-17, with must 0.4.0.9000, glmmTMB 1.1.14, R 4.5.3: 400 experiments per scenario and deviation, 2000 draws per test, 66 minutes of analysis.

A 2 x 2 factorial, analysed with the distribution that generated the data and the null model that generated it, by simulation draws with correction = "small_sample" (REML covariance, multivariate t) and with correction = "none" (maximum-likelihood covariance, normal). Each cell: small sample / none, in %; both methods analysed the same experiments. Failed fits: 370.

## 1. Type I error

Experiments without interaction in which the null model was rejected (nominal 5).

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 3.5 / 13.0 | 4.8 / 14.0 | 5.5 / 16.4 | 1.4 / 8.9 |
| AD | 4 | 4.2 / 10.5 | 3.2 / 11.0 | 6.8 / 12.3 | 1.6 / 6.6 |
| AD | 6 | 3.8 / 8.8 | 4.8 / 8.8 | 6.0 / 9.0 | 4.3 / 8.6 |
| AD | 10 | 4.5 / 7.5 | 6.0 / 7.8 | 6.0 / 8.5 | 4.0 / 6.5 |
| MU | 3 | 3.8 / 12.8 | 3.5 / 12.5 | 7.0 / 16.6 | 3.6 / 11.1 |
| MU | 4 | 3.8 / 12.2 | 5.0 / 11.2 | 5.0 / 13.0 | 5.6 / 15.5 |
| MU | 6 | 4.0 / 7.8 | 4.2 / 8.0 | 5.2 / 9.8 | 5.8 / 8.4 |
| MU | 10 | 4.0 / 5.8 | 3.8 / 5.2 | 6.8 / 9.8 | 5.5 / 8.0 |

## 2. Power

Combination 15% of the control above the expectation of the null model.

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 9.5 / 22.2 | 6.0 / 18.2 | 4.2 / 14.8 | 3.8 / 15.3 |
| AD | 4 | 10.5 / 22.0 | 11.5 / 22.2 | 6.0 / 9.2 | 4.5 / 11.2 |
| AD | 6 | 10.5 / 18.0 | 12.2 / 17.5 | 10.0 / 14.8 | 5.3 / 9.6 |
| AD | 10 | 21.2 / 26.0 | 18.5 / 22.0 | 11.2 / 14.8 | 4.3 / 6.3 |
| MU | 3 | 10.5 / 24.0 | 11.8 / 27.0 | 6.1 / 18.3 | 1.4 / 12.3 |
| MU | 4 | 14.8 / 32.2 | 16.8 / 27.5 | 8.3 / 16.0 | 3.7 / 10.4 |
| MU | 6 | 25.2 / 33.2 | 23.5 / 30.0 | 11.8 / 17.8 | 6.5 / 11.8 |
| MU | 10 | 32.0 / 39.5 | 31.5 / 38.0 | 18.8 / 25.5 | 12.3 / 14.5 |

Combination 30% of the control above it.

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 20.0 / 41.2 | 20.5 / 42.0 | 7.5 / 21.8 | 3.5 / 13.3 |
| AD | 4 | 28.0 / 43.8 | 24.5 / 36.8 | 11.5 / 20.0 | 4.0 / 10.0 |
| AD | 6 | 42.8 / 52.2 | 35.0 / 44.2 | 17.2 / 24.0 | 5.8 / 10.4 |
| AD | 10 | 62.3 / 68.5 | 58.8 / 65.0 | 28.0 / 33.0 | 11.2 / 14.2 |
| MU | 3 | 28.7 / 53.8 | 28.0 / 48.2 | 12.3 / 28.8 | 4.5 / 15.2 |
| MU | 4 | 42.2 / 58.8 | 40.5 / 58.0 | 19.2 / 34.2 | 7.8 / 16.1 |
| MU | 6 | 64.0 / 73.8 | 51.2 / 63.2 | 27.0 / 34.5 | 11.6 / 16.2 |
| MU | 10 | 87.0 / 90.2 | 78.2 / 84.5 | 38.8 / 44.0 | 15.2 / 20.8 |

## 3. Power at equal type I error

As in 2, with the p-value threshold of each method set so that it rejects no more than 5% of the experiments without interaction of the same scenario. 15% of the control:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 11.0 / 10.8 | 6.0 / 6.0 | 4.0 / 2.5 | 9.0 / 8.4 |
| AD | 4 | 13.0 / 11.0 | 13.5 / 14.5 | 3.5 / 4.0 | 7.7 / 8.2 |
| AD | 6 | 13.8 / 14.2 | 12.8 / 12.0 | 9.0 / 8.2 | 5.6 / 5.8 |
| AD | 10 | 22.0 / 21.2 | 17.0 / 18.2 | 11.0 / 10.2 | 4.8 / 5.3 |
| MU | 3 | 13.5 / 13.2 | 15.0 / 16.0 | 3.3 / 3.6 | 3.6 / 4.5 |
| MU | 4 | 16.8 / 19.8 | 16.8 / 15.2 | 8.3 / 7.0 | 3.1 / 2.6 |
| MU | 6 | 26.2 / 28.0 | 25.0 / 24.5 | 11.2 / 10.5 | 6.3 / 7.3 |
| MU | 10 | 35.8 / 34.8 | 37.5 / 37.0 | 12.5 / 13.0 | 11.3 / 12.0 |

30% of the control:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 20.2 / 21.2 | 20.8 / 20.5 | 6.0 / 4.8 | 6.2 / 7.9 |
| AD | 4 | 34.2 / 30.5 | 27.3 / 28.0 | 6.5 / 6.0 | 7.4 / 6.6 |
| AD | 6 | 46.5 / 47.5 | 36.0 / 34.5 | 13.5 / 13.5 | 6.1 / 5.8 |
| AD | 10 | 63.0 / 62.5 | 57.0 / 57.0 | 27.0 / 25.5 | 12.5 / 13.0 |
| MU | 3 | 34.8 / 34.8 | 34.0 / 33.8 | 6.8 / 6.8 | 6.7 / 6.5 |
| MU | 4 | 44.5 / 47.2 | 40.5 / 39.5 | 19.2 / 17.8 | 6.8 / 7.3 |
| MU | 6 | 66.0 / 66.5 | 52.5 / 53.0 | 24.5 / 22.8 | 10.9 / 11.6 |
| MU | 10 | 89.0 / 88.5 | 83.8 / 83.5 | 31.5 / 31.8 | 14.2 / 14.5 |

## 4. Coverage of the 95% intervals

Experiments without interaction whose interval contains zero (nominal 95).

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 96.2 / 87.0 | 95.0 / 86.0 | 94.2 / 83.6 | 98.6 / 90.7 |
| AD | 4 | 95.8 / 89.2 | 96.8 / 88.5 | 93.0 / 87.7 | 98.4 / 93.3 |
| AD | 6 | 96.2 / 91.2 | 95.2 / 91.0 | 93.8 / 91.0 | 95.7 / 91.4 |
| AD | 10 | 95.5 / 92.5 | 94.0 / 92.2 | 94.0 / 91.0 | 96.0 / 93.5 |
| MU | 3 | 96.8 / 86.9 | 96.5 / 87.0 | 93.0 / 83.2 | 96.3 / 89.0 |
| MU | 4 | 96.6 / 88.1 | 95.0 / 88.5 | 95.0 / 86.8 | 94.4 / 84.5 |
| MU | 6 | 96.0 / 92.2 | 95.8 / 92.0 | 94.5 / 90.2 | 94.2 / 91.6 |
| MU | 10 | 96.0 / 94.0 | 96.2 / 94.8 | 92.8 / 90.2 | 94.5 / 91.5 |

Median width of the intervals with the correction relative to that without it:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 1.46 | 1.46 | 1.51 | 1.89 |
| AD | 4 | 1.28 | 1.29 | 1.31 | 1.46 |
| AD | 6 | 1.17 | 1.16 | 1.19 | 1.25 |
| AD | 10 | 1.09 | 1.09 | 1.10 | 1.12 |
| MU | 3 | 1.60 | 1.43 | 1.46 | 1.43 |
| MU | 4 | 1.33 | 1.28 | 1.28 | 1.29 |
| MU | 6 | 1.18 | 1.17 | 1.16 | 1.17 |
| MU | 10 | 1.09 | 1.08 | 1.09 | 1.09 |

## 5. Share of false detections

Among the detected interactions, if half of those tested were zero and half 30% of the control: type I error / (type I error + power), in %.

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 14.9 / 24.0 | 18.8 / 25.0 | 42.4 / 42.9 | 27.7 / 40.2 |
| AD | 4 | 13.2 / 19.4 | 11.7 / 23.0 | 37.0 / 38.0 | 28.7 / 39.8 |
| AD | 6 | 8.1 / 14.3 | 11.9 / 16.5 | 25.8 / 27.3 | 42.5 / 45.3 |
| AD | 10 | 6.7 / 9.9 | 9.3 / 10.7 | 17.6 / 20.5 | 26.2 / 31.3 |
| MU | 3 | 11.5 / 19.2 | 11.1 / 20.6 | 36.4 / 36.5 | 44.6 / 42.3 |
| MU | 4 | 8.2 / 17.3 | 11.0 / 16.2 | 20.6 / 27.5 | 41.8 / 48.9 |
| MU | 6 | 5.9 / 9.5 | 7.7 / 11.2 | 16.3 / 22.0 | 33.3 / 34.0 |
| MU | 10 | 4.4 / 6.0 | 4.6 / 5.8 | 14.8 / 18.1 | 26.5 / 27.8 |

## 6. The correction at the 10% level

Each cell: small sample at the 10% level / none at the 5% level, in %. Experiments without interaction in which the null model was rejected:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 8.5 / 13.0 | 9.2 / 14.0 | 11.3 / 16.4 | 5.1 / 8.9 |
| AD | 4 | 9.0 / 10.5 | 8.8 / 11.0 | 10.8 / 12.3 | 4.8 / 6.6 |
| AD | 6 | 9.5 / 8.8 | 10.5 / 8.8 | 9.5 / 9.0 | 9.6 / 8.6 |
| AD | 10 | 9.0 / 7.5 | 11.8 / 7.8 | 11.5 / 8.5 | 8.8 / 6.5 |
| MU | 3 | 8.5 / 12.8 | 8.2 / 12.5 | 10.8 / 16.6 | 8.6 / 11.1 |
| MU | 4 | 9.8 / 12.2 | 8.5 / 11.2 | 11.0 / 13.0 | 14.4 / 15.5 |
| MU | 6 | 9.2 / 7.8 | 8.8 / 8.0 | 10.5 / 9.8 | 8.9 / 8.4 |
| MU | 10 | 7.2 / 5.8 | 8.0 / 5.2 | 11.5 / 9.8 | 10.0 / 8.0 |

Combination 30% of the control above the expectation of the null model:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 30.8 / 41.2 | 32.8 / 42.0 | 14.3 / 21.8 | 7.3 / 13.3 |
| AD | 4 | 41.0 / 43.8 | 35.5 / 36.8 | 17.2 / 20.0 | 8.2 / 10.0 |
| AD | 6 | 53.8 / 52.2 | 45.8 / 44.2 | 26.2 / 24.0 | 11.1 / 10.4 |
| AD | 10 | 73.0 / 68.5 | 69.0 / 65.0 | 39.2 / 33.0 | 16.0 / 14.2 |
| MU | 3 | 44.8 / 53.8 | 42.0 / 48.2 | 21.6 / 28.8 | 10.7 / 15.2 |
| MU | 4 | 56.5 / 58.8 | 55.2 / 58.0 | 32.5 / 34.2 | 14.3 / 16.1 |
| MU | 6 | 76.0 / 73.8 | 65.0 / 63.2 | 34.5 / 34.5 | 18.2 / 16.2 |
| MU | 10 | 92.8 / 90.2 | 88.8 / 84.5 | 51.7 / 44.0 | 25.8 / 20.8 |

## 7. Resolution and magnitude

Resolution: the median half-width of the 95% intervals of the experiments without interaction, as % of the control mean (for MU, the antagonistic deviation of the combination that the half-width excludes). An interaction that large is detected in about half of the experiments.

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 50.6 / 34.8 | 55.1 / 37.7 | 92.4 / 61.2 | 249.4 / 131.7 |
| AD | 4 | 41.9 / 32.8 | 45.5 / 35.2 | 73.8 / 56.1 | 159.8 / 109.2 |
| AD | 6 | 33.7 / 28.8 | 35.8 / 30.8 | 56.1 / 47.3 | 117.3 / 94.0 |
| AD | 10 | 25.2 / 23.2 | 26.7 / 24.4 | 43.1 / 39.3 | 84.6 / 75.5 |
| MU | 3 | 74.9 / 37.7 | 47.0 / 29.0 | 101.5 / 55.4 | 530.4 / 219.7 |
| MU | 4 | 53.6 / 35.8 | 36.3 / 26.5 | 75.6 / 51.7 | 288.7 / 166.4 |
| MU | 6 | 34.0 / 27.6 | 27.5 / 22.6 | 51.6 / 41.9 | 159.9 / 118.6 |
| MU | 10 | 23.4 / 21.1 | 19.1 / 17.3 | 35.2 / 31.4 | 93.9 / 80.9 |

Exaggeration: among the interactions detected (adjusted p < 0.05), the mean ratio of the absolute estimate to the true interaction, for a combination 15% of the control above the expectation of the null model:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 3.5 / 3.0 | 3.8 / 3.1 | 6.1 / 4.8 | 9.8 / 8.8 |
| AD | 4 | 3.3 / 2.8 | 3.4 / 2.9 | 5.5 / 5.0 | 10.5 / 8.9 |
| AD | 6 | 2.7 / 2.4 | 2.9 / 2.7 | 4.4 / 4.0 | 7.7 / 7.1 |
| AD | 10 | 2.1 / 2.0 | 2.3 / 2.2 | 3.5 / 3.3 | 6.4 / 5.8 |
| MU | 3 | 2.5 / 2.3 | 2.5 / 2.3 | 4.3 / 3.5 | 9.9 / 7.2 |
| MU | 4 | 2.5 / 2.1 | 2.4 / 2.2 | 3.7 / 3.2 | 7.2 / 6.5 |
| MU | 6 | 2.0 / 1.9 | 2.0 / 1.9 | 3.1 / 2.8 | 6.3 / 5.6 |
| MU | 10 | 1.7 / 1.6 | 1.6 / 1.6 | 2.5 / 2.3 | 4.3 / 4.2 |

30% of the control:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 2.0 / 1.7 | 2.1 / 1.8 | 3.5 / 2.6 | 5.5 / 4.8 |
| AD | 4 | 1.7 / 1.5 | 1.8 / 1.7 | 2.8 / 2.6 | 4.4 / 4.3 |
| AD | 6 | 1.5 / 1.4 | 1.6 / 1.5 | 2.4 / 2.2 | 4.0 / 3.6 |
| AD | 10 | 1.2 / 1.2 | 1.3 / 1.3 | 1.9 / 1.8 | 3.4 / 3.2 |
| MU | 3 | 1.6 / 1.4 | 1.7 / 1.5 | 2.5 / 2.1 | 5.3 / 4.3 |
| MU | 4 | 1.4 / 1.3 | 1.6 / 1.4 | 2.2 / 2.0 | 4.0 / 3.6 |
| MU | 6 | 1.2 / 1.2 | 1.3 / 1.3 | 1.8 / 1.7 | 3.4 / 3.2 |
| MU | 10 | 1.1 / 1.1 | 1.1 / 1.1 | 1.5 / 1.5 | 2.6 / 2.4 |

Detected interactions with the sign opposite to the true one, in %, at 15% of the control:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 10.5 / 12.4 | 8.3 / 11.0 | 11.8 / 20.3 | 21.4 / 35.7 |
| AD | 4 | 4.8 / 4.5 | 4.3 / 5.6 | 4.2 / 10.8 | 11.8 / 26.2 |
| AD | 6 | 4.8 / 5.6 | 0.0 / 2.9 | 10.0 / 10.2 | 33.3 / 39.5 |
| AD | 10 | 2.4 / 1.9 | 1.4 / 1.1 | 2.2 / 5.1 | 5.9 / 16.0 |
| MU | 3 | 4.8 / 5.2 | 2.1 / 2.8 | 20.8 / 16.7 | 20.0 / 20.5 |
| MU | 4 | 3.4 / 3.9 | 3.0 / 2.7 | 6.1 / 9.4 | 35.7 / 20.0 |
| MU | 6 | 0.0 / 0.0 | 1.1 / 0.8 | 0.0 / 1.4 | 19.2 / 23.4 |
| MU | 10 | 0.0 / 0.0 | 0.8 / 0.7 | 0.0 / 1.0 | 12.2 / 10.3 |

30% of the control:

| Null model | Units | gaussian | continuous | counts | sparse_counts |
|---|---|---|---|---|---|
| AD | 3 | 0.0 / 0.0 | 0.0 / 0.6 | 10.0 / 8.0 | 38.5 / 26.5 |
| AD | 4 | 0.0 / 0.0 | 1.0 / 0.7 | 0.0 / 3.8 | 0.0 / 13.2 |
| AD | 6 | 0.0 / 0.0 | 0.0 / 0.0 | 1.4 / 1.0 | 4.3 / 9.8 |
| AD | 10 | 0.0 / 0.0 | 0.0 / 0.0 | 0.0 / 0.0 | 0.0 / 0.0 |
| MU | 3 | 0.0 / 0.5 | 0.0 / 0.5 | 4.1 / 5.2 | 6.2 / 5.6 |
| MU | 4 | 0.0 / 0.0 | 0.0 / 0.0 | 0.0 / 1.5 | 6.7 / 8.1 |
| MU | 6 | 0.0 / 0.0 | 0.0 / 0.0 | 0.0 / 0.0 | 0.0 / 1.6 |
| MU | 10 | 0.0 / 0.0 | 0.0 / 0.0 | 0.0 / 0.0 | 0.0 / 0.0 |
