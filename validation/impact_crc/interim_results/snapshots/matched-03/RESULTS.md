# Interim CRC recovery on complete matched datasets

Production job 1934368 has returned all 12 fits for **3 of 23 planned matched datasets**. This interim analysis uses 36 fits. Replication IDs are 1, 2, 3.

Verified 2026-12-11 15:18 UTC. The production computation cutoff is 2026-12-13T20:41:54Z.

Each replication fits three estimators to two generating impact structures, with a known target or two noisy readings. Each panel has 245 series and 271 quarters. Eligibility depends on completion of all 12 cells. The final report uses every returned fit and records failures and missing tasks.

The true positive target impact is zero. The true horizon-three signed-slope contrast is 0.743. The background cross-impact is zero under recursive truth and 0.48 under dense truth.

| Truth | Target | Estimator | Target impact RMSE | RMSE MCSE | Lag-3 contrast RMSE | 90% intervals covering lag truth | Cross-impact RMSE | Fits passing mixing |
|---|---|---|---:|---:|---:|---:|---:|---:|
| recursive | observed | legacy | 0.092 | 0.009 | 0.167 | 1/3 | 0.000 | 0/3 |
| recursive | observed | recursive | 0.037 | 0.002 | 0.189 | 1/3 | 0.000 | 1/3 |
| recursive | observed | dense | 0.044 | 0.006 | 0.190 | 1/3 | 0.471 | 0/3 |
| recursive | two readings | legacy | 0.087 | 0.023 | 0.178 | 3/3 | 0.000 | 1/3 |
| recursive | two readings | recursive | 0.058 | 0.010 | 0.247 | 3/3 | 0.000 | 0/3 |
| recursive | two readings | dense | 0.059 | 0.014 | 0.246 | 2/3 | 0.372 | 1/3 |
| dense | observed | legacy | 0.095 | 0.007 | 0.153 | 2/3 | 0.480 | 1/3 |
| dense | observed | recursive | 0.014 | 0.005 | 0.206 | 1/3 | 0.480 | 1/3 |
| dense | observed | dense | 0.032 | 0.005 | 0.175 | 1/3 | 0.223 | 1/3 |
| dense | two readings | legacy | 0.071 | 0.010 | 0.144 | 3/3 | 0.480 | 0/3 |
| dense | two readings | recursive | 0.063 | 0.030 | 0.234 | 3/3 | 0.480 | 1/3 |
| dense | two readings | dense | 0.087 | 0.028 | 0.211 | 3/3 | 0.143 | 1/3 |

Monte Carlo standard errors use the independent matched dataset as the sampling unit. Early completion can affect interim estimates.

A fit passes when each prespecified contrast has split R-hat below 1.01 and both bulk and tail ESS of at least 400. Each estimate enters the table regardless of this diagnostic.

[Recovery for 21 response ordinates](snapshots/matched-03/recovery.csv) · [Paired differences in squared errors with MCSE](snapshots/matched-03/paired.csv) · [Replication-level estimates and posterior intervals](snapshots/matched-03/targets.csv.gz) · [Task IDs, seeds and SHA-256 digests](snapshots/matched-03/checkpoints.csv)
