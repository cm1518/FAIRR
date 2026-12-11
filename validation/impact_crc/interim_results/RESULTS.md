# Interim CRC recovery on complete matched datasets

Production job 1934368 has returned all 12 fits for **4 of 23 planned matched datasets**. This interim analysis uses 48 fits. Replication IDs are 1, 2, 3, 4.

Verified 2026-12-11 15:33 UTC. The production computation cutoff is 2026-12-13T20:41:54Z.

Each replication fits three estimators to two generating impact structures, with a known target or two noisy readings. Each panel has 245 series and 271 quarters. Eligibility depends on completion of all 12 cells. The final report uses every returned fit and records failures and missing tasks.

The true positive target impact is zero. The true horizon-three signed-slope contrast is 0.743. The background cross-impact is zero under recursive truth and 0.48 under dense truth.

| Truth | Target | Estimator | Target impact RMSE | RMSE MCSE | Lag-3 contrast RMSE | 90% intervals covering lag truth | Cross-impact RMSE | Fits passing mixing |
|---|---|---|---:|---:|---:|---:|---:|---:|
| recursive | observed | legacy | 0.098 | 0.009 | 0.200 | 1/4 | 0.000 | 0/4 |
| recursive | observed | recursive | 0.036 | 0.002 | 0.215 | 1/4 | 0.000 | 1/4 |
| recursive | observed | dense | 0.042 | 0.005 | 0.215 | 1/4 | 0.414 | 0/4 |
| recursive | two readings | legacy | 0.096 | 0.017 | 0.192 | 4/4 | 0.000 | 2/4 |
| recursive | two readings | recursive | 0.078 | 0.018 | 0.253 | 4/4 | 0.000 | 0/4 |
| recursive | two readings | dense | 0.081 | 0.020 | 0.247 | 3/4 | 0.391 | 1/4 |
| dense | observed | legacy | 0.094 | 0.005 | 0.196 | 2/4 | 0.480 | 1/4 |
| dense | observed | recursive | 0.013 | 0.004 | 0.237 | 1/4 | 0.480 | 2/4 |
| dense | observed | dense | 0.033 | 0.003 | 0.214 | 1/4 | 0.200 | 2/4 |
| dense | two readings | legacy | 0.085 | 0.014 | 0.167 | 4/4 | 0.480 | 0/4 |
| dense | two readings | recursive | 0.056 | 0.025 | 0.245 | 4/4 | 0.480 | 1/4 |
| dense | two readings | dense | 0.076 | 0.025 | 0.227 | 4/4 | 0.154 | 2/4 |

Monte Carlo standard errors use the independent matched dataset as the sampling unit. Early completion can affect interim estimates.

A fit passes when each prespecified contrast has split R-hat below 1.01 and both bulk and tail ESS of at least 400. Each estimate enters the table regardless of this diagnostic.

[Recovery for 21 response ordinates](snapshots/matched-04/recovery.csv) · [Paired differences in squared errors with MCSE](snapshots/matched-04/paired.csv) · [Replication-level estimates and posterior intervals](snapshots/matched-04/targets.csv.gz) · [Task IDs, seeds and SHA-256 digests](snapshots/matched-04/checkpoints.csv)
