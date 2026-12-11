# Interim CRC recovery on complete matched datasets

Production job 1934368 has returned all 12 fits for **1 of 23 planned matched datasets**. This interim analysis uses 12 fits. Replication IDs are 1.

Verified 2026-12-11 14:45 UTC. The production computation cutoff is 2026-12-13T20:41:54Z.

Each replication fits three estimators to two generating impact structures, with a known target or two noisy readings. Each panel has 245 series and 271 quarters. Eligibility depends on completion of all 12 cells. The final report uses every returned fit and records failures and missing tasks.

The true positive target impact is zero. The true horizon-three signed-slope contrast is 0.743. The background cross-impact is zero under recursive truth and 0.48 under dense truth.

| Truth | Target | Estimator | Target impact RMSE | RMSE MCSE | Lag-3 contrast RMSE | 90% intervals covering lag truth | Cross-impact RMSE | Fits passing mixing |
|---|---|---|---:|---:|---:|---:|---:|---:|
| recursive | observed | legacy | 0.108 | unavailable | 0.200 | 0/1 | 0.000 | 0/1 |
| recursive | observed | recursive | 0.033 | unavailable | 0.217 | 0/1 | 0.000 | 0/1 |
| recursive | observed | dense | 0.036 | unavailable | 0.197 | 0/1 | 0.586 | 0/1 |
| recursive | two readings | legacy | 0.125 | unavailable | 0.197 | 1/1 | 0.000 | 0/1 |
| recursive | two readings | recursive | 0.033 | unavailable | 0.213 | 1/1 | 0.000 | 0/1 |
| recursive | two readings | dense | 0.029 | unavailable | 0.199 | 1/1 | 0.331 | 1/1 |
| dense | observed | legacy | 0.105 | unavailable | 0.210 | 0/1 | 0.480 | 1/1 |
| dense | observed | recursive | 0.003 | unavailable | 0.256 | 0/1 | 0.480 | 0/1 |
| dense | observed | dense | 0.040 | unavailable | 0.217 | 0/1 | 0.197 | 0/1 |
| dense | two readings | legacy | 0.086 | unavailable | 0.174 | 1/1 | 0.480 | 0/1 |
| dense | two readings | recursive | 0.003 | unavailable | 0.253 | 1/1 | 0.480 | 0/1 |
| dense | two readings | dense | 0.074 | unavailable | 0.189 | 1/1 | 0.120 | 0/1 |

For one dataset, RMSE is its absolute estimation error. Monte Carlo standard errors require at least two independent datasets.

A fit passes when each prespecified contrast has split R-hat below 1.01 and both bulk and tail ESS of at least 400. Each estimate enters the table regardless of this diagnostic.

[Recovery for 21 response ordinates](snapshots/matched-01/recovery.csv) · [Paired differences in squared errors with MCSE](snapshots/matched-01/paired.csv) · [Replication-level estimates and posterior intervals](snapshots/matched-01/targets.csv.gz) · [Task IDs, seeds and SHA-256 digests](snapshots/matched-01/checkpoints.csv)
