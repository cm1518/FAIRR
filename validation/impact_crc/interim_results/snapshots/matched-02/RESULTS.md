# Interim CRC recovery on complete matched datasets

Production job 1934368 has returned all 12 fits for **2 of 23 planned matched datasets**. This interim analysis uses 24 fits. Replication IDs are 1, 2.

Verified 2026-12-11 14:58 UTC. The production computation cutoff is 2026-12-13T20:41:54Z.

Each replication fits three estimators to two generating impact structures, with a known target or two noisy readings. Each panel has 245 series and 271 quarters. Eligibility depends on completion of all 12 cells. The final report uses every returned fit and records failures and missing tasks.

The true positive target impact is zero. The true horizon-three signed-slope contrast is 0.743. The background cross-impact is zero under recursive truth and 0.48 under dense truth.

| Truth | Target | Estimator | Target impact RMSE | RMSE MCSE | Lag-3 contrast RMSE | 90% intervals covering lag truth | Cross-impact RMSE | Fits passing mixing |
|---|---|---|---:|---:|---:|---:|---:|---:|
| recursive | observed | legacy | 0.099 | 0.010 | 0.203 | 0/2 | 0.000 | 0/2 |
| recursive | observed | recursive | 0.035 | 0.002 | 0.228 | 0/2 | 0.000 | 1/2 |
| recursive | observed | dense | 0.046 | 0.009 | 0.230 | 0/2 | 0.429 | 0/2 |
| recursive | two readings | legacy | 0.095 | 0.035 | 0.211 | 2/2 | 0.000 | 0/2 |
| recursive | two readings | recursive | 0.054 | 0.017 | 0.292 | 2/2 | 0.000 | 0/2 |
| recursive | two readings | dense | 0.045 | 0.013 | 0.284 | 1/2 | 0.269 | 1/2 |
| dense | observed | legacy | 0.101 | 0.004 | 0.188 | 1/2 | 0.480 | 1/2 |
| dense | observed | recursive | 0.015 | 0.007 | 0.239 | 0/2 | 0.480 | 1/2 |
| dense | observed | dense | 0.033 | 0.008 | 0.209 | 0/2 | 0.141 | 1/2 |
| dense | two readings | legacy | 0.070 | 0.017 | 0.163 | 2/2 | 0.480 | 0/2 |
| dense | two readings | recursive | 0.076 | 0.038 | 0.252 | 2/2 | 0.480 | 0/2 |
| dense | two readings | dense | 0.105 | 0.027 | 0.224 | 2/2 | 0.085 | 1/2 |

Monte Carlo standard errors use the independent matched dataset as the sampling unit. Early completion can affect interim estimates.

A fit passes when each prespecified contrast has split R-hat below 1.01 and both bulk and tail ESS of at least 400. Each estimate enters the table regardless of this diagnostic.

[Recovery for 21 response ordinates](snapshots/matched-02/recovery.csv) · [Paired differences in squared errors with MCSE](snapshots/matched-02/paired.csv) · [Replication-level estimates and posterior intervals](snapshots/matched-02/targets.csv.gz) · [Task IDs, seeds and SHA-256 digests](snapshots/matched-02/checkpoints.csv)
