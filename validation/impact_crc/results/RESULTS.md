# Recovery at FRED-QD dimensions

The experiment returned 276 of 276 scheduled four-chain fits with 245 series, 271 quarters, two factors and eight lags. Each cell was assigned 23 matched datasets.

CRC pilot 1926803 began the 72-hour budget at 2026-12-10T20:41:54Z. Production 1934368 used 16 slots of four cores at maximum concurrency. The budget assumed 8 concurrent fits and reserved 12 hours for queueing and collection. The deadline was 2026-12-13T20:41:54Z.

8 of 12 held-out calibration cells met every prespecified mixing threshold. Across the returned production fits, 107 passed. All returned fits enter recovery estimates. There were 0 reported task failures and 0 further tasks without checkpoints.

The activity anchor has zero target impact on both branches. At three quarters the two signed slopes differ. The background cross-impact from shock 2 to the activity anchor is zero under recursive truth and 0.48 on the positive branch under dense truth.

| Truth | Target input | Estimator | Returned | Mixing passed | Target impact RMSE | Target lag-3 contrast RMSE | Lag-3 contrast coverage | Background cross-impact RMSE |
|---|---|---|---:|---:|---:|---:|---:|---:|
| recursive | observed | legacy | 23 | 8 | 0.079 | 0.174 | 52% | 0.000 |
| recursive | observed | recursive | 23 | 13 | 0.080 | 0.188 | 48% | 0.000 |
| recursive | observed | dense | 23 | 8 | 0.079 | 0.190 | 48% | 0.410 |
| recursive | two proxies | legacy | 23 | 11 | 0.098 | 0.265 | 78% | 0.000 |
| recursive | two proxies | recursive | 23 | 6 | 0.183 | 0.308 | 70% | 0.000 |
| recursive | two proxies | dense | 23 | 5 | 0.162 | 0.299 | 70% | 0.354 |
| dense | observed | legacy | 23 | 8 | 0.071 | 0.145 | 78% | 0.480 |
| dense | observed | recursive | 23 | 18 | 0.091 | 0.189 | 61% | 0.480 |
| dense | observed | dense | 23 | 10 | 0.086 | 0.189 | 61% | 0.224 |
| dense | two proxies | legacy | 23 | 6 | 0.092 | 0.277 | 78% | 0.480 |
| dense | two proxies | recursive | 23 | 8 | 0.169 | 0.283 | 78% | 0.480 |
| dense | two proxies | dense | 23 | 6 | 0.147 | 0.277 | 74% | 0.186 |

Impact RMSE uses the response to a +1 innovation. The lag-3 contrast is the positive signed slope minus the negative signed slope. The nominal credible level for this contrast is 90%. All recovery intervals and detection frequencies use data-level Monte Carlo variability.

The full recovery tables report bias, RMSE, coverage and Monte Carlo uncertainty for 21 selected response ordinates per cell. The paired comparisons report the first estimator’s squared error minus the second’s using their common datasets. Shock-path tables include target and background sign Brier scores and classification accuracy.

The archived status, pilot timings, per-cell runtime and memory, and per-dataset scores support independent verification. Sampled process-tree PSS apportions shared memory across the four forked chains. Maximum process RSS is recorded separately.

Recheck the published files from the repository root with `Rscript --vanilla validation/impact_crc/verify.R validation/impact_crc/results`.
