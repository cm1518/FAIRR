# One matched calibration dataset

All 12 cells returned four chains on 245 series and 271 quarters. Each chain ran 120,000 sweeps and saved 400 draws after warmup. The dataset seed was 51300401 and the CRC pilot job was 1926803.

Activity has zero true positive target impact and a lag-three target contrast of 0.743. The contrast equals the positive slope minus the negative slope. The background cross-impact is the response of activity to a positive second background shock.

| Truth | Target input | Estimator | Estimated target impact | Estimated lag-3 contrast | True cross-impact | Estimated cross-impact | Lag-3 R-hat | All mixing checks passed | Fit minutes |
|---|---|---|---:|---:|---:|---:|---:|---|---:|
| recursive | observed | legacy | 0.142 | 0.537 | 0.000 | 0.000 | 1.012 | no | 3.8 |
| recursive | observed | recursive | -0.016 | 0.516 | 0.000 | 0.000 | 1.045 | no | 3.9 |
| recursive | observed | dense | 0.009 | 0.581 | 0.000 | 0.534 | 1.029 | no | 4.0 |
| recursive | two proxies | legacy | 0.100 | 0.637 | 0.000 | 0.000 | 1.081 | no | 4.4 |
| recursive | two proxies | recursive | -0.135 | 0.548 | 0.000 | 0.000 | 1.104 | no | 4.4 |
| recursive | two proxies | dense | -0.178 | 0.536 | 0.000 | 0.079 | 1.264 | no | 4.5 |
| dense | observed | legacy | 0.137 | 0.644 | 0.480 | 0.000 | 1.015 | no | 3.8 |
| dense | observed | recursive | 0.064 | 0.584 | 0.480 | 0.000 | 1.037 | no | 3.9 |
| dense | observed | dense | 0.056 | 0.549 | 0.480 | 0.854 | 1.081 | no | 4.0 |
| dense | two proxies | legacy | 0.124 | 0.700 | 0.480 | 0.000 | 1.089 | no | 4.4 |
| dense | two proxies | recursive | -0.111 | 0.627 | 0.480 | 0.000 | 1.169 | no | 4.4 |
| dense | two proxies | dense | -0.156 | 0.565 | 0.480 | 0.562 | 1.137 | no | 4.6 |

0 of 12 fits passed all prespecified diagnostics at this tier. Later calibration tiers may improve mixing. This is one dataset. Repeated-dataset coverage, bias and RMSE are reported separately in the production study.

The target table contains each posterior mean, interval, truth, R-hat and bulk/tail ESS. The paths table records sign probabilities through their Brier score and classification accuracy.
