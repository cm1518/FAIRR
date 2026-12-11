# Selected chain lengths on one matched CRC pilot dataset

The 12 fits use the same held-out innovations and measurement errors. Each has 245 series, 271 quarters, four chains and 400 saved draws per chain. The first chain length meeting the prespecified mixing criteria is selected. When no tier qualified, the longest completed tier enters the table. These are the pilot draws used to set production lengths.

The true positive target impact is zero. The true lag-three signed-slope contrast is 0.743. The background cross-impact is the activity anchor’s response to a positive second background innovation.

| Generating impacts | Target | Estimator | Million sweeps per chain | Target impact | Lag-three contrast | Cross-impact | True cross-impact | Lag-three R-hat | All checks passed |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| recursive | observed | legacy | 0.6 | 0.144 | 0.542 | 0.000 | 0.000 | 1.003 | yes |
| recursive | observed | recursive | 0.6 | -0.013 | 0.530 | 0.000 | 0.000 | 1.000 | yes |
| recursive | observed | dense | 4.0 | 0.040 | 0.586 | 0.468 | 0.000 | 1.005 | yes |
| recursive | two proxies | legacy | 4.0 | 0.080 | 0.642 | 0.000 | 0.000 | 1.007 | yes |
| recursive | two proxies | recursive | 2.4 | -0.160 | 0.626 | 0.000 | 0.000 | 1.008 | no |
| recursive | two proxies | dense | 2.4 | -0.166 | 0.655 | 0.161 | 0.000 | 1.038 | no |
| dense | observed | legacy | 0.6 | 0.135 | 0.648 | 0.000 | 0.480 | 1.003 | yes |
| dense | observed | recursive | 2.4 | 0.066 | 0.583 | 0.000 | 0.480 | 1.000 | yes |
| dense | observed | dense | 2.4 | 0.060 | 0.624 | 0.736 | 0.480 | 1.004 | yes |
| dense | two proxies | legacy | 2.4 | 0.094 | 0.714 | 0.000 | 0.480 | 1.009 | yes |
| dense | two proxies | recursive | 2.4 | -0.148 | 0.655 | 0.000 | 0.480 | 1.010 | no |
| dense | two proxies | dense | 2.4 | -0.157 | 0.574 | 0.564 | 0.480 | 1.021 | no |

8/12 selected fits passed the target-specific mixing checks. The four remaining cells are retained. Each point estimate and interval was independently reconstructed from the four chains and checked with the simulator truth and target-specific R-hat and ESS.

The complete table includes the two unit effects, the signed-slope difference, interval limits, and bulk and tail ESS for each target. The checkpoints contain the retained target traces and source fingerprints. [All targets](targets.csv) · [Pilot selection and checkpoint checksums](selected.csv) · [Rebuild and verification code](../selected_pilot.R)
