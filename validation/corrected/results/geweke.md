# Posterior-simulator validation for FAIRjoint

None of the 98 tested moments showed a discrepancy after adjusting for multiple testing. Delaying one shock history by one period in the fitted model produced detectable discrepancies in every configuration. For the two signed curves the experiment delayed only the negative-shock history.

| Gaussian components | Curves | Production moments flagged | Smallest adjusted p | Shifted-lag moments flagged | Smallest control adjusted p | Production divergences | Production tree-depth hits |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 0 / 13 | 1.000 | 7 / 13 | 3.37e−21 | 14 | 26 |
| 1 | 2 | 0 / 27 | 0.404 | 11 / 27 | 4.96e−12 | 18 | 49 |
| 2 | 1 | 0 / 19 | 0.480 | 11 / 19 | 5.93e−26 | 34 | 366 |
| 2 | 2 | 0 / 39 | 1.000 | 8 / 39 | 7.27e−16 | 27 | 401 |

Each row includes 2,048 independent production paths with 32,768 NUTS transitions and 256 independent shifted-lag control paths. The tests use paired Monte Carlo standard errors across paths and Holm adjustment at 5% over all 98 moments within each arm. The largest observed difference among production moments was 0.084 direct-simulation standard deviations. Using the measured standard errors and a two-sided Bonferroni threshold, the minimum detectable shift for 80% power ranged from 0.026 to 0.132 of the corresponding reference standard deviation. The experiment retained every path. The 93 divergent transitions and 842 tree-depth hits limit what one can infer about exploration from arbitrary initial values. [Moment estimates and Monte Carlo errors](geweke_moments.csv) · [Transition and pilot diagnostics](geweke_diagnostics.csv)

## Experiment

The independently coded R simulator draws a coefficient triple for each component of each curve and one common noise scale. It rejects negative widths and redraws both peak locations if their order is reversed. It evaluates unit-height Gaussians using ratios of normal densities and uses a time-series convolution to form the mean. The shock design and prior hyperparameters remain fixed. With asymmetric shocks, both signed histories contribute to each simulated response. A fixed intercept and time trend are projected out in orthonormal coordinates. This leaves 28 fitted coordinates from 36 original dates and six lags.

Each direct draw specifies parameters and data. Starting at that exact parameter draw, the code makes eight nonadaptive NUTS transitions in the compiled FAIRjoint model, draws fresh data at the resulting state, and makes eight further transitions. It compares the starting and ending joint moments using the independent path as the sampling unit. Moments cover the first two powers of bounded transforms of every parameter, three curve ordinates per sign, the standardized residual energy, and sign-specific shock projections. The two-curve configurations add cross-sign products and a middle-horizon contrast. The procedure tests the likelihood and priors conditional on the design and fixed hyperparameters. Sampling behavior from the public wrappers' starting points and recovery after preprocessing are assessed separately. [Geweke (2004)](https://doi.org/10.1198/016214504000001132)

The number of paths and comparisons was fixed before the production run. Each configuration uses a separate 64-path pilot with candidate step-size multipliers of 0.15, 0.08 and 0.04. The largest candidate with mean acceptance of at least 0.98 and at most 0.1% divergent transitions is selected, with the smallest as fallback. Within each posterior block the step size also depends on the observed residual dispersion. Both the pilot settings and the block's data are fixed throughout its eight transitions.

## Reproduction

With the corrected FAIRR package installed, run from the repository root.

```sh
Rscript --vanilla validation/corrected/geweke.R 2
```

The campaign took 4.38 minutes using two workers, R 4.5.1, FAIRR 1.0.1.9000, and RStan 2.32.7. Paths carry explicit seeds and retain the initial and final parameter vectors, both sets of moment measurements, and the diagnostics for each update block. A fresh R process replayed path 19 exactly for each model and control combination. [Paired path records and session information](geweke_paths.rds)
