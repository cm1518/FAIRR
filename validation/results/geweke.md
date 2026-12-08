# Geweke joint-distribution check

Both compiled FAIRR models preserved the tested prior-predictive moments within the precision of the experiment. A one-period error in the shock alignment produced a detectable discrepancy for both models in both rounds.

| Round | K | Production paths | Production moments flagged | Smallest adjusted p | Shifted-lag paths | Shifted-lag moments flagged | Smallest adjusted p |
|---|---:|---:|---:|---:|---:|---:|---:|
| Initial | 1 | 256 | 0 / 13 | 1.00 | 64 | 4 / 13 | 0.000137 |
| Initial | 2 | 256 | 0 / 19 | 0.0769 | 64 | 3 / 19 | 0.000395 |
| Holdout | 1 | 2,048 | 0 / 13 | 0.834 | 256 | 6 / 13 | 2.77e-20 |
| Holdout | 2 | 2,048 | 0 / 19 | 0.696 | 256 | 11 / 19 | 2.51e-25 |

Each test compares the mean over direct prior-predictive draws with the mean after two successive data and posterior updates. All paths start independently. The standard error uses the within-path difference across independent paths. For each round we apply Holm's procedure at 5% across all 32 moments in the production arm, and separately across the 32 control moments. The CSVs include marginal 95% intervals for the differences. The holdout had approximately 80% power to detect changes of 0.026 to 0.127 direct-simulation standard deviations, depending on the moment, using a two-sided Bonferroni threshold and the measured standard errors. These estimates concern the tested moments and this two-cycle transition.

The largest production difference in the initial round in units of Monte Carlo error was for the two-component model's bounded noise scale, 3.07 standard errors (raw p = 0.0024, adjusted p = 0.0769). The holdout used a disjoint seed range, eight times as many paths, and a more conservative tuning rule in response to the initial run's divergences. We fixed its size and tuning rule before running it. In the holdout the largest absolute production difference across all 32 moments was 0.073 direct-simulation standard deviations. The one-period control changed the mean bounded noise scale by 10.53 and 12.07 Monte Carlo standard errors for the one- and two-component models, respectively.

## Model and experiment

The test conditions on one fixed shock series, 28 dates, six lags, and fixed prior hyperparameters. The R reference simulator generates observations at the final 22 dates with a one-sided convolution and independent normal errors. The reference samples positive widths by rejection. With two components it redraws both centers until the second exceeds the first, matching the joint restricted normal prior in the Stan target. The exponential noise scale has mean one. The public wrappers estimate the prior scale from the outcome, and the VAR wrapper also estimates the shock and prior locations. Those preprocessing choices require separate checks.

Each path starts with an exact prior draw and simulated observations. It makes eight NUTS transitions in the installed FAIRR Stan model from that draw, refreshes all fitted observations at the resulting parameter value, and makes eight more transitions. Tests use bounded first and second moments of every parameter, three ordinates of the response curve, the transformed standardized residual sum of squares, and the shock projection of the standardized residual. For the control, the fitting code delays the shock one date and the independent data and moment calculations keep their original alignment. This exercises the joint-distribution invariance argument in [Geweke (2004)](https://doi.org/10.1198/016214504000001132).

Both rounds used a unit mass matrix and disabled adaptation. Each round used independent pilot data to choose a step-size multiplier. The step size within each posterior block also scales with a residual estimate computed only from that block's observed data. The holdout pilot compared 0.15, 0.08, and 0.04 using 64 pilot paths per candidate and model. It selected 0.08 for both models. The holdout criterion required mean acceptance at least 0.98 and at most 0.1% divergent updates, with a fallback to the smallest multiplier. Its maximum tree depth was 12.

| Round | K | Production transitions | Divergences | Tree-depth hits | Unchanged eight-transition blocks |
|---|---:|---:|---:|---:|---:|
| Initial | 1 | 4,096 | 8 | 14 | 0 / 512 |
| Initial | 2 | 4,096 | 27 | 23 | 1 / 512 |
| Holdout | 1 | 32,768 | 11 | 70 | 0 / 4,096 |
| Holdout | 2 | 32,768 | 21 | 128 | 0 / 4,096 |

All reporting paths contributed to the results, including paths with divergent transitions. The deliberately shifted control had more divergences, with 105 and 107 out of 4,096 holdout transitions. The experiment checks invariance starting from exact draws. Fits started from arbitrary values can still mix poorly, particularly when widths or the noise scale approach zero.

## Reproduction

Install FAIRR from source and run these commands from the repository root with that installation on the R library path.

```sh
Rscript --vanilla validation/geweke.R initial 2
Rscript --vanilla validation/geweke.R holdout 2
```

The two-worker runs took about 5 and 46 seconds on this machine, excluding the package build. Both used R 4.5.1, FAIRR 1.0.1 and RStan 2.32.7. Each round writes three files with prefix `geweke_initial_` or `geweke_holdout_`. The moments and diagnostics CSVs contain the comparisons, uncertainty, and sampler behavior. The paths RDS stores the fixed design, per-path seeds, initial and final parameters, moment pairs, sampler diagnostics and R session information. The holdout RDS also stores the tuning and replication settings. Replaying one saved path per round, model and arm reproduced all eight records exactly.
