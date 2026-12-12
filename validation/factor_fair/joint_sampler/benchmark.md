# How do joint updates affect sampling efficiency?

**Start with the joint parameter proposal for a small symmetric model with an observed target.** The lag-three response passed the mixing checks on all three panels whenever the joint parameter proposal was enabled. It passed on none when that proposal was disabled. Using the joint parameter move alone gave a lower median runtime than using both moves.

For dense asymmetric models and models with two weak proxies, check the target effect across chains before interpreting the impulse responses. The block proposals can change several shock signs together even when the corresponding structural responses mix slowly. None of the 16 wide fits met the lag-three criteria. The short-run evidence does not justify changing the default sampler for these applications.

In the longer one-factor example, the joint parameter move alone improved bulk ESS per second by 14% and tail ESS per second by 12% for the lag-three contrast. Adding the shock update lowered both measures. This result applies to a single dataset and timing run.

## What the local experiment measures

Every simulated panel is fit four times with the same observations and the same four starting seeds. Each column below corresponds to a public `factorfair()` argument. All other settings, priors and identifying restrictions are held fixed within each comparison.

| Arm | `shock_update` | `parameter_update` |
|---|---|---|
| Current | current | current |
| Shocks | joint | current |
| Parameters | current | joint |
| Both | joint | joint |

The main quantity is the first anchor's response to the target shock three quarters later. In symmetric fits it is the shared slope. In asymmetric fits it is the difference between the two signed slopes, which equals the sum of the responses to +1 and −1 shocks. For a given quantity, each fit must have rank-normalized split R-hat below 1.01 and both bulk and tail effective sample sizes (ESS) of at least 400. The [paired table](results/benchmark_pairs.csv) reports ratios of ESS per second only when both the current and candidate samplers pass for that quantity. The [summary](results/benchmark_summary.csv) retains all returned fits in the descriptive statistics, including those with poor mixing.

## Matched datasets

The initial 64 fits use two factors and eight lags. The symmetric experiment simulates and fits shared slopes, with recursive background impacts. Its true lag-three target slope is 0.85. The asymmetric experiment uses dense impact matrices, a zero target impact on the first anchor and a true lag-three slope difference of 0.743. Both own background impacts are constrained to be positive, and the impact of the first background shock on the second anchor is negative on each branch.

Each experiment has three small panels with 12 indicators and 144 dates and one FRED-QD-sized panel with 245 indicators and 271 dates. Each panel is fit with a directly observed target and again with two noisy readings. Each reading has reliability 0.25, independently estimated under a uniform prior. The four chains run for 16,000 sweeps each, including 6,000 warmup sweeps. Thinning by 10 on small panels and by 25 on wide panels retains 1,000 and 400 draws per chain respectively. The short runs measure cost and screen for mixing problems. A single wide panel per design cannot establish repeated-sample recovery.

The four additional fits use the [delayed-response experiment](../impact_recovery/README.md), replication 1, with one factor, four indicators, 144 dates, five lags and a directly observed target. Each chain uses 120,000 sweeps, including 40,000 warmup sweeps, and retains every 40th draw. The true impact is zero on both branches. The true lag-three difference is 0.85.

<!-- BEGIN LOCAL BENCHMARK -->
## Short runs

64 of 64 short fits returned. Each entry gives the number passing the lag-three mixing checks, the median bulk ESS and the median elapsed seconds. Small panels have three matched datasets per design and wide panels have one. ESS estimates from poorly mixed chains are provisional.

| Panel, model and target | Current | Shocks | Parameters | Both |
|---|---:|---:|---:|---:|
| Small, symmetric, observed | 0/3, 359, 6.8 s | 0/3, 281, 7.7 s | 3/3, 840, 7.5 s | 3/3, 789, 8.6 s |
| Small, symmetric, two proxies | 0/3, 21, 9.2 s | 0/3, 77, 11.6 s | 0/3, 81, 10.4 s | 0/3, 165, 12.9 s |
| Small, dense asymmetric, observed | 0/3, 148, 12.0 s | 0/3, 132, 14.9 s | 0/3, 114, 14.3 s | 0/3, 196, 17.5 s |
| Small, dense asymmetric, two proxies | 0/3, 13, 14.9 s | 0/3, 36, 19.8 s | 0/3, 45, 14.9 s | 0/3, 49, 19.4 s |
| Wide, symmetric, observed | 0/1, 118, 43.0 s | 0/1, 58, 44.6 s | 0/1, 107, 45.0 s | 0/1, 107, 46.6 s |
| Wide, symmetric, two proxies | 0/1, 6, 47.8 s | 0/1, 44, 51.9 s | 0/1, 19, 38.2 s | 0/1, 23, 42.4 s |
| Wide, dense asymmetric, observed | 0/1, 9, 40.3 s | 0/1, 11, 44.0 s | 0/1, 12, 43.6 s | 0/1, 17, 47.3 s |
| Wide, dense asymmetric, two proxies | 0/1, 38, 48.4 s | 0/1, 6, 54.6 s | 0/1, 7, 50.1 s | 0/1, 7, 56.4 s |

0 of 48 short matched comparisons cleared the mixing checks in both arms for the lag-three target. These runs cannot establish an ESS-per-second gain on the main target. For other quantities, the [individual diagnostics](results/benchmark_targets.csv) report separate mixing checks.

On small panels, the dense model accepted a median 23.0% of asymmetric shock blocks with an observed target and 5.7% with two proxies. Among windows proposing a sign change the corresponding rates were 19.2% and 4.8%. On wide panels, the dense model accepted a median 67.6% of asymmetric shock blocks with an observed target and 10.4% with two proxies. Among windows proposing a sign change the corresponding rates were 47.6% and 3.2%. Joint parameter acceptance had a median of 25.5% across the short fits with this move.

## Longer one-factor comparison

The table follows the lag-three difference in signed slopes. Each ratio divides bulk ESS per second by the current sampler's value on the same data. The reported error is the Monte Carlo standard error of the posterior mean.

| Arm | Mean | MC error | R-hat | Bulk ESS | Tail ESS | Seconds | Bulk ESS/s | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Current | 1.0144 | 0.0038 | 1.0017 | 2396 | 3844 | 11.1 | 216.4 | 1.00 |
| Shocks | 1.0098 | 0.0036 | 1.0007 | 2567 | 3834 | 18.4 | 139.4 | 0.64 |
| Parameters | 1.0141 | 0.0033 | 1.0011 | 3156 | 4967 | 12.8 | 246.9 | 1.14 |
| Both | 1.0164 | 0.0034 | 1.0018 | 2982 | 4516 | 19.7 | 151.2 | 0.70 |

8 of 8 reported impact responses in the long runs passed the mixing checks. The 95% intervals included the true zero impact in 8 of those 8 reported responses.
<!-- END LOCAL BENCHMARK -->

## Data and reproduction

The 68 reported fits share a single binary fingerprint. A separate replay of the 17 current-sampler controls using the prior revision (`32da6fe`) gave identical retained parameter and midpoint shock traces, impulse-response summaries and innovation summaries. No joint update reported a numerical failure.

The [fit records](results/benchmark_fits.csv) include the input and first chain seeds, elapsed time, processor time, mean chain wall time and average milliseconds per sweep. Chain seeds are consecutive. End-to-end wall time includes native sampling, data transfer, construction of impulse responses and R diagnostics. The mean chain time is recorded inside each worker and excludes the R summaries. ESS per second uses end-to-end elapsed time. Both timings include warmup.

Two concurrent processes ran four chains each on one local machine, rotating arm order across matched cases. The measurements include competition between jobs for machine resources. A single timing difference can therefore reflect load as well as the algorithm.

The [target table](results/benchmark_targets.csv) contains posterior means, Monte Carlo standard errors, interval coverage, R-hat and bulk and tail ESS for each sampled quantity. It includes contemporaneous and lagged target effects, a background cross-impact, the first background innovation at the middle date and, when applicable, both proxy reliabilities and the target innovation at that date. The cross-impact is the response of the second anchor to the first background shock in recursive fits and the response of the first anchor to the second background shock in dense fits. The one-factor experiment has no cross-impact. Response intervals cover the middle 95% of draws, except for slope differences, which use 90%. Each reported response summary was reconstructed from retained coefficients and checked against the public result.

The [shock paths](results/benchmark_paths.csv) report recovery on likelihood dates, excluding the first H dates. The [proposal counts](results/benchmark_proposals.csv) pool post-warmup moves across the four chains. For asymmetric shock blocks, `shock_sign_change` counts windows containing at least one proposed sign change, while `shock_sign_coordinates` counts individual sign changes within those windows.

With this revision installed, run from the repository root in a Unix shell. The scripts use local scratch space for restartable checkpoints and never contact the cluster. The result directory below can be compared with the published CSV files. A new build produces a different binary fingerprint.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d)
dir=validation/factor_fair/joint_sampler
Rscript --vanilla "$dir/benchmark.R" "$work" current,both 4 &
first=$!
Rscript --vanilla "$dir/benchmark.R" "$work" shocks,parameters 4 &
second=$!
wait "$first" && wait "$second" &&
  Rscript --vanilla "$dir/benchmark_score.R" "$work" "$work/results" &&
  Rscript --vanilla "$dir/benchmark_report.R" "$work/results" "$work/benchmark.md"
```
