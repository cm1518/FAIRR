# Factor FAIR on a FRED-QD-sized simulated panel

All **208 planned four-chain fits returned**, covering 52 matched replications under each truth.

Each dataset contains 245 indicators observed for 271 quarters. Two factors respond to one target shock and two background innovations. All four fits in a replication share the same shocks and measurement errors. The oracle observes the target. The other estimator infers it from the panel and two readings with true reliability 0.25 each.

## Can the estimator detect asymmetry?

The prespecified contrast is the positive minus negative signed target slope for the first anchor at horizon 3. Its true value is zero under symmetry and 0.743 under asymmetry. Excluding zero from the central 90% posterior interval is a false positive in the symmetric design and a detection in the asymmetric design.

| Truth | Shock input | Returned/planned | Mean | RMSE | Coverage | Excluded zero | MCSE | Passed/returned |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Symmetric | Observed shock | 52/52 | 0.015 | 0.196 | 76.9% | 12/52 (23.1%) | 5.9% | 40/52 |
| Symmetric | Two weak readings | 52/52 | -0.030 | 0.328 | 90.4% | 5/52 (9.6%) | 4.1% | 13/52 |
| Asymmetric | Observed shock | 52/52 | 0.601 | 0.194 | 61.5% | 51/52 (98.1%) | 1.9% | 46/52 |
| Asymmetric | Two weak readings | 52/52 | 0.495 | 0.305 | 75.0% | 33/52 (63.5%) | 6.7% | 32/52 |

The pass count requires split R̂ below 1.01 and both bulk and tail effective sample sizes of at least 400 for this contrast. Monte Carlo standard errors use independent datasets. [Target estimates and diagnostics](results/target_recovery.csv)

## Responses across the panel

Each cell shows RMSE / coverage over all 243 nonanchor indicators and horizons 0–8. Within each dataset the score weights every indicator and horizon equally. The +1 and −1 unit responses use 95% intervals. Adding those two responses gives the signed-slope difference, which uses a 90% interval.

| Truth | Shock input | Response to | +1 | −1 | Signed difference |
| --- | --- | --- | --- | --- | --- |
| Symmetric | Observed shock | Target | 0.064 / 95.4% | 0.068 / 93.5% | 0.102 / 90.0% |
| Symmetric | Observed shock | Background 1 | 0.064 / 97.0% | 0.064 / 96.6% | 0.085 / 95.4% |
| Symmetric | Observed shock | Background 2 | 0.065 / 95.1% | 0.063 / 96.4% | 0.073 / 95.4% |
| Symmetric | Two weak readings | Target | 0.104 / 96.8% | 0.107 / 97.1% | 0.154 / 95.9% |
| Symmetric | Two weak readings | Background 1 | 0.127 / 95.4% | 0.127 / 95.1% | 0.172 / 94.4% |
| Symmetric | Two weak readings | Background 2 | 0.094 / 97.1% | 0.099 / 97.9% | 0.117 / 98.1% |
| Asymmetric | Observed shock | Target | 0.070 / 93.3% | 0.072 / 91.8% | 0.115 / 85.7% |
| Asymmetric | Observed shock | Background 1 | 0.068 / 96.9% | 0.067 / 96.4% | 0.083 / 95.9% |
| Asymmetric | Observed shock | Background 2 | 0.064 / 96.0% | 0.057 / 97.5% | 0.073 / 95.9% |
| Asymmetric | Two weak readings | Target | 0.119 / 93.0% | 0.110 / 94.5% | 0.187 / 87.6% |
| Asymmetric | Two weak readings | Background 1 | 0.110 / 96.2% | 0.106 / 96.2% | 0.140 / 96.2% |
| Asymmetric | Two weak readings | Background 2 | 0.089 / 98.7% | 0.098 / 98.3% | 0.117 / 98.1% |

[Curve averages and Monte Carlo errors](results/panel_curves.csv) · [Estimates by horizon](results/panel_horizons.csv)

## Factor and shock histories

Correlations compare posterior mean and true factor histories on the 263 likelihood dates. The Brier score averages squared errors in the probability of a positive shock. Lower values indicate greater accuracy. The supplied target has Brier score zero by construction.

| Truth | Shock input | Factor 1 corr. | Factor 2 corr. | Target Brier | Background 1 Brier | Background 2 Brier | Readings-only target Brier |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Symmetric | Observed shock | 0.998 | 0.996 | 0.000 | 0.062 | 0.070 | — |
| Symmetric | Two weak readings | 0.998 | 0.996 | 0.160 | 0.129 | 0.107 | 0.185 |
| Asymmetric | Observed shock | 0.997 | 0.997 | 0.000 | 0.063 | 0.070 | — |
| Asymmetric | Two weak readings | 0.997 | 0.997 | 0.164 | 0.107 | 0.122 | 0.185 |

The readings-only benchmark uses the exact Gaussian conditional sign probability given both readings and their true calibration. [History scores](results/path_recovery.csv)

The paired change in target Brier score from the readings-only benchmark to the fitted panel model was -0.025 (MCSE 0.001) under symmetric truth and -0.020 (MCSE 0.001) under asymmetric truth across the available datasets. [Paired differences](results/paired.csv)

## CRC runtime and memory

The plan budgeted 56.35 hours of parallel computation before its cutoff of 2026-12-13T16:15:00Z. The estimate allowed for 8 simultaneous fits and the submitted array limit was 16.

The first recorded production task started at 2026-12-10 18:20:06 UTC. The last recorded task exited at 2026-12-11 04:19:11 UTC. The observed worker window was 9.98 hours across 22 compute hosts.

Grid Engine recorded array submission at 2026-12-10 18:20:02 UTC. The first allocation took 0.00 hours. Submission through the last recorded worker exit took 9.99 hours.

The array finished 59.93 hours before the campaign cutoff.

The 208 returned fits consumed 560.28 aggregate R CPU hours, including forked chains. Median elapsed time per returned fit, including public summaries and scoring, was 1996.5 seconds. Concurrent tasks overlap in calendar time.

| Shock input | Fits | Median elapsed (s) | Median CPU (s) | Largest process RSS (MiB) | Largest tree PSS sample (MiB) |
| --- | --- | --- | --- | --- | --- |
| Observed shock | 104 | 1184.4 | 4337.0 | 905.2 | 899.4 |
| Two weak readings | 104 | 4866.4 | 18819.8 | 911.7 | 881.5 |

GNU time recorded a maximum single-process RSS of 911.7 MiB across 208 task records. The highest five-second sample of whole-process-tree PSS was 899.4 MiB across 208 task records. PSS apportions shared pages across processes and can miss short-lived peaks. Summing RSS across forked chains counts shared pages repeatedly.

[Realized compute resources](results/realized_resources.csv) · [Plan outcomes](results/attempts.csv)
