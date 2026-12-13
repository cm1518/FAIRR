# Pilot results for the two-shock design

Each row covers the same eight specifications on one held-out set of innovations and measurement errors. The four chains ran for 120,000 sweeps each with half for warmup. Thinning kept 400 draws per chain. A fit passes when every free impact contrast and both target contrasts at lag three have R-hat below 1.01 and bulk and tail ESS at least 400.

| Sampler | Fits passing / 8 | Contrasts passing / 44 | Severe misses / 44 | Cross-impact passing / 4 | Median fit seconds |
|---|---:|---:|---:|---:|---:|
| baseline | 0 | 24 | 8 | 3 | 204.5 |
| column | 0 | 23 | 3 | 3 | 185.1 |
| transport | 0 | 22 | 9 | 3 | 182.1 |
| both | 0 | 23 | 5 | 3 | 214.8 |

A severe miss has R-hat at least 1.05, ESS below 100 on either measure, or an undefined diagnostic. The cross-impact is the activity response asymmetry to the second shock, estimated in the four dense fits. The recursive estimator fixes it at zero. The 44 free contrasts include five per recursive fit and six per dense fit.

## Where the chains mixed slowly

The price response asymmetry to shock 1 at lag three passed in 0 of 32 fits. Bulk ESS ranged from 36.4 to 330.6. Its true value is 0.22. The next table reports median bulk ESS across four fits per input. The last two columns refer to the activity impact asymmetry to shock 2 in one difficult case, dense truth, dense estimation and two weak readings. Its true value is 0.16.

| Sampler | Lag 3 ESS, observed | Lag 3 ESS, weak readings | Cross-impact R-hat | Cross-impact bulk ESS |
|---|---:|---:|---:|---:|
| baseline | 116.3 | 78.1 | 1.189 | 14.8 |
| column | 238.3 | 105.2 | 1.087 | 31.6 |
| transport | 174.8 | 91.8 | 1.290 | 10.7 |
| both | 264.9 | 128.6 | 1.209 | 13.8 |

These data selected the production sweep counts. The specifications share the same simulated noise, and CRC host speeds vary. Use the independent production replications to judge efficiency and recovery.

To reproduce this report from the repository root, run `Rscript --vanilla validation/square_crc/pilot/summarize.R PATH_TO_PILOT_CHECKPOINTS` on a local copy of the cluster's `runs/pilot/checkpoints` directory. The script checks the archived hashes and recalculates the diagnostics from all 32 sets of chain traces.

[Per-contrast diagnostics](contrasts.csv) · [Proposal acceptance](acceptance.csv) · [Fit timing and worst diagnostics](../records/pilots.csv) · [Production design](../README.md)
