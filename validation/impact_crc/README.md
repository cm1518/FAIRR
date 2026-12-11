# Separating impact from propagation in a FRED-QD-sized panel

This study compares three specifications of the factor FAIR model on the same synthetic data. Each panel has **245 indicators, 271 quarters, two factors, and eight quarterly lags**. Activity has zero target-shock impact and a delayed response. In one design the second background shock also moves activity immediately. The experiment measures how well each estimator recovers these effects when the target is observed and when two noisy readings measure it. The dimensions match the earlier FRED-QD benchmark. [Earlier large-panel benchmark](../large_panel_crc/README.md) · [Identifying restrictions and sampler slides](../factor_fair/slides/identification/factor_identification.pdf) · [Current CRC status and verified results](STATUS.md)

## The model comparison

The activity and price anchors fix the factor units. At positive horizons every specification uses a sign-specific Gaussian lag curve for each factor and shock. The table gives restrictions at horizon zero. A negative unit shock has the opposite sign of its negative-branch slope.

| Fitted model | Target impact | Background impact slopes |
|---|---|---|
| Legacy | Value of the estimated target lag curve extrapolated to horizon zero | Lower triangular on each sign branch with positive own impacts |
| Free recursive | Separate slope for each factor and sign | The same lower-triangular restrictions |
| Free dense | Separate slope for each factor and sign | Both diagonals positive and the price impact of background shock 1 negative on both branches. The activity impact of background shock 2 is estimated. |

For the dense model, all mixed-sign background matrices must have finite, nonsingular inverses and share a determinant sign. Economic labels come from the chosen restrictions and priors. The common orientation gives a unique background shock vector conditional on the matrices, factor history, target and presample innovations. For a proxied target, the sign remains uncertain. [Model and prior interface](../../man/fair_impact.Rd) · [Factor-model methods](../factor_fair/README.md)

Both truths give activity target slopes of zero on impact and a positive-minus-negative slope difference of 0.743 at lag three. The dense truth gives a positive second background shock an activity impact of 0.48. Under recursive truth this impact is zero. A numeric target supplies the simulated shock directly. The alternative supplies two independent noisy readings with population reliability 0.25 and estimates both reliabilities. Each replication crosses the two truths, the two target inputs and the three estimators. All 12 cells in a replication share innovations and measurement errors. [Generating process and scoring](design.R) · [Fit driver](run.R)

## What the calibration found

**Eight of 12 fits passed the prespecified checks at the selected chain lengths.** With dense truth, the dense estimator and two noisy readings, the positive cross-impact was 0.564 (truth 0.480), the positive target impact was −0.157 (truth zero), and the lag-three slope contrast was 0.574 (truth 0.743). This cell still failed the mixing criterion. Its otherwise identical observed-target fit passed. These estimates use one held-out panel. [All selected-tier estimates and uncertainty](selected_pilot/RESULTS.md)


On the first common dataset, all 12 four-chain fits ran at full panel size. At 120,000 sweeps per chain each fit took 3.8–4.6 minutes on the CRC. Under dense truth with two noisy readings, the free dense estimate of the positive cross-impact was 0.562 (truth 0.480), and its target impact estimate was −0.156 (truth zero). **Zero of the 12 fits met all prespecified mixing thresholds at this tier.** These numbers describe one calibration dataset. Repeated-dataset bias, RMSE and coverage require production replications. [All twelve calibration fits](pilot_results/RESULTS.md) · [Estimates, intervals and diagnostics](pilot_results/targets.csv) · [Historical shock and factor scores](pilot_results/paths.csv)

The chain-length rule uses calibration results on a held-out dataset. For each cell it selects the shortest completed tier that passes the prespecified R-hat and effective sample size criteria, or the longest completed tier if none passes. The checks require split R-hat below 1.01 and at least 400 bulk and tail effective draws for the target impact and lag-three slope contrasts and, in dense fits, the background cross-impact contrast. The production report includes failed checks and missing fits in the counts. Paired error comparisons use datasets observed under both estimators. [Timing pilot and eligibility](cluster/worker.sh) · [Budget calculation](cluster/plan.R) · [Production verification](verify.R)

## Production allocation

The CRC compute node completed planning but could not submit the production array. Future campaigns use a login-host waiter for submission after the planning job releases its tables. The [original dispatch record](cluster/records/stage02/) preserves the scheduler refusal. The login host dispatched the array on December 11 at 13:55:46 UTC. Reapplying the original deadline and identical timing rule to the remaining window reduced the plan from 31 to **23 matched datasets (276 four-chain fits)**. The new allocation leaves 42.50 budgeted compute hours and twelve hours for queueing and collection. With 23 independent datasets per cell, the worst-case Monte Carlo standard error for a coverage or detection rate is 10.4 percentage points. [Verified budget](cluster/records/planning/budget.csv) · [Cell-specific schedule and timing](cluster/records/planning/selected.csv) · [Production and reduction receipts](cluster/records/production-jobs.tsv)

## Runtime and collection

Grid Engine launched pilot array **1926803** on December 10, 2026 at 20:41:54 UTC. The compute cutoff is **December 13 at 20:41:54 UTC**. The planner uses measured per-cell wall time, a factor of 1.5, and one additional minute per fit. It budgets for eight simultaneous four-core fits, requests up to sixteen, and reserves twelve hours for queueing and collection. The cutoff prevents new fits from starting when their allowance exceeds the time remaining. A delayed held reducer can still publish completed checkpoints after the computation cutoff. [CRC status, job IDs and publications](STATUS.md) · [Launch receipt](cluster/records/launch.tsv)

The isolated CRC directory is `/users/cmatthes/FAIRR_impact_crc_20261210_stage02`. Pilot and production checkpoints are retained there. The build used the factor-only C++ package with the same sampler and R factor interface as this checkout. The recorded manifests distinguish the scientific build from the earlier engineering preflight. [Build and source fingerprints](cluster/records/build.tsv) · [Scientific sources](cluster/records/campaign.sha256) · [Publication scripts](cluster/records/publication.sha256)

The collector verifies the job IDs, source and binary fingerprints, output SHA-256 checksums, and report dimensions before publishing locally. Before the final reduction, every fully returned twelve-cell replication can enter a cumulative interim report. The report compares all estimators on the same datasets and records the number of outstanding replications. The final reduction also accounts for partially returned replications. For production the collector recomputes aggregates and paired comparisons from dataset-level scores. It refreshes the methods PDF when a new verified result arrives. The macOS job polls while the user is logged in and the CRC control connection remains available, through two hours after the compute cutoff. If a machine restart or an expired connection interrupts collection, open Terminal and run `python3 ~/.codex/skills/nd-crc-cluster/scripts/ndcrc.py connect --persist 60h`. Authenticate at the prompt. The registered collector resumes on its next poll. To retrieve a report immediately or after the automatic collection window, run the following from the repository root.

```sh
bash validation/impact_crc/cluster/collect.sh --once /users/cmatthes/FAIRR_impact_crc_20261210_stage02
```

The return code is 75 while a publication is outstanding. The first-tier results are saved in `pilot_results/`, completed matched replications are under `interim_results/`, and the final repeated-dataset report is in `results/`. Both publications retain their own verifiable job records. [Collector](cluster/collect.sh) · [Launch registration](cluster/schedule_collection.sh)
