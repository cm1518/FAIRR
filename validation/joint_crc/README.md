# Joint parameter updates on FRED-QD-sized panels

This experiment repeats the [previous CRC study](../impact_crc/results/RESULTS.md) with `parameter_update = "joint"` and `shock_update = "current"`. Every fit retains the original single-shock draws and adds a joint proposal for each factor's impact and lag curve in response to each shock. The [local benchmark](../factor_fair/joint_sampler/README.md) motivated this choice. The package defaults are unchanged.

## CRC submission

The [job receipt](records/jobs.tsv) records the December 11, 2026 launch at 10:08 p.m. EST. Build **1936949** completed before submission. Production array **1936955** started with 16 active fits and 260 waiting. Verification job **1936956** depends on the full array. The computation cutoff is **December 14, 2026 at 10:05 p.m. EST** (December 15 at 03:05 UTC). These counts describe the launch.

The isolated CRC directory is `/users/cmatthes/FAIRR_joint_crc_20261212`. Logs are under `logs/`, fit checkpoints under `runs/report/checkpoints/`, and the final comparison will be in `runs/reductions/1936955.1936956/tables/SAMPLER.md`. The reducer runs on CRC even when the local SSH session has ended.

[Scientific inputs](records/campaign.sha256) · [Report scripts](records/publication.sha256) · [R environment](records/environment.txt) · [Compiled library checksum](records/native.sha256)

## Matched comparison

The 23 simulated datasets each have 245 indicators, 271 dates, two factors and eight quarterly lags. Each dataset enters 12 asymmetric fits. The design crosses recursive and dense impact matrices with an observed target or two weak readings of reliability 0.25, and with legacy, free recursive and free dense estimators. The [original data generator](../impact_crc/design.R) and [scoring code](../large_panel_crc/score.R) are unchanged.

The [schedule](records/production.tsv) matches the first campaign's 276 fits one for one. The same data and chain seeds are used for each pair. The four chains run for 600,000, 2,400,000 or 4,000,000 sweeps each according to the [previous pilot's choices](records/selected.csv). Half the sweeps are warmup. Thinning keeps 400 draws per chain. The original pilot statistics in the schedule describe the original sampler. The new sampler does not repeat model selection or discard previously difficult panels.

The [comparison](compare.R) counts successful fits, failed tasks and missing checkpoints. It reports recovery for all matched returns, then measures efficiency for the lag-three slope contrast on pairs where both samplers achieve R-hat below 1.01 and bulk and tail ESS of at least 400. The stricter fit-level test also covers the target impact and, for dense fits, the cross-impact. The previous run passed that test in 107 of 276 fits. Elapsed times come from separate CRC runs, so machine load may differ.

## Runtime and delivery

The [budget](records/budget.csv) allows 1.95 times the earlier pilot's elapsed time per fit plus 60 seconds. This retains the earlier 1.5 safety factor and allows another 30% for joint proposals. Including 150 seconds per task for process overhead, the scheduling bound is 56.55 hours at eight continuously active four-core fits. The array can run up to 16 concurrently. Twelve hours are reserved for queueing and collection. The workers skip a task if its allowance would extend past the 72-hour cutoff. Queue delays can affect completion. The dependent verification job may finish after the cutoff.

The build installs a separate factor-only library, checks the design, runs the three joint sampler tests, and exercises all 12 specifications on small panels. The production worker records proposal counts and checks that the joint parameter update ran with single-shock draws. The reducer checks retained draws and published statistics, then compares them with the archived original fits. The earlier study's checkpoints and tables remain separate.

From the repository root, with an active CRC control connection, run `bash validation/joint_crc/collect.sh` to check progress or retrieve the verified results. A pending run returns code 75. After reduction the command verifies checksums and job identifiers, recomputes the paired comparison locally and puts the reports in `validation/joint_crc/results/SAMPLER.md` and `validation/joint_crc/results/RESULTS.md`. The cluster retains the individual fit checkpoints.
