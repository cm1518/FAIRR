# Do longer U.S. factor FAIR chains agree?

This study changes the number of sampling sweeps and holds the U.S. joint likelihood, data, prior, sampler, tuning period and seeds fixed. It diagnoses the two-factor estimation exercise in Appendix D. The five-factor projections used for the main empirical estimates are a different exercise.

**Lengthening the chains did not resolve the disagreement.** None of the eight one-year responses passed the convergence checks after 24 million sweeps per chain. The longer runs provide 19 times as many draws after warmup. Even the largest bulk effective sample size was only 12.7. I would change the sampler before running these chains any longer. The [companion study](../us_mixing/README.md) compares seven alternatives.

## What did the extra sweeps buy?

Each row compares the first 2.4 million sweeps with all 24 million on CRC. The outcome is the sum of the responses to a positive and a negative unit shock, cumulated from impact through quarter three. The last column is the difference between the largest and smallest of four chain means, in log points for GDP and percentage points for unemployment.

| Shock | Outcome | R-hat at 2.4m | R-hat at 24m | Bulk ESS at 2.4m | Bulk ESS at 24m | Tail ESS at 24m | Spread at 24m |
|---|---|---:|---:|---:|---:|---:|---:|
| Monetary policy | GDP | 2.088 | 1.988 | 5.6 | 5.5 | 12.6 | 0.745 |
| | Unemployment | 2.074 | 1.989 | 5.6 | 5.5 | 12.1 | 0.540 |
| Military spending news | GDP | 2.602 | 2.726 | 4.7 | 4.6 | 23.9 | 0.852 |
| | Unemployment | 2.276 | 2.187 | 5.0 | 5.1 | 24.1 | 0.542 |
| Technology | GDP | 1.243 | 1.243 | 13.6 | 12.7 | 23.7 | 0.098 |
| | Unemployment | 2.604 | 2.687 | 4.7 | 4.7 | 23.8 | 0.441 |
| Oil supply news | GDP | 2.858 | 2.839 | 4.6 | 4.6 | 24.3 | 1.092 |
| | Unemployment | 2.762 | 2.824 | 4.6 | 4.6 | 24.2 | 1.023 |

Dropping the first half of the 24 million sweeps gives R-hats from 1.19 to 2.84. All eight gaps still fail. Dividing the draws after warmup into 19 disjoint windows of the original length gives zero passes in 152 comparisons. The extended run cost 38.7 core hours. All of these checks use the same 16 chains.

### Where do the chains get stuck?

* **All-impact proposal.** The sampler accepted zero of 91,195,587 attempts after warmup. The proposal standard deviation was one for each of the eight coefficients. Across the original saved draws the median conditional standard deviation was 0.00464. The [calculation and replay](impact-proposal.md) account for the whole vector and the correlation among its entries.
* **One factor and one shock.** Eight of 64 joint response blocks hit the minimum scale in warmup. The inflation response to the latent shock in fiscal chain 4 had 2,080 acceptances in 22.8 million attempts. A slope had the wrong sign in 22,797,914 attempts. Making the step for the lag shape smaller still left the independent linear coefficient draw exposed to this rejection.
* **Determinant signs.** Thirteen of 16 chains never switched orientation between consecutive sampling sweeps. Monetary chain 2 switched six times but spent just seven sweeps at negative orientation. Fiscal chain 2 switched 557,969 times. Neither pattern delivered agreement across chains.
* **Shock histories.** In monetary chains 2 and 4 the mean activity factors have correlation 0.987. The mean inflation factors have correlation −0.956, and the mean second shocks have correlation 0.190. For 34 of the 147 likelihood dates the two chains give opposing signs to this shock in over 95% of their respective draws. Their GDP gaps are −0.445 and 0.300 log points. Fixing the determinant sign alone would leave this discrepancy unexplained.

[Diagnostics](results/diagnostics.csv) · [Equal-length windows](results/fixed.csv) · [Chains](results/chains.csv) · [Orientation changes](results/orientation.csv) · [Histories](results/histories.csv) · [Proposals](results/proposals.csv) · [Ranks](results/ranks.csv) · [Batch means](results/blocks.csv)

## What went wrong in the original runs?

The outcome is the sum of the responses to innovations of +1 and −1 standard deviation. A year includes the shock quarter and the next three quarters. Each column below compares four independent chain means, with 1,200 saved draws per chain. These ranges measure numerical disagreement. They have no credible interval interpretation.

| Shock | GDP gap, log points | GDP R-hat | GDP bulk ESS | Unemployment gap, percentage points | Unemployment R-hat | Unemployment bulk ESS |
|---|---:|---:|---:|---:|---:|---:|
| Monetary policy | −0.39 to 0.36 | 2.09 | 5.6 | −0.26 to 0.28 | 2.07 | 5.6 |
| Military spending news | −0.27 to 0.15 | 2.60 | 4.7 | −0.03 to 0.24 | 2.28 | 5.0 |
| Technology | −0.03 to 0.06 | 1.24 | 13.6 | −0.23 to 0.22 | 2.60 | 4.7 |
| Oil supply news | −0.55 to 0.54 | 2.86 | 4.6 | −0.28 to 0.71 | 2.77 | 4.6 |

The four chains can each look stable and still disagree. For the fiscal GDP gap, splitting each chain in half and comparing the halves gives a diagnostic below 1.01 in all four cases. Comparing the four chains together gives 2.60. For oil, every draw in the lowest quarter of the pooled GDP distribution came from chain 1, and every draw in the highest quarter came from chain 4. A pooled mean near zero gives a misleading impression of symmetry.

The dense impact restriction requires the four possible mixed-column matrices to have nonzero determinants of the same sign **within a draw**. Both common signs are allowed. Fourteen of the original 16 chains never change this sign between retained draws. The sign refers to the orientation of the mapping from shocks to factors. It differs from the sign of a monetary or other observed shock on a given date. It also cannot explain all the disagreement. Monetary chains 2 and 4 both have positive determinants throughout the saved sample and give GDP gaps of −0.39 and 0.36.

[Original diagnostic windows](results/original.csv) · [Chain means](results/original_chains.csv) · [Pooled rank quartiles](results/original_ranks.csv) · [Trace summaries](results/original_blocks.csv)

## Experiment

The original four histories cover 155, 216, 240 and 180 consecutive quarters respectively. Each fit standardizes 209 series over the available history and conditions on one observed shock. Real GDP growth and the change in quarterly PCE inflation anchor two factors. There are two structural shocks. Both inflation slopes of the unobserved shock must be positive on impact. All other impact slopes are free subject to the common sign condition. There is one Gaussian per response and sign at lags 1 through 8. The sampler uses single-site innovation draws and the joint impact and FAIR proposal for one receiving factor and one shock at a time. The optional full-column and transport proposals are off, as in [the original estimation](../code/posterior.R).

| Setting | Original run | Extended run |
|---|---:|---:|
| Chains per shock | 4 | 4 |
| Total sweeps per chain | 2,400,000 | 24,000,000 |
| Adaptive warmup | 1,200,000 | 1,200,000 |
| Sampling sweeps | 1,200,000 | 22,800,000 |
| Spacing between saves | 1,000 | 1,000 |
| Saved draws per chain | 1,200 | 22,800 |

The archived local objects omit the complete latent histories and adaptive tuning state. The CRC jobs start fresh with the same seeds. Changes in architecture and numerical libraries can change individual paths. For 15 of 16 chains the saved one-year responses on the two platforms agree to within $10^{-8}$. For oil chain 3 they differ by as much as 0.056 log points for GDP and 0.174 percentage points for unemployment. To measure the effect of length, compare the first 2.4 million sweeps **on CRC** with the extended path of those same chains. All these comparisons share draws.

* The primary checks use four chains for each of the eight reported gaps. Each requires finite rank-normalized split R-hat below 1.01 and bulk and tail effective sample sizes of at least 400, as in the paper. See [Vehtari et al. (2021)](https://doi.org/10.1214/20-BA1221) and the [posterior package](https://mc-stan.org/posterior/reference/rhat.html). When chains disagree, ESS is too uncertain to use as a multiplier for a proposed run length.
* The cumulative comparisons stop at 2.4, 4.8, 9.6, 13.2 and 24 million total sweeps. They respectively use 1, 3, 7, 10 and 19 times the original number of sampling sweeps. Two further checks use only the last 12 million or last 1.2 million sweeps. Nineteen disjoint windows of 1.2 million sampling sweeps each separate length from where the sample lies along the path.
* Each update of the determinant diagnostic compares the common sign at the end of consecutive sweeps, including the transition out of warmup. Transient switches inside a sweep are unobserved. The original saved draws allow comparisons only at multiples of 1,000 sweeps. The extended runs report both counts separately.
* For each pair of chains, the history comparison counts likelihood dates at which the fraction of positive draws of the second shock exceeds 95% in one chain and is below 5% in the other. The eight presample dates are excluded. These fractions describe the paths visited by individual chains. They are unreliable as posterior probabilities when chains fail to mix.
* The measurement log likelihood conditions on each draw of factors, loadings, intercepts and variances. The joint log density adds the priors up to constants in variance and log-width coordinates. These two series are diagnostics. Neither gives weights for combining runs.

## Implementation and checks

[The C++ monitor](monitor.cpp) compiles the existing [FactorChain](../../src/factorfair.cpp) implementation and calls its unmodified sweep. It observes the common determinant sign after every sweep. It publishes batches of 600 retained draws without restarting the chain or adapting again. The warmup report stores the tuning parameters for comparison with every subsequent batch. The [preflight test](test.R) compares all saved states, the final state and random number stream, the joint proposal counters and responses with the original native implementation and the public package interface. It also repeats the calculation with different output spacing. The production workers use the copy of the source included at build time. The cluster installation from the square Monte Carlo supplies the reference implementation and R dependencies.

CRC used the directory `/users/cmatthes/FAIRR_us_length_20261213`. Job **1946478** performed the build, parity checks and a short end-to-end run. Array **1946481** started at 19:11 UTC on December 13, 2026. Tasks 1–4 correspond to monetary policy, 5–8 to fiscal news, 9–12 to technology and 13–16 to oil. Each task runs one independent chain on one core of the long queue. The logs are `logs/fair_us_len.o1946481.TASK`. The cluster retains the full response parameters, selected loadings and terminal state in `runs/1946481/TASK/`. Local collection retrieves diagnostics, receipts and logs. Raw data and individual draws stay outside the versioned research files.

[Staged checksums](records/campaign.sha256) · [Build identifiers](records/build.sha256) · [Test log excerpt](records/check.txt) · [CRC software](records/environment.txt) · [Reference native library checksum](../../validation/square_crc/records/native.sha256)

The two manifests refer to the original cluster files. The local environment listing removes trailing spaces. Collection verifies the original byte sequence.

### Recompute the checks

From the repository root, run the following with a current CRC connection to collect this particular job. Collection is read-only on the cluster and never submits a job. All 624 files passed the checks against the 16 task manifests. The independent calculation reproduced the split R-hat for all 208 comparisons of GDP and unemployment and checked both effective sample sizes against the individual draws.

```sh
bash paper/us_crc/collect.sh
cd paper
Rscript --vanilla us_crc/reduce.R final us_crc/results
Rscript --vanilla us_crc/verify.R us_crc/results cache/us-1946481/runs/1946481
```

To check the saved tables only, run `Rscript --vanilla us_crc/verify.R us_crc/results` in the paper directory. With the diagnostic batches available, the second argument above also checks R-hat from first principles and recomputes effective sample sizes from the individual responses. With the four original fits still in the paper cache, use `Rscript --vanilla us_crc/original.R us_crc/results` to recompute the original local diagnostic windows and `Rscript --vanilla us_crc/compare.R us_crc/results` to [compare the two platforms](results/platforms.csv).

### Run a fresh comparison

1. Follow the [paper replication instructions](../README.md) to install the R and Python dependencies and prepare the pinned input files. From the repository root run `PYTHON=/path/to/python bash paper/us_crc/stage.sh paper/cache/new-us-stage` with a fresh destination. The script extracts the baseline C++ sources from Git commit `56ce62b` and verifies them against the original CRC checksums. This keeps the length experiment reproducible after changes to the sampler.
2. Transfer that isolated tree to a new CRC directory. The inputs include only transformed series required for these fits. Verify the source manifest and native reference checksum. The cluster-specific paths are in [env.sh](env.sh). Use a matching FAIRR build and dependencies if the original directory is retired.
3. From that directory submit [build.sh](build.sh) through Grid Engine. Check the build log, runtime/TESTED and runtime/build.sha256. Only after successful tests, submit [worker.sh](worker.sh) once. Each file uses the job working directory. A fresh job requires updating the path and IDs in the collection and analysis scripts. Existing output directories are never reused by a worker.
4. The [local replay](replay.R) checks every saved response parameter and selected loading from the original 16 chains before using the full states to diagnose [the large impact proposal](impact-proposal.md). Run the commands below from the paper directory on the original platform with a fresh cache location. This check requires the original four cached fits. The calculation uses two local workers. To replay just one chain, append its task number to the replay command.

```sh
bash us_crc/compile.sh cache/us-local
Rscript --vanilla us_crc/replay.R cache/us-local cache/new-us-stage/input.rds cache/new-geometry
Rscript --vanilla us_crc/summarize_geometry.R cache/new-geometry us_crc/results
```
