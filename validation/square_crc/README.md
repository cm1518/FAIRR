# Two factors, two structural shocks

This study compares four samplers on the same simulated panels of **245 indicators and 271 quarters**. The first two indicators anchor the factors, activity and prices. Both retain measurement error. The target is the first of two independent standard normal innovations. The second innovation is unmeasured. Neither the 245 idiosyncratic errors nor the instrument errors enter the count of structural shocks.

## December 2026 campaign

CRC launched production array **1943242** at 9:04 p.m. EST on December 12, 2026. **192 four-chain fits** cover six independent replications of eight specifications and four samplers. The array started with 16 active fits. The calculation cutoff is **8:55 p.m. EST on December 15**. Job **1943243** verifies and reduces the production checkpoints after the array finishes. The cluster directory is `/users/cmatthes/FAIRR_square_crc_20261213`.

[Preflight checks](records/validation.md) · [Job receipts](records/jobs.tsv) · [Held-out pilot results](pilot/README.md) · [Production schedule](records/production.tsv) · [Runtime budget](records/budget.csv)

At 120,000 sweeps, none of the 32 pilots reached 400 bulk effective draws for the price response asymmetry to shock 1 at lag three. For that contrast the combined sampler raised median bulk ESS from 116 to 265 with the target observed and from 78 to 129 with weak readings. All four samplers still struggled with the impact of shock 2 on activity when both truth and estimation were dense and the first shock was measured with error. The pilot used a single set of simulated innovations. It does not establish which sampler is most efficient.

The [calibration](records/selected.csv) assigned 2.4 million sweeps per chain to all observed-target fits and to recursive estimation under dense truth with weak readings. The remaining weak-reading fits receive 4 million sweeps per chain. These are 120 and 72 fits respectively. The scheduling bound is 57.36 hours at eight active fits. With only six independent replications per cell, the worst-case Monte Carlo standard error of a binary rate is 20.4 percentage points.

## Design

The [generator](design.R) uses the loadings, intercepts and measurement variances of the earlier wide panel. It draws exactly two structural innovations per quarter. The first eight quarters of shock history feed the likelihood for quarters 9 through 271. At lags 1 through 8 the two shocks use the two background curves in the [asymmetric factor experiment](../factor_fair/mc_design.R). The target uses raw positive and negative parts. The other shock's two signed parts are centered by their known means.

At horizon zero the dense data-generating process has the signed slopes

$$
B_0^+ = \begin{pmatrix} 1&0.48\\ -0.25&0.90 \end{pmatrix},
\qquad
B_0^- = \begin{pmatrix} 0.65&0.32\\ -0.15&1.15 \end{pmatrix}.
$$

The recursive design sets the upper-right entry to zero on both branches. A negative unit innovation has response $-B^-_{ij}$. The contrast $B^+_{ij}-B^-_{ij}$ is therefore the sum of the responses to opposite unit shocks.

| Anchor response | Horizon | Recursive contrast | Dense contrast |
|---|---:|---:|---:|
| Activity to target | 0 | 0.35 | 0.35 |
| Prices to target | 0 | −0.10 | −0.10 |
| Activity to shock 2 | 0 | 0 | 0.16 |
| Prices to shock 2 | 0 | −0.25 | −0.25 |
| Activity to target | 3 | −0.00464 | −0.00464 |
| Prices to target | 3 | 0.22 | 0.22 |

For each truth we fit both a recursive model with positive diagonal entries and a dense model. On each branch the dense fit restricts both diagonal slopes to be positive and the price slope of shock 1 to be negative. Its upper-right entry is free. All four mixed-sign impact matrices must be nonsingular with common determinant sign. Fitting recursive impacts under dense truth imposes a false zero. Reports keep this cell separate. The dense fit under recursive truth allows additional parameters while containing the true model.

Each specification uses either the realized target or two readings $m_{jt}=0.5\varepsilon_{1t}+\sqrt{0.75}\,\eta_{jt}$ with independent standard normal errors. The proxy fits estimate both reliabilities, each truly 0.25, with independent uniform priors.

### Checking the simulation

The [design test](check.R) recovers both innovations on every likelihood date from known coefficients, factors and the first eight shocks. It also checks the sensitivity of recovery to errors in past shocks. Let $M_s$ select the contemporaneous column of each shock according to its sign. Define

$$
K_{ij}=\max_s \sum_{h=1}^8 \max_{a\in\{+,-\}}
  \left|(M_s^{-1}B_h^a)_{ij}\right|.
$$

The continuous piecewise linear impact inverse has slope $M_s^{-1}$ within each region. Along a segment its change is a convex combination of those slopes applied to the change in the input. Each lagged signed response also has a secant slope between its two branch slopes. Thus the largest weighted absolute error over the previous eight dates bounds the current error after multiplication by $\max_i(Kw)_i/w_i$. For $w=(1,1)'$ in the recursive design and $(1.25,1)'$ in the dense design, these bounds are 0.866 and 0.909. This checks the two simulated systems. Estimation still has to recover the coefficients and histories from noisy data.

## Matched sampler comparison

Every fit uses `shock_structure = "square"`, `parameter_update = "joint"` and `shock_update = "current"`. The [driver](run.R) switches on each extra proposal independently.

| Arm | `column_update` | `transport_update` |
|---|:---:|:---:|
| baseline | FALSE | FALSE |
| column | TRUE | FALSE |
| transport | FALSE | TRUE |
| both | TRUE | TRUE |

Each replication has eight cells and 32 four-chain fits. Within a replication every design uses the same innovation and noise draws. Within a cell all four samplers use the same chain seeds, run length, half-length warmup and 400 retained draws per chain. Cell and sampler order are randomized independently of outcomes.

The [planner](plan.R) uses a separate 120,000-sweep pilot for each cell and arm. It checks the six listed contrasts, excluding the recursive model's fixed zero. The common production length is chosen by the most difficult free contrast across all four arms in the cell.

| Pilot results for every free contrast in every arm | Sweeps per chain |
|---|---:|
| R-hat below 1.03, bulk and tail ESS at least 100 | 600,000 |
| Otherwise, R-hat below 1.10, bulk and tail ESS at least 20 | 2,400,000 |
| Otherwise, including undefined diagnostics | 4,000,000 |

These thresholds select a budget tier. The actual convergence test requires **R-hat below 1.01 and bulk and tail ESS of at least 400** for each free contrast. A severe miss has R-hat at least 1.05, either ESS below 100 or a nonfinite diagnostic. An unexpected constant free estimate fails.

The 72-hour window starts with pilot submission. The planner scales pilot time by sweeps, using at least the median time for that arm and target input. It allows 1.5 times that projection plus 60 seconds per fit, another 150 seconds per task, twelve hours for queueing and collection and ten minutes for dispatch. It chooses the largest balanced replication count fitting the list-scheduling bound at eight continuously active four-core tasks. The array allows sixteen active tasks. Workers skip fits whose allowance exceeds the remaining time. Scheduler delays can leave incomplete fits or hold the final reduction beyond the cutoff.

## Reproduction and collection

From the FAIRR root with an updated installation, run

```sh
Rscript --vanilla validation/square_crc/check.R fits
bash validation/square_crc/stage.sh /path/to/fresh/stage
```

The first command tests all 32 combinations on small panels and reconstructs interim and complete results. Those short fits are software checks. The second command stages just the factor sources, scientific scripts and tests with a SHA-256 manifest.

Transfer the staged tree to a fresh CRC working directory. Submit `validation/square_crc/build.sh` in that directory. The build copies dependencies from the earlier impact campaign, compiles the local factor-only library and runs the native and interface checks. Once `runtime/SQUARE_OK` contains the build job ID, run `bash validation/square_crc/launch.sh BUILD_ID` once from the CRC login host. It submits the pilot and dependent calibration job. A login-host waiter dispatches production and reduction after calibration. Inspect `launch/jobs.tsv`, `launch/dispatch.log` and `plans/jobs.tsv` before any recovery attempt. The logs are under `logs/`, checkpoints under `runs/report/checkpoints/` and the final report under `runs/reductions/PRODUCTION.REDUCER/tables/RESULTS.md`.

With the remote root saved locally in `validation/square_crc/records/remote.txt` and the CRC control connection active, run

```sh
bash validation/square_crc/collect.sh
```

A pending job returns status 75. Add the argument `interim` during production to download completed checkpoints and recompute a snapshot locally with the R package `posterior`. This works independently of the held reducer. The final collector verifies checksums, plans and job IDs, then reproduces the summaries from dataset-level results before publishing locally.

The [reducer](reduce.R) reports all scheduled fits, failures, recovery, interval coverage, path correlations, sign accuracy, Brier scores, instrument reliability, runtime and proposal diagnostics. Signed unit responses use 95% intervals and asymmetries use 90% intervals. The paired effects use complete four-arm returns within each cell. The interaction is both minus column minus transport plus baseline, using log ratios for timing and ESS per second. Throughput comparisons require all four samplers to pass for the specific contrast. Standard errors reflect variation across replications. Observed target paths and imposed zeros cannot earn a mixing or shock-recovery success.
