# Can factor FAIR handle a FRED-QD-sized panel?

This study fits the public `factorfair()` estimator to 245 simulated indicators observed for 271 quarters. It measures computational cost, recovery of known response curves, and posterior mixing using the same dimensions as the October 2026 FRED-QD vintage.

## What the panel represents

Stock and Watson's diffusion-index application used 215 monthly U.S. predictors. The benchmark here has a comparable cross section and takes its quarterly time dimension from FRED-QD. [Stock and Watson (2002)](https://www.princeton.edu/~mwatson/papers/Stock_Watson_JBES_2002.pdf)

The October 2026 file contains 245 series from 1959Q1 through 2026Q3. Removing the two metadata rows leaves 271 dates. The raw data contain 2,157 missing observations, including 42 in the last quarter. Only 175 raw series are complete over all 271 dates. The simulation uses every date and series in a balanced panel. For an empirical fit, apply the series-specific stationarity transformations, choose consistent units, and supply a complete panel. `factorfair()` accepts missing readings of the external shock proxy. Its outcome likelihood requires finite observations in every supplied series. [October 2026 vintage CSV](https://www.stlouisfed.org/-/media/project/frbstl/stlouisfed/research/fred-md/quarterly/2026-10-qd.csv) · [McCracken and Ng on the construction and use of FRED-QD](https://www.stlouisfed.org/publications/review/2021/01/14/fred-qd-a-quarterly-database-for-macroeconomic-research)

The data vintage sizes the simulation. The estimates here concern a two-factor data-generating process. An empirical FRED-QD application must also choose a factor count and economically interpretable anchors. The SHA-256 checksum of the vintage used here is `be618c35f2d321ece4d3d77aa46f4af16a16718b912377813ec3f596cbcd49cb`.

## What identifies a factor FAIR fit?

For a panel with $r$ factors, $Y_t=\alpha+\Lambda f_t+e_t$. One target shock and $r$ independent standard-normal background innovations drive the factors. This archived benchmark uses `impact="legacy"`. The current sampler also supports free target impacts, dense background matrices and named priors. [Free-impact comparison](../impact_crc/README.md) · [Updated identification slides](../factor_fair/slides/identification/factor_identification.pdf)

The restrictions in the table describe the legacy configuration of the [R interface](../../R/factorfair.R), [measurement specification](../../R/fair-proxy.R), and [compiled sampler](../../src/factorfair.cpp).

| User choice | Restriction imposed |
|---|---|
| Which series anchor the factors, and in what order? | The $r$ selected rows of $\Lambda$ form $I_r$. Anchor $j$ has a unit loading on factor $j$ and zero loading on the other factors. Each anchor retains its own intercept and measurement error. Other series have free loadings. |
| How are the background shocks distinguished? | Their contemporaneous factor-impact matrix is lower triangular in the anchor order and has positive diagonal slopes. Under asymmetry this holds on each sign branch. For example, background shock 2 has zero impact on anchor 1. A nonanchor that loads on factor 2 can respond immediately. Lagged background responses are unrestricted in sign subject to their Gaussian curve shape. |
| Is the target observed? | A numeric `Z` conditions on an observed innovation. Its sign and magnitude are in the units supplied. The target can affect every factor on impact. The impact is the horizon-zero value of the estimated Gaussian curve. |
| Is an external instrument available? | One or two readings in `fair_proxy()` measure the **same** unit-variance latent target. Supply each loading's direction and either fix its reliability or give it a Beta prior. Reading errors are Gaussian, independent across readings and dates, and independent of structural and outcome shocks. The instrument has zero loading on all background shocks. |
| Can responses differ by shock sign? | `asym=TRUE` estimates two slopes. The effects of +1 and −1 shocks are $\psi_h^+$ and $-\psi_h^-$, so their sum measures asymmetry. The analyst can estimate either sign for each target amplitude. With one Gaussian per branch, a given factor's target slope keeps the same sign across horizons in each draw. Responses of nonanchors can cross zero when they combine factors. A background response has a separate impact coefficient and one Gaussian at positive lags. |
| Can I impose other sign or zero restrictions? | There is no interface for arbitrary sign restrictions on chosen series or horizons, user-selected impact or lag exclusion matrices, long-run restrictions, or narrative inequalities on past shocks. The implemented structural zeros come from the anchor rows, the background recursion, and the proxy exclusions. |

For example, a positive innovation to background shock 2 raises anchor 2 on impact, and a negative innovation lowers it. Both have zero contemporaneous effect on anchor 1. Switching the anchor order changes those timing assumptions. The panel-error covariance is diagonal, with a separate Gaussian error variance for each series.

For an instrument, reliability is the fraction of the reading's variance explained by the target. Write the standardized reading as $m_{jt}=d_j\sqrt{\rho_j}\,u_t+\sqrt{1-\rho_j}\,v_{jt}$, with loading direction $d_j\in\{-1,+1\}$. The marginal distribution of one Gaussian reading contains no information about its reliability. Two readings supply the correlation $d_1d_2\sqrt{\rho_1\rho_2}$, which identifies their reliability product. Fixing one share through external calibration identifies the other from that correlation. When both are free, the panel likelihood can supply information about the individual shares, and their priors influence how posterior mass is allocated across values consistent with the readings. [Proxy measurement model](../../R/fair-proxy.R)

## Why a large cross section is feasible

Conditional on the factors, each indicator requires a small loading regression. The sampler reuses the factor cross-product across all indicators and updates one idiosyncratic variance per series. It never inverts a 245-by-245 outcome covariance matrix. At a fixed factor count, adding a series adds one more regression and one more set of response summaries. Increasing the factor count also increases the size and number of the factor and shock updates.

Postprocessing matters at this scale. With two factors, three shocks, two signs, nine horizons, four chains, and 400 retained draws per chain, the measured-series response draws alone occupy about 162 MiB. The paired contrasts, summaries, and chain diagnostics require additional memory. An end-to-end benchmark includes this work. [Local resource measurement](local_benchmark.csv) · [R postprocessing](../../R/factorfair.R) · [Numerical sampler](../../src/factorfair.cpp)

## Monte Carlo design

Each dataset has two factors, one target, two background innovations, and eight quarterly lags. All 245 indicators enter the likelihood on quarters 9 through 271. Indicator blocks have different factor loadings and idiosyncratic variances. The first two indicators anchor the factors, and the third loads on both. These are synthetic indicators in stationary units. [Data-generating process](design.R)

Each replication reuses the same innovations, outcome disturbances, and readings across four fits. The target response is either symmetric or asymmetric. Each generated panel is fit once with the target observed and once with two noisy readings whose errors are independent. Each reading has population reliability 0.25. The proxy fit estimates both reliabilities under independent Beta(1,1) priors. All fits allow asymmetry. The primary estimand is the first anchor's positive minus negative target slope at horizon 3. Its truth is zero in the symmetric design and 0.743 in the asymmetric design. The study also scores other measured series, background shocks, shock histories, and parameter diagnostics. [Fit driver](run.R) · [Recovery scores](score.R)

## CRC runtime budget

The end-to-end budget is 72 hours, with a cutoff of December 13, 2026 at 16:15 UTC. Each fit has four chains. The production manifest is sized from full-dimension, compute-node pilot fits with the production warmup, thinning, and chain count. For the time allowance per fit, the planner multiplies the slowest of the four pilot cells by 1.5 and adds one minute. It sets aside 12 hours for queueing and collection and assumes only half the requested concurrency. It caps the number of matched replications at 100, which gives a worst-case Monte Carlo standard error of five percentage points for a single detection or coverage rate. Four fits contribute one matched replication. Pilot samples have separate seeds. [Budget calculation](plan.R)

Scheduling delays are outside the estimator's control. The compute-node job checks the remaining wall time before starting, and its timeout limits its execution to the campaign window. Cluster elapsed time, aggregate CPU time, chain diagnostics, and statistical recovery answer different questions and are reported separately.

A primary contrast passes the mixing check when rank-normalized split R-hat is below 1.01 and both bulk and tail effective sample sizes reach 400. The short timings use the same number of retained draws as the long fits so they include the same public postprocessing. Chain length is selected using held-out pilot datasets. Every returned reporting fit enters the recovery summaries, with diagnostic-qualified results shown separately.

### Compute-node pilot results

The table shows wall time inside the fit-and-score driver and diagnostics for the first anchor's horizon-3 contrast. Each column pair uses the same simulated innovations and measurement errors, with one held-out replication per truth. The compute jobs ran four chains concurrently and retained 400 draws per chain.

| Sweeps per chain | Shock input | Fit time, null / alternative | R-hat, null / alternative | Bulk ESS, null / alternative |
|---:|---|---:|---:|---:|
| 200,000 | Observed shock | 166 / 166 s | 1.044 / 1.016 | 122 / 224 |
| 200,000 | Two weak readings | 189 / 189 s | 1.247 / 1.118 | 14 / 26 |
| 1,000,000 | Observed shock | 646 / 645 s | 1.006 / 1.003 | 741 / 644 |
| 1,000,000 | Two weak readings | 711 / 718 s | 1.016 / 1.029 | 105 / 165 |
| 4,000,000 | Two weak readings | 5,092 / 5,161 s | 1.005 / 1.005 | 438 / 493 |

At one million sweeps, the largest single-process resident memory measurement across the four fits was 912 MiB. The largest five-second sample of proportional memory summed over the worker process tree was 858 MiB. These metrics account for shared pages differently, and sampling can miss a brief peak. Both observed-shock pilots passed the primary mixing threshold at one million sweeps. Both proxy pilots passed at four million sweeps, with tail ESS of 671 and 695. The four-million-sweep jobs ran on a different, slower node type. For the proxy fit the 90% contrast interval was [−0.656, 0.372] under symmetry and [0.192, 0.880] under asymmetry. Each interval describes a single held-out dataset. [Pilot timings and diagnostics](cluster/records/pilot_resources.csv) · [Pilot checkpoints](pilots)

### Production run

The calibrated budget is **52 matched replications, 208 fits, and 832 chains**. Each observed-shock chain runs one million sweeps and each two-reading chain runs four million. Half of each chain is warmup, and 400 draws are retained. Each dataset-level rate has a worst-case Monte Carlo standard error of 6.9 percentage points. The conservative compute allowance is 56.35 hours at eight simultaneous fits, with 12 more hours reserved for queueing and collection. At submission the array can use up to 16 simultaneous fits of four CPU slots each. [Production manifest](plans/production.tsv) · [Budget](plans/budget.csv) · [Four pilot timings used to set the budget](plans/confirmation_timings.csv)

Grid Engine accepted production array **1923517** at 18:20:02 UTC on December 10, 2026. The first 16 fits started three seconds later. Verification and reporting job **1923815** is dependent on the array. Both jobs use the December 13 cutoff. The CRC working directory is `/users/cmatthes/FAIRR_large_panel_crc_20261210`. Individual fit checkpoints are under `runs/report/checkpoints/`. After verification, the CRC report and tables are under `runs/reductions/1923517.1923815/tables/`. The local collector writes `RESULTS.md` and the `results/` directory here. [Submitted array](cluster/production.sge) · [Submitted verification job](cluster/production_reduce.sge) · [Job records](cluster/records/submissions.csv)

The single-run local collector checks for the CRC completion marker, verifies the transferred files by SHA-256, and recomputes the published statistics from the dataset-level scores. Its transfer needs the Mac's authenticated CRC session. If that session expires or the Mac restarts, the verified tables remain on CRC. To fetch them after reconnecting, run this command from the repository root. [Collection script](cluster/collect.sh)

```sh
bash validation/large_panel_crc/cluster/collect.sh --once /users/cmatthes/FAIRR_large_panel_crc_20261210 1923517 1923815 2026-12-10T18:20:02Z 2026-12-13T16:15:00Z
```

## Reproduce a fit

From the repository root with FAIRR installed, the following runs the asymmetric two-proxy pilot on four cores. The arguments after the replication number are total sweeps per chain, warmup, thinning interval, and cores. The driver saves the measured timings, configuration, seed, recovery scores, and primary contrast draws in a per-fit checkpoint.

```sh
Rscript --vanilla validation/large_panel_crc/run.R pilot /tmp/fairr-wide-example asymmetric two_weak_estimated 1 24000 12000 30 4
```

On CRC the standalone build uses the package's factor-estimator R and C++ sources and omits the scalar Stan modules. The build runs the existing numerical, API, and proxy-factor tests on a compute node. Production uses Grid Engine's `long` queue and `smp` environment. BLAS and OpenMP run single-threaded within each chain process. [Build script](cluster/build.sh) · [Array launcher](cluster/make_array.R) · [Compute-node worker](cluster/fit_task.sh) · [CRC batch-job documentation](https://docs.crc.nd.edu/new_user/submitting_batch_jobs.html)

To re-create the cluster build in a clean copy of the checkout, run these commands from its root on CRC, then wait for `runtime/BUILD_OK`. The dependency script uses the archived source checksums. Generate a new array script for the desired manifest and UTC cutoff with `cluster/make_array.R`. A dependent single-core job runs the verifier and builds the results report from the per-fit checkpoints. [Locked dependencies](cluster/records/dependencies.csv) · [Build environment](cluster/records/environment.txt) · [Estimator checksums](cluster/records/source.sha256) · [Reduction script](cluster/reduce.sh)

```sh
mkdir -p logs
module load R/4.5.2/gcc/11.5.0
Rscript --vanilla validation/large_panel_crc/cluster/dependencies.R runtime/cran
qsub validation/large_panel_crc/cluster/build.sh
```
