# Do independent factor FAIR chains agree?

[Monetary policy slides](../slides/monetary/monetary.pdf) · [Signed responses, joint bands and replication](../slides/monetary/README.md)

**Only for monetary policy, and only with parallel tempering.** I would use the `tempered` specification for this two-factor monetary application. The four chains passed all 14 diagnostics. The more expensive `full` specification gave nearly the same answers. Both 95% intervals for the one-year monetary gaps include zero. I would withhold joint posterior estimates for fiscal news, technology and oil supply news. None of the eight samplers passed either primary check for these shocks.

This experiment holds the U.S. panel, priors and identifying restrictions fixed. Each specification has two factors, an observed target shock and one unobserved shock. It estimates separate impact matrices for the two signs, with one FAIR curve per response and sign at lags 1 through 8. The panel contains 209 series. The four histories have 155, 216, 240 and 180 quarters, respectively, including eight presample dates.

I compare the one-year responses of GDP and unemployment to innovations of opposite signs. If a positive unit innovation lowers GDP by 0.60 log points and a negative unit innovation raises it by 0.20 log points, the gap is −0.40. The calculation adds the two responses from impact through quarter three. Disagreement across chains about this sum is evidence of simulation error.

| Observed shock | Baseline R-hat | Tempered R-hat | Full R-hat | Round trips, tempered / full |
|---|---:|---:|---:|---:|
| Monetary policy | 2.088 / 2.074 | **1.0006 / 1.0009** | **1.0004 / 1.0004** | 77 / 129 |
| Military spending news | 2.602 / 2.276 | 1.237 / 1.271 | 1.161 / 1.160 | 0 / 3 |
| Technology | 1.243 / 2.604 | 1.302 / 1.373 | 1.369 / 1.438 | 3 / 4 |
| Oil supply news | 2.858 / 2.762 | 1.474 / 1.245 | 1.912 / 1.865 | 0 / 0 |

Each pair of R-hats gives GDP first and unemployment second. I require R-hat below 1.01 and at least 400 effective draws in both the bulk and tails. All methods use four chains of 2.4 million sweeps. A round trip follows a state from the posterior to a replica that ignores the panel and back after warmup. The last column sums such trips across the four chains of each method. Extending the baseline to 24 million sweeps still left all eight gaps below the convergence standard.

[Results by method](results/by_method.csv) · [Results by shock](results/comparison.csv) · [Methods and derivations](methods.md) · [Original proposal scale](../us_crc/impact-proposal.md) · [Longer baseline runs](../us_crc/README.md)

## What changes in the sampler?

| Label in the data | Updates in addition to the single-site shock and component draws |
|---|---|
| baseline | Joint response proposal and the original dense impact random walk |
| ellipse | Baseline with an elliptical slice update replacing the impact random walk |
| coupled | Baseline with correlated draws of the linear coefficients in each joint response proposal |
| local | Both changes |
| windows | Both changes and shock windows of up to nine dates |
| transport | Both changes and the joint move of a response column and the latent history |
| tempered | Both changes and parallel tempering |
| full | Both changes, windows, transport and parallel tempering |

The baseline and coupled specifications perturb all eight impact slopes at their prior scale with probability one quarter per sweep. The other six methods use their joint conditional covariance at those same opportunities. A slice update can search several angles before it finds admissible impacts. Its completion rate is therefore a poor measure of movement. The coupled proposal changes the response parameters for one receiving factor and one shock across both signs. Decreasing its scale reduces changes in the impact and amplitude coefficients as well as in the FAIR shapes. All local tuning stops after warmup.

## Why the monetary estimates are more reliable

For monetary policy both tempered specifications pass all 14 checks. The four chains agree closely on the one-year responses and on the sign probabilities of the latent shock. The median difference in the probability of a positive latent shock falls from 42 percentage points in the baseline to about 1.6 percentage points with tempering. The comparison first averages absolute differences across dates and then takes the median over the six pairs of chains. No date has opposing 95% sign classifications. The GDP and unemployment checks also pass in each of three disjoint windows of 400 draws per chain.

| Monetary model | GDP gap, log points | Unemployment gap, percentage points | Round trips per chain | Hours for the slowest chain | Allocated core hours |
|---|---:|---:|---:|---:|---:|
| Tempered | 0.091 [−0.064, 0.217] | −0.059 [−0.147, 0.048] | 16–21 | 6.39 | 167 |
| Full | 0.092 [−0.060, 0.226] | −0.059 [−0.152, 0.046] | 26–44 | 10.07 | 229 |

Brackets give central 95% posterior intervals. Each interval includes zero. The posterior means differ across methods by 0.0012 log points for GDP and 0.0008 percentage points for unemployment. The Monte Carlo standard errors of the GDP means are 0.00124 and 0.00106. The width of the posterior interval therefore reflects uncertainty about the response in this model even when simulation error is small. These results concern the two-factor likelihood conditional on the Romer and Romer series. They are separate from the paper's five-factor estimates.

The two samplers agree beyond these two means. Across [all 14 quantities](results/agreement.csv), the largest difference between the monetary means is 0.033 standard deviations. At any cutoff the fractions of monetary draws below it differ by at most 2.9 percentage points. The two [mean histories of the second shock](results/history_agreement.csv) have a correlation of 0.99998. The sign probabilities differ by 0.5 percentage points on average, compared with 8.3 for fiscal news, 11.1 for technology and 12.8 for oil.

The full method gives more effective draws per chain. The two methods deliver about 20 bulk effective draws per allocated core hour for either outcome. For a first monetary fit I would use **tempered**. It reached the same conclusion sooner on CRC. Timing varies across compute nodes. A new dataset still calls for independent chains and diagnostic checks.

## Where do the other chains disagree?

Each line below follows one chain after warmup. The four monetary lines nearly coincide in the last two columns. For technology and oil, chains can spend the entire sampling period on opposite sides of zero. The [unemployment results](figures/unemployment.png) show much the same problem.

![One-year GDP gap by chain and method. Only the two tempered monetary runs pass the convergence checks.](figures/gdp.png)

* **Military spending news.** With tempering, the mean histories of the second shock from chains 1, 2 and 4 have pairwise correlations above 0.998. Each has a correlation of about 0.10 with chain 3. Their [sign probabilities](results/histories.csv) differ from chain 3 by about 35 percentage points on average across dates. The four mean activity factors have pairwise correlations above 0.998. Agreement on the activity factor leaves considerable room for disagreement on the shocks that generate it.
* **Technology.** In the full specification the mean GDP gap is 0.662 in chain 3 and −0.287 in chain 4. Chain 3 accepted only 597 of 600,000 [proposed exchanges](results/exchanges.csv) with the temperature nearest the posterior. Each other chain accepted at least 146,000. All four used the same temperatures.
* **Oil supply news.** The full specification recorded 66,591,448 accepted exchanges and no round trips. If exchanges had succeeded independently at each pair's observed frequency, the [calculation](methods.md#how-much-do-neighboring-swaps-tell-us) would give about 5,773 trips. This comparison illustrates how misleading an average acceptance rate can be.

Every neighboring pair exchanged states in every run. Yet monetary policy accounts for 206 of the 216 [round trips](results/travel.csv). I would next test proposals that move between distinct histories of the second shock while allowing the measurement coefficients to adjust. A useful first check would be to integrate out the Gaussian intercepts and loadings in a proposed exchange, then redraw them conditional on the resulting history and temperature. The results here do not establish whether this would suffice.

## What the local changes fix

The original proposal to change all eight impact coefficients accepted zero of 4,801,318 attempts in the matched baseline. The elliptical update alone completed all 4,793,986 attempts, using 16,505,438 trial angles. Fifteen of 16 chains never changed determinant sign after warmup. A successful impact update conditional on the current history can leave a chain in the same part of the posterior.

Coupling the linear coefficients to the FAIR curves removed a different problem. In the baseline, eight of 64 response blocks ended warmup at the minimum tuning scale. With coupling, none did. With both local changes, the least active response block accepted 14.1% of proposals, up from 0.009% in the baseline. The GDP and unemployment checks still failed for all four shocks.

Moving the latent shocks more often also proved insufficient. The window algorithm accepted 21,641,435 proposals that changed at least one sign. Joint moves of the response column and history changed at least one sign 439,509 times. The two counts cover 16 chains each, with different numbers and sizes of attempted moves. They count local changes along a path. They say little about how much time independent chains spend near competing histories.

## Using the package

From the repository root, the [monetary example](run-monetary.R) reads the archived one-year estimates in base R.

```r
source("paper/us_mixing/run-monetary.R")
monetary_results()
```

To estimate the model on a fresh checkout, install FAIRR from this checkout and follow the [paper input instructions](../README.md#reproduce-the-estimates) through `make inputs`. From the repository root run `(cd paper && Rscript --vanilla us_crc/prepare.R cache/us-input.rds)` once. If you already staged the U.S. experiments, the example can reuse their `input.rds`.

```r
source("paper/us_mixing/run-monetary.R")
fit <- run_monetary()
annual_gaps(fit)
```

The short check uses four chains of 100 sweeps and all 96 temperatures. Expect unreliable effective sample sizes and failed convergence checks at this length. For a full local run use `fit <- run_monetary(production = TRUE, cores = 4L)` and then `annual_gaps(fit)`. This can take many hours. The example does not submit a cluster job.

The two local changes can be used separately. The example uses both. The U.S. panel `Y` contains standardized series. Divide the observed shock series `Z` by its standard deviation without subtracting its mean, to preserve the economic meaning of zero. Align the two inputs by quarter, including the eight presample dates. After [staging the U.S. data](../us_crc/README.md#run-a-fresh-comparison), the monetary inputs are available from the repository root as follows.

```r
x <- readRDS("paper/cache/new-us-stage/input.rds")$monetary
Y <- x$y
Z <- x$z
```

Set up the four chains. To run just the local changes, use `fit <- do.call(FAIRR::factorfair, args)` after this block. For the recommended monetary specification continue to the next block.

```r
impact <- FAIRR::fair_impact("dense", sign = c(
  "factor2:latent1:positive" = 1,
  "factor2:latent1:negative" = 1
))
args <- list(
  Y = Y, Z = Z, r = 2L, anchors = c("GDPC1", "PCECTPI"), H = 8L,
  asym = TRUE, K = 1L, shock_structure = "square", impact = impact,
  impact_update = "elliptical", parameter_update = "coupled",
  iter = 2400000L, warmup = 1200000L, thin = 1000L,
  chains = 4L, cores = 4L, seed = 912100L, keep_draws = TRUE
)
```

Read the grid chosen using only the calibration runs. The hexadecimal columns preserve the exact inverse temperatures on an R round trip. The package processes the 96 temperatures sequentially within each chain. The CRC runner divides each ladder among eight single-threaded processes, so its seeded paths differ. Both use the same C++ transitions.

```r
grid <- read.csv("paper/us_mixing/results/temperatures.csv")
g <- subset(grid, target == "monetary" & method == "tempered")
args$inverse_temperatures <- c(g$cold_hex, tail(g$hot_hex, 1L))
fit_pt <- do.call(FAIRR::factorfair, args)
fit_pt$diagnostics$ellipse
fit_pt$diagnostics$parameter_blocks
fit_pt$diagnostics$tempering
```

For the full method use the grid labeled `"full"` and add `shock_update = "joint"` and `transport_update = TRUE`. The original U.S. baseline uses `parameter_update = "joint"`, `impact_update = "current"`, `shock_update = "current"` and `inverse_temperatures = 1`. The package defaults remain unchanged. The chosen grids apply to these panels and priors. A different panel can need different temperatures.

## Correctness checks

None of the **2,634 Geweke moment checks** rejected after a Holm correction at 5%. Reversing the dates of a shock or its instruments produced 128 rejections in 930 negative controls. The largest discrepancy between the C++ factor path and an independent reconstruction was $1.78\times 10^{-14}$. On a separate panel with a numerical integration benchmark, the largest of 91 absolute differences was 3.19 combined Monte Carlo standard errors. The largest split R-hat there was 1.0001. The [paired checks](results/geweke.csv) and [integration comparisons](results/fixed.csv) cover all seven alternatives.

The package tests [perturb each free impact and reproduce the measurement draws](../../tests/factor-mixing.R), [check the forward and reverse densities of the coupled move](../../tests/factor-joint-parameters.R) and [verify likelihood powers](../../tests/tempered-factor-blocks.R). Holding measurement variances fixed, the power $\beta>0$ should have the same effect on the structural updates as dividing those variances by $\beta$. At zero the updates should be invariant to changes in the panel. Both checks include the case of noisy instruments.

The [CRC checks](test.R) compare the serial runner to the installed package. An [independent replay](serial.R) holds all states in memory and switches between the same random streams. With 96 temperatures, it reproduced every cold state and all 2,036 accepted exchanges in the short test. These checks establish how the algorithms behave in the test designs. The U.S. convergence criteria apply separately to each response.

In a separate [test of the entire ladder](results/replicas.csv), I initialized all five temperatures independently from their [exact distributions](methods.md#an-exact-check-with-two-instruments). The 4,096 observed-shock runs made 648 round trips. The 4,096 runs with two noisy instruments made 619. None of the 88 paired moment tests rejected at 5% after a Holm correction. Reversing the instrument dates produced 10 rejections among 55 negative controls. The panel has only one likelihood date to allow frequent exchanges.

## How the comparison works

Each row of [the comparison](results/comparison.csv) uses four independent chains with 2.4 million sweeps per chain. I discard 1.2 million warmup sweeps and retain every thousandth draw after warmup. I use the first 2.4 million sweeps of the [CRC length experiment](../us_crc/README.md) for the baseline. Every method uses the same 209 series, sample dates, shock observations, initial loading regression and four seeds per shock. Different transitions consume the random numbers in different orders.

For each gap I require rank-normalized split R-hat below 1.01 and effective sample sizes of at least 400 in the bulk and tails. These are the criteria used in the paper. The [diagnostic table](results/diagnostics.csv) also reports the four impact asymmetries, the two target asymmetries at lag three, each of the four signed responses and two log densities. The [rank counts](results/ranks.csv) show how many of each chain's saved responses lie in each quarter of the pooled distribution. The [batch means](results/batches.csv) show how the responses change over the run.

In `b12`, the first index is the activity factor and the second is the latent shock. The statistic is the GDP response on impact to a positive unit innovation in shock 2 plus the response to a negative unit innovation in the same shock. This is the background cross-impact asymmetry. The two slopes are free in the dense model. Fixing both slopes at zero would make this contrast zero by construction.

As a [further check](results/stability.csv), I divide each tempered run into thirds of 400 draws per chain. The original decision still uses all 1,200 draws. The [gap summaries](results/stable_gaps.csv) give separate means, posterior standard deviations, central 95% intervals and Monte Carlo standard errors for a tempered specification only when all 14 diagnostics pass. I never pool different samplers or use the hot replicas for inference.

For the [comparison across the two tempered methods](results/agreement.csv) I compute each empirical distribution from that method's 4,800 cold draws. I divide the absolute difference in means by the square root of the average of the two sample variances. The last column is the largest absolute difference between the two empirical distribution functions. I compare the [sign probabilities](results/history_agreement.csv) date by date, averaging within each method over its four chains. These distances describe the simulations. Matching seeds and dependence across draws make a test for two independent samples inappropriate.

The [history comparison](results/histories.csv) counts dates at which more than 95% of draws of the second shock are positive in one chain and fewer than 5% are positive in another. I exclude the eight presample dates and compare all six pairs of chains. A count of zero alone does not establish that the histories agree. The table also reports the mean absolute difference in sign probabilities and the correlation between the two mean shock histories. For the two mean factor paths I report each anchor's correlation across chains and both canonical correlations. Canonical correlations close to one indicate that linear combinations of one chain's factor paths can reproduce the other chain's paths. They can be high even if the two chains give different economic interpretations to each factor.

The [chain results](results/chains.csv) report determinant sign changes between consecutive sweeps and between retained draws. This orientation is distinct from the sign of an innovation on any given date. The [round-trip comparison](results/travel.csv) asks how often a state would travel from the posterior to the prior and back if exchanges occurred independently at each pair's observed frequency. The [recursion](methods.md#how-much-do-neighboring-swaps-tell-us) uses the same number of sweeps as the comparison.

The [proposal table](results/proposals.csv) counts outcomes of the joint response proposal by receiving factor and shock. The [exchange table](results/exchanges.csv) gives attempts, acceptances and the average acceptance probability at each neighboring pair of temperatures. All move counts in the tables exclude warmup. Elapsed time includes warmup and excludes queue time. For four chains, wall time is the longest chain time, as if the chains start together. Allocated core hours sum elapsed time times the number of slots across all four chains. Ratios of ESS to time have little meaning when the chains disagree.

### Choosing the temperatures

For each shock and each of the two tempered methods, I ran five [calibration chains](results/pilots.csv) of 4,000, 6,000, 8,000, 12,000 and 20,000 sweeps. Each had 96 temperatures from inverse temperature one to zero. I used the exchange probabilities in the second half of each chain to [reallocate temperatures](pilot.R) toward pairs with little overlap. Among the last three runs I minimized the number of pairs with no swaps, then maximized the rate of complete round trips, then the smallest average exchange probability. All [eight selected grids](results/selection.csv) had exchanges across every pair. No pilot completed a round trip. The weakest average probability across the selected grids was 5.2%. The pilot timings allowed the full 2.4 million sweeps for all methods. I fixed the grids before starting the comparison.

### Reproduction

From the repository root, `make -C paper check-samplers` checks the archived tables in base R. To repeat the local checks, install the [package dependencies](../../DESCRIPTION) and use the following commands. The [interface test](interface.R) covers one to three factors, observed and proxied targets, symmetric and asymmetric responses, dense and recursive impact restrictions, the legacy model and an example with every impact fixed.

```sh
R CMD INSTALL --preclean .
Rscript --vanilla paper/us_mixing/interface.R
Rscript --vanilla paper/us_mixing/geweke.R 4
Rscript --vanilla paper/us_mixing/replicas.R 4
Rscript --vanilla paper/us_mixing/fixed.R 4
```

The [job record](records/jobs.tsv) identifies the original arrays in `/users/cmatthes/FAIRR_us_mixing_20261213`. Job 1947037 [built and tested](records/check.txt) the code. Array 1947065 ran the pilots and job 1947125 fixed the schedule. Array 1947131 ran the five single-temperature alternatives in table order, with 16 tasks per method. Array 1947132 ran the two tempered methods with eight cores per chain. Within each method the four consecutive groups of four tasks correspond to monetary policy, fiscal news, technology and oil supply news. The production logs are under `logs/fair_mix_{cold,pt,retry}.oJOB.TASK`. The cluster retains the response parameters, selected loadings and final state under `runs/JOB/TASK/`.

One worker in oil supply news chain 1 disconnected or timed out after the batch ending at 2.1 million sweeps. The interrupted task was 1947132.13. I retained its [checksummed files](records/interrupted.sha256) for a [replay comparison](retry.R). Job [1948612.13](retry13.sh) started from sweep one on another node with the same input, executable, seed 912400, eight processes and temperature schedule. The [comparison](results/retry.csv) found exact agreement on all 900 overlapping saved traces and all diagnostics apart from timing. I count only the replacement in the convergence and timing tables. The interrupted attempt consumed a further 4 hours and 44 minutes, or 37.9 allocated core hours.

[Source and input hashes](records/campaign.sha256) · [Build hashes](records/build.sha256) · [CRC software](records/environment.txt) · [Calibration hashes](records/plan.sha256) · [Serial replay](records/serial.txt)

The following commands read compact diagnostics from the original runs. They require authorized access to those directories using the configured CRC connection. Collection verifies the original files before reduction. The hashes refer to the cluster files, including the original whitespace and the pilot CPU counters, which omit some child processes. The archived timing tables use elapsed seconds and assigned slots. The figure script requires Poppler.

```sh
bash paper/us_crc/collect.sh
bash paper/us_mixing/collect.sh
cd paper
Rscript --vanilla us_mixing/archive.R
Rscript --vanilla us_mixing/reduce.R final us_mixing/results
Rscript --vanilla us_mixing/verify.R us_mixing/results raw
Rscript --vanilla us_mixing/figures.R us_mixing/results us_mixing/figures
```

To replicate on a fresh cluster, first prepare the [length experiment](../us_crc/README.md#run-a-fresh-comparison). From the repository root use `bash paper/us_mixing/stage.sh paper/cache/new-mixing paper/cache/new-us-stage/input.rds`. Verify the [source manifest](records/campaign.sha256) against the new staging directory. On a Unix system the local distributed replay runs from `paper/` with `bash us_mixing/check_serial.sh cache/new-replay cache/new-us-stage/input.rds`.

If the installation differs from the original, adjust the R module and dependency location in a working copy of [env.sh](env.sh) and [build.sh](build.sh), then stage a new tree and retain its new manifest. Transfer the staged tree to a fresh directory. On Grid Engine submit [build.sh](build.sh), inspect the test log and verify `runtime/TESTED` and `runtime/build.sha256`. Submit [pilot.sh](pilot.sh) and wait for all eight tasks to finish before submitting [plan.sh](plan.sh). Verify `plans/READY` and `plans/plan.sha256` before submitting [cold.sh](cold.sh) and [heated.sh](heated.sh). Each script runs from the campaign root. Update the host, paths and job IDs in a separate copy of the collection scripts and records for a new campaign. The final comparison requires the original schedule and all four chains for each method and shock.
