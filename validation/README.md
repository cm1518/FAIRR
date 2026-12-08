# FAIRR estimator audit

The compiled Stan likelihood matches the conditional moving-average model, and the symmetric observed-shock estimator recovered the simulated IRFs. Two problems materially affected inference. The two-stage VAR estimator undercovered the population IRF even in the single-hump design, where every fit passed the sampler checks. The asymmetric estimator missed the negative response even with the true shocks supplied. The first correction to test is a joint likelihood for the two shock signs.

**Audited revision** `175988e5ecc294ffa3c088933a9c8a9a962af696`, package version 1.0.1. The Stan source was rebuilt in a separate checkout with R 4.5.1, RStan 2.32.7 and Apple clang 21. The experiments use the package exports and compiled Stan models from that revision. [Package versions](results/environment.csv)

## Recovery in 256 simulated datasets

All 512 calls to the two estimators returned results, including all 768 sign-specific or symmetric Stan fits. The table reports empirical coverage of nominal 95% intervals, averaged over horizons 0–12. Parentheses give Monte Carlo standard errors in percentage points, computed across the 64 independent datasets in each design. The joint OLS benchmark uses the observed shocks.

| True curve and fitted specification | Observed-shock FAIR | VAR-shock FAIR | Joint OLS |
|---|---:|---:|---:|
| One hump, symmetric fit | 94.4% (1.9) | 67.9% (3.9) | — |
| Two humps, symmetric fit | 93.5% (1.4) | 72.2% (2.3) | — |
| Symmetric truth, fit to positive shocks | 17.8% (1.9) | 16.1% (2.0) | 95.9% (0.7) |
| Symmetric truth, fit to negative shocks | 18.3% (1.9) | 17.4% (2.4) | 93.3% (0.8) |
| Asymmetric truth, fit to positive shocks | 65.3% (2.2) | 36.8% (2.8) | 94.7% (0.7) |
| Asymmetric truth, fit to negative shocks | 1.2% (0.6) | 71.3% (1.0) | 95.8% (0.8) |

**At the negative peak, horizon 6**, the true response to a −1 shock was −0.600. The observed-shock estimator averaged **+0.042** (RMSE 0.642) and its interval covered in **0/64** samples, with an exact 95% binomial interval of 0–5.6% for coverage. The VAR version averaged −0.099 (RMSE 0.509, covered 4/64). Joint OLS averaged −0.596 (RMSE 0.182, covered 57/64). Here the average coverage across horizons conceals the size of the VAR estimator's error at the peak. [Estimates at fixed peak horizons, with Monte Carlo errors](results/mc/fixed_ordinates.csv)

**For the symmetric single hump**, the true response at horizon 3 was 1. The mean estimates were 0.986 with observed shocks and 0.942 with VAR shocks. Peak RMSE rose from 0.057 to 0.132. Average correlation between estimated and true shocks was 0.972, and the median selected VAR lag order was 5. In the two-hump design the corresponding numbers were 0.942 and 9. The paired comparison measures the combined effect of estimating the shocks, residualizing the outcome and setting priors from the VAR. To isolate the source of undercoverage, compare the first-stage substitutions one at a time on these same samples, then evaluate intervals that carry first-stage uncertainty through the FAIR fit. [Horizon-specific bias, RMSE, coverage and uncertainty](results/mc/summary.csv) · [Shock diagnostics](results/mc/shock.csv)

![True and mean estimated responses across four designs. The symmetric curves track their targets closely. The separate-sign estimates attenuate the peaks and the observed-shock negative estimate reverses sign in the asymmetric design.](results/recovery.png)

**Sampler diagnostics.** Each estimate above includes every returned fit. At least one post-warmup divergence occurred in 313/768 fits (5,523 of 3,072,000 retained draws). Maximum rank-normalized R-hat reached 1.01 in 284 fits. No fit hit the tree-depth limit. None of the 128 symmetric single-hump fits triggered any diagnostic flag. In the symmetric two-hump design, 41/64 observed-shock and 45/64 VAR-shock fits triggered a flag, so recovery of the mean curve provides less reassurance about individual fits. For the genuinely asymmetric negative response, 42/64 observed-shock fits and all 64 VAR-shock fits triggered a flag. Even among the 22 observed-shock fits that passed every check, pointwise coverage averaged zero. Flags cover divergences, tree depth, R-hat of at least 1.01, bulk or tail ESS below 400, energy BFMI below 0.3, or unavailable diagnostics. [Full and diagnostic-qualified results](results/mc/curve_recovery.csv) · [Fit-level diagnostics](results/mc/diagnostics.csv)

## What the package estimates

For dates $t=H+1,\ldots,N$, both Stan models specify

$$
Y_t=\sum_{h=0}^H\psi_h Z_{t-h}+\epsilon_t,\qquad
\epsilon_t\stackrel{\mathrm{iid}}{\sim}N(0,\sigma^2),\qquad
\psi_h=\sum_{k=1}^K a_k\exp\!\left[-\frac{(h-b_k)^2}{2c_k^2}\right].
$$

`exofair()` takes the shocks as observed. `varfair()` extracts a recursively identified shock from a VAR ordered $Z,X,Y$, residualizes the outcome on controls or on an intercept and time trend, and uses the VAR IRF to set prior centers. Its FAIR intervals condition on the estimated shocks and priors. The published structural FAIR likelihood recovers innovations from a moving-average system. The experiments here target the repository's conditional and two-stage estimators. [Barnichon and Matthes, sections 2.1–2.4](https://cm1518.github.io/files/asymMP.pdf)

## Monte Carlo design

The first eight pilot samples are included in the total of 64 independently seeded samples per design. Each sample has 200 observed dates and horizons 0–12. The known-shock likelihood uses 188 observations. A VAR of order $p$ leaves $188-p$ observations for its FAIR likelihood. Independent standard-normal shocks start 12 dates before the sample. Independent standard-normal noise enters the outcome. Both wrappers see identical datasets within a replication. Fits use four chains of 2,000 iterations each, the package's default half warmup, target acceptance of 0.95 and maximum tree depth of 12. Workers run independent replications, with one core per wrapper call.

| Design | True positive signed slope | True negative signed slope | Estimator setting |
|---|---|---|---|
| One hump | Gaussian with $(a,b,c)=(1,3,1.5)$ | Same curve | Symmetric, $K=1$ |
| Two humps | First curve plus $(-0.8,8,1.2)$ | Same curve | Symmetric, $K=2$ |
| Symmetric truth split by sign | First curve | Same curve | Asymmetric, $K=1$ |
| Asymmetric truth | First curve | $(0.6,6,1.2)$ | Asymmetric, $K=1$ |

The known-shock fits use the default one-component prior centers and the prespecified two-component centers $(0.5,2,2,-0.5,7,2)$. Both wrappers retain their default prior dispersions. The symmetric data also have a finite recursive VAR representation with a known unit innovation. The asymmetric designs include an unrestricted OLS benchmark with an intercept and both observed signed shock lag blocks. It reports ordinary 95% t intervals. Negative-shock IRFs throughout the audit give the effect of a **−1 shock**, so the negative signed slope is negated and the interval endpoints are reversed.

## Why splitting the signs changes the estimate

Write the conditional mean as $Z^+\psi^+ + Z^-\psi^-$, where the matrices contain the nonnegative and nonpositive shock lags. Each asymmetric package fit retains just one of these two terms. The two columns for the same lag have zero product. At different lags $h\ne j$, independent standard-normal shocks give $E[Z^+_{t-h} Z^-_{t-j}]=-1/(2\pi)$. Thus a regression on one uncentered lag block has an omitted contribution even when the shock innovations are independent and the true responses are symmetric.

For example, hold the center and width fixed at their true values in the symmetric single-hump design and write $g_h=\exp[-(h-3)^2/(2\cdot1.5^2)]$. The population least-squares amplitude in the positive-only regression is $1+g'B g/(g'A g)=0.426$. Here $A=(1/2-q)I+qJ$, $B=q(I-J)$, $q=1/(2\pi)$, and $J$ is the all-ones matrix. The true amplitude is one. The actual package also estimates the center and width, which lets it change the shape of the curve. In addition, the wrapper negates the negative-sign amplitude prior while keeping the negative regressor signed. Under the symmetric null the two signed-slope priors should have the same center.

## Deterministic checks and proposed corrections

The two compiled models agree with independent R calculations of the response, date-by-date likelihood, joint log-density differences and transformation Jacobians. The largest discrepancy in the joint log-density perturbations was $7.1\times10^{-15}$. Detrending, shock-date alignment, control residualization and reported means and quantiles matched their references in the exercised paths. Of 55 checks, 41 passed and 14 recorded discrepancies. Several checks reproduce the same issue across settings. [Check script](checks.R) · [All observed and expected values](results/checks.csv)

| Finding | Reproducer or observed effect | Proposed correction |
|---|---|---|
| Separate sign likelihoods and reversed negative prior | Both sign fits use the same outcome. A positive signed-slope prior center of 0.8 becomes −0.8 in the negative fit. | Fit both signed lag blocks jointly with a common disturbance. Center their signed slopes consistently and convert to ±1 responses when reporting. |
| VAR peak priors one period late | A peak at horizon 2 receives center 3. Two peaks at 3 and 10 receive centers 4 and 11. | Subtract one when converting R positions to horizon units, after computing widths. |
| Inconsistent VAR shock units | On a trend-only VAR the maximum difference from shocks in the reported IRF's units was 0.0126 without controls and 0.00914 with controls. The VAR summary centers residuals while the IRF uses their uncentered cross-product. | Use the IRF's impact matrix to recover the structural shocks. |
| VAR bootstrap and return fields | `varci=TRUE` fails in a clean session when `vars` reevaluates the symbol `order`. With the selected numeric lag in the stored call, the bootstrap returns both bounds. The wrapper constructs two unnamed list entries. | Store the selected numeric lag in the fitted call and return `low =` and `high =` as named fields. |
| Short horizons and empty likelihood | At `H=1` and `H=2` the default VAR smoother produces a nonfinite amplitude prior. Both Stan models accept `N=H`, which discards every outcome. | Use a finite short-horizon prior rule, and require the post-transformation sample size to exceed $H$ at both interfaces. |
| Formula, width and output documentation | The README shows a growing exponential. The code's width is the paper's width divided by √2. The exports return posterior summaries. The VAR data slot contains the original series. | Print the implemented Gaussian, specify the width conversion, and document pointwise posterior summaries and which data are returned. |
| Checked-in native objects | The bundled arm64 library links against R 4.4. The audit machine runs R 4.5.1. | Exclude machine-specific objects from the source tree and build from the Stan source for the target R installation. |

The VAR covariance conventions can be checked directly in the two upstream routines. [Orthogonalized IRFs](https://raw.githubusercontent.com/cran/vars/master/R/Psi.varest.R) · [VAR summary](https://raw.githubusercontent.com/cran/vars/master/R/summary.varest.R)

## Geweke posterior-simulator test

With the shock design and prior hyperparameters fixed, **none of 32 tested moments rejected in the independent holdout**. The test used 2,048 independently initialized paths per model. Each path compared an exact prior-predictive draw with its value after alternating data simulation and fixed-tuning Stan posterior updates. Paired standard errors account for dependence within a path. Deliberately delaying the shock by one period triggered 6 of 13 tests for $K=1$ and 11 of 19 for $K=2$ after Holm adjustment. The holdout still recorded 11 and 21 divergent updates in 32,768 transitions per model. This supports the conditional targets at the tested settings. Convergence of the exported fits and repeated-sample IRF recovery are separate empirical questions. [Initial and holdout results, precision and diagnostics](results/geweke.md) · [Geweke (2004)](https://doi.org/10.1198/016214504000001132)

## Reproduce

Run from the repository root on macOS or Linux with R, a C++17 toolchain, GNU make and Git. The build script extracts the audited revision and installs missing dependencies in a private library. The version manifest identifies the packages used for these results. Use a fresh output directory to compare against the archived results. The Monte Carlo driver resumes completed pairs and checks its recorded configuration. The checks script writes differences from the reference values to its CSV and returns a nonzero status for execution errors.

```sh
export FAIRR_VALIDATION_HOME="${TMPDIR:-/tmp}/fairr-audit-175988e"
sh validation/build.sh
export R_LIBS_USER="$FAIRR_VALIDATION_HOME/lib"
run_dir=$(mktemp -d "${TMPDIR:-/tmp}/fairr-replay.XXXXXX")
Rscript --vanilla validation/checks.R "$run_dir/checks.csv"
Rscript --vanilla validation/geweke.R initial 2 "$run_dir"
Rscript --vanilla validation/geweke.R holdout 2 "$run_dir"
export FAIR_MC_DIR="$run_dir/mc"
Rscript --vanilla validation/monte_carlo.R 8 4
Rscript --vanilla validation/monte_carlo.R 64 4
Rscript --vanilla validation/summarize_mc.R "$FAIR_MC_DIR"
Rscript --vanilla validation/plot_recovery.R "$FAIR_MC_DIR" "$run_dir/recovery.png"
```

The package wrappers discard the fitted Stan objects after constructing summaries. The validation code observes those objects during the original wrapper calls to compute chain diagnostics and posterior functionals. Data and fit seeds are recorded per replication. [Monte Carlo driver](monte_carlo.R) · [Replication estimates and intervals](results/mc/estimates.csv) · [Warnings and errors](results/mc/status.csv) · [Sampler diagnostics](results/mc/diagnostics.csv) · [Shock recovery and lag orders](results/mc/shock.csv)
