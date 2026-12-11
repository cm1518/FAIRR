# Estimating asymmetric impulse responses when the shock is measured with error

FAIRR can infer one structural shock from a scalar outcome or a panel and one or two noisy proxy readings. The sign of the shock determines the response curve. A reading close to its measurement intercept provides little evidence about which curve applies. Both estimators propagate that uncertainty into the impulse responses and the historical shock estimates.

[Research slides (PDF)](slides/proxy_fair.pdf) · [Editable Beamer source](slides/proxy_fair.tex) · [Worked examples](example.R)

The archived factor runs use `impact="legacy"`, with the target Gaussian evaluated at horizon zero. Free target and dense background impacts are evaluated in the [new impact comparison](../impact_crc/README.md).

## Monte Carlo results

<!-- BEGIN PROXY RESULTS -->
**2368 of 2368 fits returned.** Each main comparison uses 64 matched datasets per truth and estimator. The two additional prior-sensitivity specifications use the first eight datasets. With two weak proxies and estimated reliability, the 90% interval for the horizon-2 sign contrast excluded zero in **41/64** asymmetric scalar datasets and **16/64** asymmetric panels. Under symmetric truth the corresponding counts were 8/64 and 7/64.

With estimated reliabilities, adding a second independent weak reading reduced the root mean squared error of the contrast from 0.425 to 0.349 for the scalar outcome and from 0.559 to 0.516 for the panel anchor. The panel reduction is small relative to its Monte Carlo uncertainty. Posterior sign probabilities became more accurate in both models. Only 2 of 64 two-reading panel fits under asymmetric truth met the prespecified mixing diagnostics for this contrast.

The table counts detections among returned fits at the prespecified horizon. The naive fits use the raw reading, whose population standard deviation is one, as the shock. The known-shock fits see the generating innovation. In the main comparison, each joint fit uses either an external calibration or a Beta(1,1) prior for each reliability.

| Shock input | Scalar, symmetric | Scalar, asymmetric | Factor, symmetric | Factor, asymmetric |
|---|---:|---:|---:|---:|
| Known shock | 5/64 | 64/64 | 9/64 | 62/64 |
| Naive strong | 2/64 | 59/64 | 20/64 | 37/64 |
| Naive weak | 3/64 | 44/64 | 14/64 | 8/64 |
| One strong, fixed | 5/64 | 59/64 | 10/64 | 39/64 |
| One strong, estimated | 4/64 | 59/64 | 9/64 | 34/64 |
| One weak, fixed | 7/64 | 26/64 | 3/64 | 6/64 |
| One weak, estimated | 3/64 | 26/64 | 6/64 | 10/64 |
| Two weak, fixed | 6/64 | 38/64 | 8/64 | 19/64 |
| Two weak, estimated | 8/64 | 41/64 | 7/64 | 16/64 |

[Detection counts, exact binomial intervals and MC errors](results/primary_detection.csv) · [Paired differences between designs](results/paired_detection.csv)

For two weak readings under asymmetric truth, these are the effects of equally sized structural shocks on the scalar outcome and the panel anchor. Coverage is scored at horizon 2, using a pointwise 95% interval for signed interventions and a central 90% interval for their slope contrast.

| Outcome | Estimand | Truth | Mean estimate | Bias | RMSE | Coverage (MCSE in pp) |
|---|---|---:|---:|---:|---:|---:|
| Scalar outcome | positive | 0.950 | 0.814 | -0.136 | 0.248 | 89.1% (3.9) |
| Scalar outcome | negative | -0.162 | -0.271 | -0.108 | 0.152 | 93.8% (3.0) |
| Scalar outcome | contrast | 0.788 | 0.543 | -0.244 | 0.349 | 76.6% (5.3) |
| Panel anchor | positive | 0.950 | 0.675 | -0.275 | 0.417 | 85.9% (4.4) |
| Panel anchor | negative | -0.162 | -0.170 | -0.008 | 0.184 | 100.0% (0.0) |
| Panel anchor | contrast | 0.788 | 0.505 | -0.283 | 0.516 | 89.1% (3.9) |

[All horizons and measured series](results/irf_by_horizon.csv) · [Recovery averaged over the full curve](results/irf_by_curve.csv) · [Response figure](slides/figures/irf_recovery.pdf)

Shock histories are scored over the 91 likelihood dates. Sign accuracy uses a 0.5 posterior probability cutoff. The Brier score is the mean squared error of the probability of a positive shock. Smaller Brier scores indicate more accurate probabilities.

| Outcome | Shock input | Correlation | Sign accuracy | Brier score |
|---|---|---:|---:|---:|
| Scalar outcome | Naive weak | 0.507 | 66.7% | 0.333 |
| Scalar outcome | One weak, fixed | 0.662 | 73.1% | 0.180 |
| Scalar outcome | One weak, estimated | 0.656 | 72.7% | 0.181 |
| Scalar outcome | Two weak, estimated | 0.737 | 76.1% | 0.160 |
| Panel anchor | Naive weak | 0.507 | 66.7% | 0.333 |
| Panel anchor | One weak, fixed | 0.626 | 71.7% | 0.189 |
| Panel anchor | One weak, estimated | 0.605 | 70.2% | 0.196 |
| Panel anchor | Two weak, estimated | 0.699 | 74.3% | 0.173 |

[Shock recovery and MC errors](results/shock_recovery.csv) · [Calibration bins](results/sign_calibration.csv) · [Calibration figure](slides/figures/sign_calibration.pdf)

How much does a second independent reading change the estimate? The table compares the joint fit with two weak readings to a fit using the first reading alone on the same asymmetric datasets. Differences equal the two-reading error minus the comparison error. Negative values favor the two-reading fit. Parentheses give paired Monte Carlo standard errors.

| Outcome | Single-reading comparison | Pairs | Change in horizon-2 contrast MSE | Change in sign Brier score |
|---|---|---:|---:|---:|
| Scalar outcome | Naive weak | 64 | -0.139 (0.018) | -0.173 (0.005) |
| Scalar outcome | One weak, estimated | 64 | -0.059 (0.022) | -0.021 (0.002) |
| Panel anchor | Naive weak | 64 | -0.240 (0.050) | -0.160 (0.005) |
| Panel anchor | One weak, estimated | 64 | -0.046 (0.044) | -0.023 (0.002) |

With two weak readings, the independence-based moment uses the same observations for both proxy covariances. The number of bounded sets measures how often the ratio was informative at horizon 2 under asymmetric truth. Coverage includes the disjoint and unbounded sets.

| Outcome | Bounded / available | Covered / available | Median proxy covariance |
|---|---:|---:|---:|
| Scalar outcome | 49/64 | 58/64 | 0.260 |
| Panel anchor | 49/64 | 59/64 | 0.260 |

[Fieller sets at every horizon](results/two_proxy_moment.csv)

For the two-weak estimated-reliability fits under asymmetric truth, the primary contrast triggered a mixing flag in **22/64** scalar datasets and **62/64** panels. Passing requires finite R-hat below 1.01 and bulk and tail ESS of at least 400. All returned fits enter the reported recovery rates. [Target diagnostics](results/target_diagnostics.csv) · [All returned and diagnostic-qualified estimates](results/qualified_targets.csv)

The Holm-adjusted Geweke tests at 5% rejected 0/46 production moments for the scalar sampler and 0/104 for the factor sampler. With the proxy deliberately misdated, the counts were 7/46 and 16/104. These are checks of posterior invariance for the moments and transitions tested. [Scalar Geweke results](results/geweke_scalar.csv) · [Factor Geweke results](results/factor_geweke.csv) · [Scalar numerical checks](results/scalar_checks.csv) · [Factor numerical checks](results/factor_checks.csv)

Among the 64 asymmetric scalar fits with two weak readings and estimated reliability, 37 had at least one divergent post-warmup transition, and 0 reached maximum tree depth. The scalar Geweke experiment used a separate fixed-step transition and recorded 61 divergences in 4096 production transitions and 0 tree-depth hits. [HMC diagnostics by design](results/hmc.csv) · [Diagnostics by chain](results/hmc_chains.csv.gz)

Across all 800 scalar proxy fits, 333 fits had at least one divergence. The sampler recorded 5150 divergences in 2560000 post-warmup transitions, 0 maximum-depth hits, and 192 of 3200 chains with nonfinite E-BFMI or E-BFMI below 0.3.

For the first asymmetric dataset with two weak readings, we also quadrupled the length of each chain, including warmup. These additional fits check the two worked examples and are excluded from the study counts.

| Outcome | Iterations per chain | Mean contrast | 90% interval | R-hat | Bulk ESS | Tail ESS |
|---|---:|---:|---:|---:|---:|---:|
| Scalar outcome | 1600 | 0.481 | [0.044, 0.883] | 1.012 | 409 | 385 |
| Scalar outcome | 6400 | 0.480 | [0.031, 0.869] | 1.001 | 1567 | 2585 |
| Panel anchor | 120000 | 0.772 | [0.193, 1.542] | 1.014 | 156 | 125 |
| Panel anchor | 480000 | 0.777 | [0.167, 1.638] | 1.007 | 546 | 546 |

The longer scalar run had 30 divergences in 12800 post-warmup draws. These comparisons concern one fixed dataset. [Chain-length experiment](mc_longer_example.R) · [Unrounded results](results/longer_example.csv)

The sensitivity comparison uses the same eight asymmetric datasets for each prior on a single weak reading. Its true reliability is 0.25 and the true contrast is 0.788. The last two columns average posterior means over datasets with all three fits available.

| Outcome | Reliability prior | Matched datasets | Estimated reliability | Estimated contrast |
|---|---|---:|---:|---:|
| Scalar outcome | Beta(2,6) | 8 | 0.251 | 0.473 |
| Scalar outcome | Beta(1,1) | 8 | 0.295 | 0.483 |
| Scalar outcome | Beta(6,2) | 8 | 0.469 | 0.530 |
| Panel anchor | Beta(2,6) | 8 | 0.251 | 0.747 |
| Panel anchor | Beta(1,1) | 8 | 0.341 | 0.777 |
| Panel anchor | Beta(6,2) | 8 | 0.631 | 0.682 |

Fixed-reliability fits use their calibrated signal share throughout. The estimated-reliability rows measure how well the data and priors recover that share. [Measurement parameter recovery](results/proxy_parameters.csv) · [Paired estimator comparisons and MC errors](results/paired_estimators.csv)
<!-- END PROXY RESULTS -->

## Fit the model

Use the original measurement units and place the outcomes and proxy readings in the same date order. Suppose a positive value of each measurement indicates a tightening. With a calibrated reliability of 0.60 for a narrative measure, a scalar fit is

```r
library(FAIRR)
p <- fair_proxy(narrative, reliability = 0.60)
fit <- exofair(y, p, H = 5, asym = TRUE)
fit$fair$negative$unit_response
fit$fair$asymmetry$psi$low90
head(fit$proxy$shock)
fit$proxy$measurement
fit$proxy$contrast_diagnostics
fit$proxy$sampler_diagnostics
```

With a second independently constructed surprise series, estimate both reliabilities under independent uniform priors. If the second reading is oriented toward easing, give it direction `-1`.

```r
p2 <- fair_proxy(cbind(narrative, surprise), direction = c(1, -1),
                 reliability_prior = c(1, 1))
panel <- factorfair(Y, p2, r = 2, anchors = c("activity", "prices"),
                    H = 5, asym = TRUE, seed = 814)
panel$irf$unit_response$mean["activity", "target", "negative", "2"]
panel$irf$asymmetry$mean["activity", "target", "2"]
subset(panel$proxy$moment, series == "activity" & horizon == 2)
```

In retained factor draws, `proxy_mean` and `proxy_omega` are expressed in the reference units set by `center` and `scale`. The public `proxy$measurement` table converts both to the original units.

A mixed specification such as `reliability = c(.60, NA)` fixes the first share and estimates the second. Supply the Beta shapes for the estimated share. Both estimators return original-unit measurement parameters, estimated sign probabilities for every modeled date, rank-normalized R-hat and effective sample sizes. The scalar estimator supports one or two Gaussian components per side. The factor estimator supports one component. Passing ordinary numeric shocks to either estimator uses its observed-shock likelihood. The recursive VAR estimator takes a numeric variable ordered first in the VAR. [Measurement interface](../../R/fair-proxy.R) · [Scalar interface](../../R/exofair.R) · [Panel interface](../../R/factorfair.R)

## Measurement, normalization, and identification

For a standardized target innovation $s_t\sim N(0,1)$, proxy $j$ satisfies

$$
 m_{jt}=\mu_j+d_j\omega_j\sqrt{\rho_j}\,s_t
            +\omega_j\sqrt{1-\rho_j}\,v_{jt}.
$$

Here $d_j\in\{-1,1\}$ gives the economic orientation, $\omega_j>0$ is the marginal standard deviation, and $0<\rho_j<1$ is the signal share. The $v_{jt}$ are independent standard normals across proxies and dates, independent of all structural shocks and outcome errors. A missing reading contributes no measurement likelihood. An observed zero contributes information. Selective publication or sampling on unobserved shock magnitudes would require a selection model.

Each response is an intervention relative to a zero shock. At horizon $h$ the +1 response is $\psi_h^+$ and the −1 response is $-\psi_h^-$. The signed-slope contrast $\Delta_h=\psi_h^+-\psi_h^-$ compares equally sized structural surprises. In a panel each series' response uses that draw's factor slopes and loading row. Independently rescaling each sign to produce the same movement in a policy rate would define a different estimand.

One measurement and one outcome need not identify reliability from their covariance. For example, with $y_t=b s_t+e_t$ and $m_t=\kappa s_t+v_t$, covariance identifies $b\kappa$. Their marginal variances can accommodate different loadings by changing the two noise variances. FAIR lag restrictions, multiple outcomes, or independent proxy readings can contribute more information. A tight reliability prior can also materially affect a fitted response. In the reference units the prior for the proxy mean is $N(0,2^2)$ and the prior for the log total standard deviation is $N(0,1)$. The defaults use the observed sample means and standard deviations as reference units. Supply external `center` and `scale` values for data-independent prior units. Exact comparison with a known shock as noise goes to zero also requires a known location and unit conversion.

In a linear proxy-SVAR, relevance and exclusion make the covariance of the instrument with reduced-form innovations proportional to the target impact vector. Normalizing one response gives relative impulse responses. FAIRR follows the Bayesian proxy-SVAR approach of writing an explicit measurement equation. The latent shock distribution and independent measurement errors then give a likelihood for historical signs and separate response curves. In an announcement application, common information news can violate the independence assumption. The implementation uses constant reliability across dates. [Stock and Watson on external instruments](https://doi.org/10.1111/ecoj.12593) · [Barnichon and Matthes on FAIR identification](https://cm1518.github.io/files/asymMP.pdf#page=11) · [Caldara and Herbst on Bayesian proxy-SVARs](https://www.aeaweb.org/articles?id=10.1257/mac.20170294) · [Amir-Ahmadi, Matthes and Wang on time-varying reliability](https://doi.org/10.1002/jae.70054)

## What two measurements tell us about asymmetry

Write the centered response to $s_t$ at horizon $h$ as $a_hs_t+d_h(|s_t|-E|s_t|)$, where $a_h=(\psi_h^++\psi_h^-)/2$ and $d_h=\Delta_h/2$. For a single centered reading with loading $\kappa$, $\operatorname{Cov}(m_t,y_{t+h})=\kappa a_h$. This linear proxy covariance is insensitive to $d_h$. Under the measurement assumptions, two centered readings satisfy

$$
 \Delta_h=\frac{2}{\sqrt{2/\pi}}\,
 \frac{\operatorname{Cov}(m_{1t}m_{2t}, y_{t+h})}
 {\operatorname{Cov}(m_{1t},m_{2t})}.
$$

The numerator contains $\kappa_1\kappa_2 d_h\operatorname{Cov}(s_t^2,|s_t|)$ and the denominator equals $\kappa_1\kappa_2$. For a standard normal shock the remaining covariance is $\sqrt{2/\pi}$. This restriction uses higher moments and independent errors. Ordinary linear-IV relevance and exclusion alone do not imply it. [Kolesár and Plagborg-Møller on proxy projections in nonlinear models](https://www.princeton.edu/~mkolesar/papers/dynamic.pdf) · [Forni and coauthors on asymmetric responses with noisy proxies](https://doi.org/10.3982/QE2548)

`fair_proxy_moment(Y, p2, H)` uses the same observable dates to center all three series at each horizon. It accounts for estimation of the three means and computes a Bartlett HAC covariance for the two moments. Missing dates retain their original spacing in that calculation. It inverts the joint test of numerator minus ratio times denominator, returning both endpoints of each Fieller interval. `bounded` gives one finite interval, `disjoint` gives two tails, and `all` gives the whole real line. Other possible outcomes are a half-line, an empty set, or an unavailable estimate with fewer than four aligned readings. A wide or unbounded set records uncertainty about the denominator. The fitted two-proxy objects include this diagnostic for stationary outcomes in their measurement units. [Moment estimator](../../R/fair-proxy-moment.R)

Fieller inversion also appears in weak-proxy inference for linear structural VARs. Here the numerator is a third centered moment and the denominator is the covariance of two independent readings. The Gaussian shock distribution links their ratio to the signed-slope difference. [Montiel Olea, Stock and Watson on weak-proxy inference](https://doi.org/10.1016/j.jeconom.2020.05.014)

## Posterior computation

The scalar sampler uses independent coordinates for the shock path conditional on the proxy measurements. With proxy loading $\kappa_j$ and noise variance $\tau_j^2$, the proxy-only conditional precision is $P_t=1+\sum_j\kappa_j^2/\tau_j^2$ and the linear score is $b_t=\sum_j\kappa_j(m_{jt}-\mu_j)/\tau_j^2$. Both sums use the available readings. Stan maps an unconstrained coordinate $z_t$ to $s_t=b_t/P_t+z_t/\sqrt{P_t}$, includes the change of variables, and evaluates the outcome likelihood on the signed convolution. For detrending, the sampler projects that draw's residual orthogonally to the trend on the complete-lag dates. For log differences it aligns readings to the end of each difference. [Scalar Stan model](../../inst/stan/FAIRproxy.stan)

In the factor sampler the target replaces the previous observed channel. The ordered anchor rows identify factor units. The triangular impact matrices identify the recursive ordering of the background innovations. The target can affect every anchor on impact. Each target update uses a mixture of normals truncated on the positive and negative half-lines. Its score and precision combine the proxy terms with the panel observations affected by this innovation, through horizon $H$. Conditional on the shock history, a normal update samples each proxy mean and slice updates sample the log total scale and any free logit reliability. The fixed-factor parameter updates condition on the sampled target and reconstruct the background innovations. [Factor sampler](../../src/factorfair.cpp)

## Design and reproduction

The study uses 96 dates and horizons 0–5. A scalar outcome has an independent Gaussian disturbance. Each of six panel indicators loads on one factor driven by the target and an additional background innovation. Under asymmetric truth the positive target response peaks at 0.95 at horizon 2. The negative-side slope peaks at 0.50 at horizon 3.5. The prespecified comparison is the signed-slope difference at horizon 2, equal to 0 under symmetry and 0.788 under asymmetry. Each replicate reuses the target, background shock, outcome disturbances, and proxy errors across designs and methods. The scalar and panel measure related but different experiments. The outcome equations and nuisance components differ. [Design and seeds](mc_design.R)

The reporting fits compare the known shock, strong or weak proxy readings treated as exact, and the joint likelihood under fixed or estimated reliability. The single readings have signal shares 0.75 or 0.25. Both readings in the pair have reliability 0.25. Estimated shares use independent Beta(1,1) priors in the main study. A sensitivity analysis reuses the first eight reporting seeds with Beta(2,6) or Beta(6,2) on one weak reading. Estimation uses a known population reference center of zero and a reference standard deviation of one. Sign accuracy and probability calibration are scored on dates 6–96, the 91 dates entering the outcome likelihood. The separate horizon-2 Fieller check has 94 aligned triples per series when all readings are present. Monte Carlo errors use independent datasets as their sampling unit. [Fit and scoring code](mc_fit.R) · [Aggregation](mc_summarize.R)

From the repository root, install the package, inspect the archived worked examples, and rebuild the exhibits.

```sh
R CMD INSTALL --preclean .
Rscript --vanilla validation/proxy_fair/example.R scalar
Rscript --vanilla validation/proxy_fair/example.R factor
Rscript --vanilla validation/proxy_fair/report.R
(cd validation/proxy_fair/slides && tectonic proxy_fair.tex)
```

To refit a worked example and compare its posterior summaries with the archive, append `--refit` to its command. Both proxy examples and the three earlier scalar, VAR, and factor examples reproduced their archived response summaries. Four additional refits on the new build reproduced the published means and interval endpoints for the corresponding known-shock and naive comparisons. [Example replays](results/replays.csv) · [Example replay code](mc_replay.R) · [Cross-version checks](results/control_replays.csv) · [Cross-version replay code](mc_control_replay.R)

To repeat the full study in a separate directory, use the following commands. The last argument to the first command selects the number of parallel fits. Each fit has four chains. The campaign resumes from per-fit checkpoints after verifying their configuration and source fingerprints. The validation scripts use forked workers on macOS and Linux. Use one worker on Windows.

```sh
Rscript --vanilla validation/proxy_fair/mc_campaign.R /tmp/fairr-checkpoints /tmp/fairr-results 4
Rscript --vanilla validation/proxy_fair/mc_verify.R /tmp/fairr-results
```

The Geweke experiments use independent starts from each model's joint prior-predictive distribution. After posterior transitions at fixed data, they test the paired change in moments of the shock, measurement parameters, and responses. The scalar experiment uses 512 correctly dated paths and 192 mistimed controls for each of two designs. The factor experiment uses 1,024 correctly dated paths and 256 mistimed controls for each of four designs. Run the scripts below to regenerate their tables and raw paired draws. [Scalar experiment](geweke_scalar.R) · [Factor experiment](geweke_factor.R) · [Sampler tuning pilots](results/pilot_comparison.csv)

```sh
Rscript --vanilla validation/proxy_fair/geweke_scalar.R 4 /tmp/fairr-results
Rscript --vanilla validation/proxy_fair/geweke_factor.R 4 /tmp/fairr-results
```

The scalar proxy fits use 1,600 iterations per chain, including 800 warmup iterations, a target acceptance rate of 0.95 and a maximum tree depth of 12. Scalar known-shock and naive comparisons use 2,000 iterations including 1,000 warmup iterations, with target acceptance 0.90. The factor fits use 120,000 sweeps including 60,000 warmup sweeps and retain every 75th subsequent draw. The known-shock and naive comparisons used the installed pre-extension estimator. The proxy fits used FAIRR 1.0.1.9002. The study records the package version, R functions, compiled library, and seeds for each method. Rebuilding on a different toolchain can change floating-point results. [Run settings](results/configuration.csv) · [All attempted fits](results/status.csv) · [Source fingerprints](results/source_id.csv)

The package passed all six test scripts in a clean source build under R 4.5.1 on macOS. `R CMD check --no-manual --no-vignettes` reported one compiler warning from the installed R headers about an unrecognized Clang warning option. After the study, the factor output gained a calendar-label fallback for panels dated only through their proxy readings. The final build reproduced the archived panel example and passed a regression check using the same dates supplied through either input.
