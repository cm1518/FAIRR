# Joint estimation of asymmetric FAIR responses

Joint estimation recovered both peak responses in the observed-shock, one-component experiment. For a −1 shock, the original estimator averaged +0.042 at horizon 6, where the true response was −0.600. The corrected estimator averaged −0.530 and reduced peak RMSE from 0.642 to 0.164. Average coverage of the negative response rose from 1.2% to 88.2%, falling 1.8 percentage points short of the prespecified 90% threshold. [Primary criteria and Monte Carlo standard errors](results/mc_primary_criteria.csv)

[Presentation (PDF)](slides/fairr.pdf) · [Beamer source](slides/fairr.tex)

## Monte Carlo results

Each row summarizes the same 64 asymmetric datasets. The means and RMSEs refer to the fixed population peak horizon. Coverage refers to the pointwise 95% posterior intervals averaged across 13 horizons. Parentheses give the Monte Carlo standard error in percentage points for corrected coverage.

| Shocks | Response | True peak | Original mean | Corrected mean | Original RMSE | Corrected RMSE | Original coverage | Corrected coverage |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Observed | +1, horizon 3 | +1.000 | +0.697 | +0.950 | 0.329 | 0.138 | 65.3% | 91.2% (2.1) |
| Observed | −1, horizon 6 | −0.600 | +0.042 | −0.530 | 0.642 | 0.164 | 1.2% | 88.2% (2.9) |
| VAR | +1, horizon 3 | +1.000 | +0.370 | +0.892 | 0.654 | 0.205 | 36.8% | 82.8% (3.0) |
| VAR | −1, horizon 6 | −0.600 | −0.099 | −0.411 | 0.509 | 0.298 | 71.3% | 80.5% (3.3) |

With observed shocks, both peak means were within 0.10 of the truth and both RMSEs fell. At the negative peak itself, the corrected interval covered in 54/64 datasets and the original interval covered in 0/64. Unrestricted joint OLS with the same observed shocks averaged −0.596 there, with RMSE 0.182. Using VAR-estimated shocks, the corrected mean was −0.411 and its conditional interval covered at the peak in 42/64. [Peaks and paired differences](results/mc_peak_comparison.csv) · [Coverage across horizons](results/mc_curve_comparison.csv)

After inspecting preliminary coverage, we reran the 64 observed-shock asymmetric datasets with a tighter prior on Gaussian locations and widths, setting `sdpar = H/3 = 4` in place of the default 20. The negative peak mean moved from −0.530 to −0.546 and its RMSE fell from 0.164 to 0.136. Average negative-response coverage increased by 0.96 percentage points (paired Monte Carlo standard error 0.53 points) to 89.2%. Positive-response coverage was 91.1%. This exploratory change improved negative-peak accuracy on the same samples and still missed the 90% negative-coverage criterion. The package retains its original prior dispersion. [Paired sensitivity estimates](results/mc_prior_summary.csv) · [Per-dataset responses](results/mc_prior_estimates.csv)

The true difference in Gaussian amplitudes was zero in the symmetric design and 0.4 in the asymmetric design. For each estimator, the central 90% posterior interval for the difference excluded zero in 7/64 symmetric datasets (10.9%). Under asymmetry, it excluded zero in 53/64 datasets (82.8%) with observed shocks and in 32/64 (50.0%) with VAR shocks. [Detection frequencies and exact binomial intervals](results/mc_amplitude_detection.csv)

Fitting the sign-specific model to symmetric data also improved recovery. With observed shocks, average pointwise coverage was 94.1% for +1 shocks and 96.0% for −1 shocks, up from 17.8% and 18.3%. In the single-curve symmetric designs the corrected observed-shock estimator covered 94.4% with one component and 93.3% with two. The two-stage estimator covered 65.7% and 71.6% in those same designs, even though the extracted shocks correlated on average 0.972 and 0.942 with the simulated innovations. [Curve comparisons](results/mc_curve_comparison.csv) · [Shock recovery](results/mc_shock_recovery.csv)

In the asymmetric two-component design, the observed-shock estimator returned 60/64 fits within the default timeout. On those 60 matched datasets, positive-response RMSE across horizons fell from 0.264 to 0.103, and negative-response RMSE fell from 0.274 to 0.100. Each side covered 93.1% among returned fits, or 87.3% counting a timeout as a failure to deliver a covering interval. At least one sampler diagnostic flagged 54/60 observed-shock fits and 49/64 VAR fits. R-hat or effective sample size flagged the response curves themselves in 40/60 and 41/64 fits. These frequencies limit confidence in individual two-component fits. [Coverage with all attempts](results/mc_all_attempt_coverage.csv) · [Sampler diagnostics](results/mc_diagnostics.csv)

All four timeouts returned four complete chains when replayed with the same seeds, a 900-second allowance and two concurrent fits. They took 101–124 seconds on replay. Including those four estimates gives coverage of 92.4% (+1 shocks) and 90.9% (−1 shocks), and curve RMSE of 0.106 and 0.107. Three of the four replays still triggered diagnostics. [Timeout replay results](results/timeout_recovery/sensitivity.csv) · [Replay diagnostics](results/timeout_recovery/diagnostics.csv)

![True response and average estimated response by design, shock sign and estimator.](results/mc_recovery.png)

## Estimator and interpretation

The earlier asymmetric fits each regressed the entire outcome on one sign's shock history. That omitted the other sign's contribution. Although the positive and negative parts of a shock have zero product at the same date, their uncentered lag columns have nonzero cross-products across dates. A separate regression can therefore give the wrong sign at a peak even with independent innovations and observed shocks. [Derivation and baseline estimates](../README.md)

Both exported functions now fit the positive and negative shock histories in a single conditional likelihood with one disturbance variance. With the signed regressors $Z^+=\max(Z,0)$ and $Z^-=\min(Z,0)$, linear symmetry means $\psi^+_h=\psi^-_h$. The response to a shock of size −1 is $-\psi^-_h$. Each sign has its own Gaussian components and the same prior centers. With two components, the centers are ordered separately within each sign. The published structural model uses the signed shocks in the same equation and infers innovations recursively. Here the likelihood conditions on observed shocks or on estimates from a first-stage VAR. [Barnichon and Matthes, section 4](https://cm1518.github.io/files/asymMP.pdf#page=18)

The first likelihood date has a complete history of the current shock and its $H$ lags. When the wrapper adjusts for a trend or for controls, it constructs the signed lag matrices first. On the retained dates, it uses a QR decomposition of the nuisance design (an intercept plus the trend or controls) to transform the outcome and all lag columns into a common orthonormal residual space. This gives independent Gaussian errors with the correct residual degrees of freedom. It accounts for the nonzero mean that asymmetric effects can produce even with mean-zero shocks.

The public `psi` fields still report signed slopes. The new `unit_response` fields report the actual responses to +1 and −1 shocks, including correctly ordered intervals. `fair$asymmetry$psi` computes the difference between the two slopes draw by draw. For one Gaussian per sign, `fair$asymmetry$peak` gives the posterior mean and a central 90% interval for $a_+-a_-$. Each amplitude is the height at the Gaussian's continuous center, which can fall between observed horizons. `stan` summarizes the full fit. The two legacy Stan summaries expose the corresponding side and share the disturbance and joint log posterior.

The VAR path now uses the same Cholesky normalization for shock extraction and for its IRF, converts prior peak positions to zero-based horizons, and materializes the selected lag order for the VAR bootstrap. Named bootstrap bounds describe the VAR IRF. The FAIR credible intervals condition on the estimated shock and prior centers. Short horizons use raw VAR ordinates when quadratic smoothing is underdetermined. For two components the VAR prior requires two distinct signed extrema. Both wrappers reject an empty likelihood.

## Validation design

The four earlier designs reuse the same 64 datasets per design, DGP parameters, seeds, prior settings and sampling controls. A fifth design uses two Gaussian components per sign. Its positive components are $(1,3,1.5)$ and $(-0.8,8,1.2)$, and its negative signed components are $(0.6,4,1.25)$ and $(-1.05,9,1.4)$, in amplitude, center and width order. Both revisions were fit to its 64 datasets. Each dataset contains 200 observed dates with responses through horizon 12. Each fit uses four chains of 2,000 iterations, half for warmup, target acceptance 0.95, and maximum tree depth 12. [Data generation and source verification](mc_designs.R) · [Archived audit](../README.md)

The main recovery check uses the observed-shock, one-component asymmetric design. Its targets are +1.0 at horizon 3 for a +1 shock and −0.6 at horizon 6 for a −1 shock. The criteria are mean estimates within 0.10 of those targets, lower peak RMSE than in the archived run, and at least 90% average pointwise coverage on each side. The symmetry test records whether the 90% posterior interval of the paired amplitude contrast excludes zero. The paper's detection frequencies refer to its own structural Monte Carlo design. [Barnichon and Matthes, online appendix §7](https://cm1518.github.io/files/FAIR_OnlineAppendix.pdf#page=16)

Monte Carlo standard errors treat datasets as independent. Comparisons between revisions use paired errors on the same datasets. Pointwise coverage averaged over horizons is the proportion covered within each dataset, averaged across datasets. The corrected campaign attempted 640 fits on 320 datasets, with eight datasets in progress at a time. Of these fits, 636 returned all four chains and 4,000 post-warmup draws. Across these fits there were 1,552 divergent transitions and 65 tree-depth hits in 2,544,000 draws. The primary tables include all returned fits and identify failed calls separately. [Per-call status](results/final_mc/status.csv) · [Per-fit diagnostics](results/final_mc/diagnostics.csv)

## Likelihood, sampler and package checks

Across the four combinations of sign specification and component count, the compiled log-density differences agreed with independent forward accumulation and R prior densities to within 5.4 × 10⁻¹⁵. Mixed-sign impulses entered on the correct dates, the asymmetric likelihood reduced to the symmetric likelihood at equal curves, and the negative-shock intervals matched an explicit draw-by-draw transformation. Residual sums of squares after projecting out trend or controls agreed with an explicit least-squares regression to within 2.9 × 10⁻¹³. The public VAR bootstrap returned named, finite bounds in a clean R process. [Numerical results](results/checks.csv)

The Geweke experiment started 2,048 independent paths per configuration from the exact joint prior predictive distribution with fixed shocks and hyperparameters. None of 98 production moments rejected after Holm adjustment. Delaying one shock history by one period triggered 37 rejections in the control, with at least one detection in every configuration. Production recorded 93 divergences and 842 tree-depth hits in 131,072 transitions. This experiment assesses posterior invariance at the chosen settings. The Monte Carlos assess ordinary fits started from the wrapper's initialization. [Geweke results, precision and diagnostics](results/geweke.md)

We reran three datasets with weak negative peaks and mixing warnings, plus one reference dataset, using dispersed initial locations, 8,000 iterations per chain and target acceptance 0.99. On the three selected datasets the largest R-hat fell below 1.005 and divergences fell to zero. Their mean responses at horizon 6 moved by at most 0.015, and all three intervals still missed −0.6. The reference fit acquired five divergences. These selected reruns describe how the estimates changed with more sampling. [Per-dataset estimates, intervals and diagnostics](results/mc_mixing.csv)

The package was built from source on arm64 with R 4.5.1 and RStan 2.32.7. `R CMD check --no-manual --no-vignettes` ran the regression tests successfully. It reported one compiler warning from R's installed `R_ext/Boolean.h`, where Apple clang ignored an unknown diagnostic group, and zero errors or notes.

## Reproduction

From the repository root, build the archived package in one private library and the working source in another. The first command installs missing baseline dependencies. The two fits use separate R processes so their registered Stan modules stay distinct.

```sh
export FAIRR_VALIDATION_HOME="${TMPDIR:-/tmp}/fairr-audit-175988e"
sh validation/build.sh
baseline="$FAIRR_VALIDATION_HOME/lib"
replay=$(mktemp -d "${TMPDIR:-/tmp}/fairr-joint-replay.XXXXXX")
mkdir -p "$replay/lib" "$replay/results"
export R_LIBS_SITE="$baseline"
export R_LIBS_USER="$replay/lib"
R CMD INSTALL --preclean --library="$R_LIBS_USER" .
FAIR_CHECKS_OUT="$replay/results/checks.csv" Rscript --vanilla tests/joint.R
Rscript --vanilla validation/corrected/geweke.R 2 "$replay/results"
R_LIBS_USER="$baseline" FAIR_MC_DIR="$replay/baseline_k2" Rscript --vanilla validation/corrected/mc_baseline.R 64 4
FAIR_MC_DIR="$replay/joint_mc" Rscript --vanilla validation/corrected/mc_joint.R 64 4
Rscript --vanilla validation/corrected/mc_mixing.R "$replay/joint_mc" "$replay/results/mc_mixing.csv"
Rscript --vanilla validation/corrected/mc_prior.R "$replay/joint_mc" "$replay/results" 4
Rscript --vanilla validation/corrected/mc_recover.R "$replay/joint_mc" "$replay/results/timeout_recovery" 2
Rscript --vanilla validation/corrected/mc_compare.R validation/results/mc "$replay/baseline_k2" "$replay/joint_mc" "$replay/results"
Rscript --vanilla validation/corrected/mc_plot.R "$replay/results"
```

The scripts compare the installed functions and Stan sources with the intended source revision and record checksums alongside the results. Separate seeds identify each simulated dataset and each wrapper call. The deterministic checks also run as part of `R CMD check`. [Regression tests](../../tests/joint.R) · [Numerical checks](results/checks.csv) · [Environment](results/environment.csv)
