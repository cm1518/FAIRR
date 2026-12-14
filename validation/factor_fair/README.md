# Can a panel recover asymmetric responses to observed and latent shocks?

`FAIRR::factorfair()` estimates a panel's common responses to an observed shock and to latent innovations. A series can respond to all of these shocks through its factor loadings. For example, if a series loads 0.90 on activity and 0.45 on prices, its response at each horizon is 0.90 times the activity response plus 0.45 times the price response. The estimator forms this sum within each posterior draw.

[Presentation (PDF)](slides/factor_fair.pdf) · [Editable Beamer source](slides/factor_fair.tex) · [R interface](../../R/factorfair.R) · [Compiled sampler](../../src/factorfair.cpp)

The current sampler gives every target and background shock a separate impact on each factor. The analyst can fix an impact at zero while estimating a delayed response with a FAIR curve. The methods deck works through background sign recovery, priors on impact, and the distinction between observed and proxied targets. [Identification and sampler slides (PDF)](slides/identification/factor_identification.pdf) · [Editable Beamer source](slides/identification/factor_identification.tex) · [New FRED-QD-sized comparison](../impact_crc/README.md)

## Two factors and two structural shocks

Use `shock_structure = "square"` in `factorfair()`. With two factors, the first structural shock is either observed or measured by the instruments. The second shock is latent. Both columns of the square impact matrix enter the determinant restrictions. The original default, `"additional"`, keeps a separate target alongside two background shocks.

For the square model, start with `parameter_update = "joint"` and `shock_update = "current"` as the comparison baseline. Two independent options, `column_update` and `transport_update`, each default to `FALSE`. Across all four configurations, none of 2,516 Geweke moment checks rejected after the Holm correction. In the [completed simulation](../../paper/data/crc/tables/RESULTS.md), 77 of 192 fits met all the convergence criteria. The baseline passed in 20 of 48 fits.

The [four U.S. applications](../../paper/us_mixing/README.md) compare this baseline with seven alternatives. For the two-factor monetary specification I recommend the elliptical update for dense impacts, the coupled update of impacts and FAIR curves, and parallel tempering together. The four chains passed all 14 checks. No sampler passed for fiscal news, technology or oil supply news. The [length experiment](../../paper/us_crc/README.md) isolates the effect of adding sweeps with no change in the sampler.

[Square model, identification and sampler](square/METHODS.md) · [Posterior validation](square/README.md) · [FRED-QD-sized square experiment](../square_crc/README.md)

The experiments and sampler recommendation below concern the earlier additional-target specification.

## Which sampler should I run?

**For an observed shock, start with `parameter_update = "joint"` and `shock_update = "current"`.** Both arguments default to `"current"`. In three small symmetric panels, the lag-three response passed the mixing checks in all three fits with joint parameters alone and in none with the defaults. Median bulk effective sample size (ESS) rose from 359 to 840. In one longer asymmetric experiment, joint parameters alone delivered 14% more bulk ESS per second.

With two weak instruments, the estimated shock can mix well while its impulse response mixes slowly. None of the 16 simulated 245-series fits passed the lag-three checks at 16,000 sweeps per chain. For each response of interest, check that R-hat is below 1.01 and that bulk and tail ESS are each at least 400. [Sampler settings and Monte Carlo results](joint_sampler/README.md#choosing-an-update) · [All 68 fits](joint_sampler/benchmark.md)

## What changes when the target impact is free?

In 24 paired one-factor panels, the target left the anchor unchanged on impact and produced a +1.30 response to a positive unit shock at quarter three. The free-impact model estimated the positive impact with bias +0.008 and RMSE 0.127. Constraining it to lie on the lag Gaussian gave bias +0.332 and RMSE 0.338. The paired RMSE reduction was 0.211 (Monte Carlo standard error 0.020). For negative unit shocks, impact coverage rose from 4/24 to 23/24 while RMSE rose from 0.108 to 0.132. [Design, estimates and mixing checks](impact_recovery/README.md)

## Monte Carlo results for the legacy specification

These 128 fits use the historical recursive background and a target Gaussian that includes horizon zero. The reproduction code selects `impact = "legacy"`.

<!-- BEGIN GENERATED FACTOR RESULTS -->
At the observed shock's two true peak horizons, the mean responses on the first anchor were **0.797** for a +1 shock (truth 0.850) and **-0.300** for a −1 shock (truth -0.350). At horizon 3 the signed-slope difference excluded zero in **62/64 asymmetric panels** and **9/64 symmetric panels**. The chains met the mixing thresholds for this contrast in 23/64 asymmetric panels.

Each design used 64 datasets. Across the two designs, 128 of 128 fits returned. Each of four chains ran for 200,000 sweeps, including 80,000 warmup. Thinning by 120 retained 1000 draws per chain. 128 of 128 returned fits triggered at least one diagnostic flag. [Run settings](results/configuration.csv) · [All attempts](results/status.csv) · [Mixing by parameter group](results/diagnostics.csv)

The table compares unit responses at their true peak horizons in the asymmetric design. Each mean averages the posterior means across datasets. Coverage is the frequency with which the pointwise 95% interval includes the true ordinate, conditional on a fit returning. The final column is its Monte Carlo standard error in percentage points.

| Shock | Series | Unit shock | Horizon | Truth | Mean | RMSE | Coverage | MCSE (pp) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Observed | series01 | +1 | 3 | 0.850 | 0.797 | 0.114 | 96.9% | 2.2 |
| Observed | series01 | -1 | 5 | -0.350 | -0.300 | 0.124 | 87.5% | 4.2 |
| Latent 1 | series01 | +1 | 0 | 1.000 | 0.971 | 0.109 | 93.8% | 3.0 |
| Latent 1 | series01 | -1 | 0 | -0.600 | -0.524 | 0.124 | 92.2% | 3.4 |
| Latent 2 | series02 | +1 | 0 | 0.900 | 0.798 | 0.162 | 90.6% | 3.7 |
| Latent 2 | series02 | -1 | 0 | -1.250 | -1.167 | 0.159 | 95.3% | 2.7 |

[Every horizon including failed-attempt denominators](results/irf_by_horizon.csv) · [Coverage averaged over estimable horizons](results/irf_by_curve.csv)

The asymmetry test compares signed slopes at a common horizon. It counts samples whose central 90% interval excludes zero. All five contrasts were selected before the reporting runs. The final column counts asymmetric datasets whose chains met the diagnostic thresholds for that specific contrast. All returned fits contribute to the detection counts.

| Series | Shock | Horizon | True contrast under asymmetry | Detections under symmetry | Detections under asymmetry | Passed mixing check under asymmetry |
|---|---|---:|---:|---:|---:|---:|
| series01 | Observed | 3 | 0.743 | 9/64 | 62/64 | 23/64 |
| series01 | Latent 1 | 0 | 0.400 | 7/64 | 56/64 | 35/64 |
| series02 | Latent 2 | 0 | -0.350 | 4/64 | 37/64 | 30/64 |
| series03 | Observed | 3 | 0.989 | 7/64 | 63/64 | 21/64 |
| series04 | Latent 1 | 3 | 0.222 | 4/64 | 3/64 | 9/64 |

The mixing check requires finite rank-normalized split R-hat below 1.01 and both bulk and tail effective sample sizes of at least 400. When a contrast fails, posterior simulation adds uncertainty to the estimated interval and detection decision. The files below also give Monte Carlo coverage and RMSE among the fits that met each target's thresholds. [Contrast estimates and exact binomial intervals](results/contrasts.csv) · [Paired detection differences and Monte Carlo errors](results/paired_detection.csv) · [Target-specific mixing](results/target_mixing.csv) · [All fits and diagnostic-qualified fits](results/diagnostic_qualified_targets.csv)

Latent histories are measured on the 188 likelihood dates, in the original recursive orientation. Sign accuracy classifies an innovation as positive when its posterior probability is at least one half.

| Latent shock | Mean correlation (MCSE) | Path RMSE | Sign accuracy (MCSE, pp) | 95% coverage |
|---|---:|---:|---:|---:|
| Latent 1 | 0.909 (0.006) | 0.423 | 87.5% (0.5) | 95.8% |
| Latent 2 | 0.912 (0.004) | 0.416 | 87.1% (0.5) | 96.6% |

Under asymmetric truth the posterior mean factor histories correlated 0.991 and 0.993 with their generating paths for anchors 1 and 2. Across the 20 free loading coefficients, posterior means had RMSE 0.031. [Shock histories](results/shock_recovery.csv) · [Factors](results/factor_recovery.csv) · [Loadings](results/loadings.csv)

With 1,024 independent prior-predictive paths per specification, 0/54 production moments rejected after Holm adjustment at 5%. A one-period lag error in the observed shock rejected 5/54 moments across the two specifications using 256 paths each. [Geweke moment estimates](results/geweke.csv) · [Exact numerical checks](results/checks.csv)
<!-- END GENERATED FACTOR RESULTS -->

## Model

For a panel of $p$ series and $r$ factors, the measurement equation is $y_t=\alpha+\Lambda f_t+e_t$, with independent Gaussian measurement errors of variance $D=\mathrm{diag}(d_1,\ldots,d_p)$. The scalar series $z_t$ is the target innovation. The $r$ latent innovations $u_t$ are independent standard normals across shocks and dates, independent of $z$ and the measurement errors. An observed target conditions the likelihood on the supplied path. With one or two noisy readings, the sampler draws the latent target path jointly with the panel parameters. [Proxy specification and checks](../proxy_fair/README.md)

Write $x^+=\max(x,0)$ and $x^-=\min(x,0)$, component by component. With $m=1/\sqrt{2\pi}$, a latent innovation has centered signed parts $v_t^+=u_t^+-m$ and $v_t^-=u_t^-+m$. Centering gives a zero mean for the latent common component even if the two slopes differ. The factor dynamics are

$$
 f_t=\sum_{h=0}^{H}\left(g_h^+z_{t-h}^+ + g_h^-z_{t-h}^- +
 B_h^+v_{t-h}^+ + B_h^-v_{t-h}^-\right).
$$

Each $g_h^s$ is an $r$-vector. Each $B_h^s$ is an $r\times r$ matrix, with the receiving factor in the row and the originating shock in the column. At horizons $1,\ldots,H$, each entry follows one curve $a\exp[-(h-b)^2/(2c^2)]$ with $c>0$. At horizon zero, `factorfair()` separately estimates every target and background slope allowed by the restrictions. The observed and proxied target use the same parameterization. Setting `asym=FALSE` shares slopes across signs at each horizon. In `impact="legacy"`, the target impact is $g^s(0)$ from the lag curve.

### Identification and interpretation

The ordered anchors have identity loading rows and retain their own measurement errors. In default `recursive` mode, both background impact matrices are lower triangular with positive diagonals. In `dense` mode all background entries can move. For a candidate vector of signs $s$, form $M_s$ by selecting column $j$ from $B_0^{s_j}$. Every $M_s$ must be nonsingular and all determinants must have the same sign. With one switching column this is Barnichon and Matthes’s two-determinant condition. With several switching columns, checking just the all-positive and all-negative matrices can admit conflicting shock histories. The general test is equivalent to the P-matrix condition for the associated linear complementarity problem. [Barnichon and Matthes, online appendix, §4](https://cm1518.github.io/files/FAIR_OnlineAppendix.pdf#page=10) · [Murty (1972)](https://www.sciencedirect.com/science/article/pii/0024379572900195)

To see the connection, subtract the target, earlier shocks and centering terms from the factor observation and call the remainder $w$. Write $x=\max(u,0)$ and $y=\max(-u,0)$. Then $w=B_0^+x-B_0^-y$, with $x,y\geq 0$ and $x_j y_j=0$. Set $A=(B_0^-)^{-1}B_0^+$. Replacing the columns of $B_0^-$ indexed by $S$ with their positive-branch columns gives determinant $\det(B_0^-)\det(A_{SS})$. Thus checking the common determinant sign is exactly checking that all principal minors of $A$ are positive. For two asymmetric background shocks, the sampler checks four column combinations. It caches the resulting inverses and log determinants. If only $k$ columns switch, there are $2^k$ distinct matrices to check. This cost grows with the number of asymmetric background shocks. A larger panel with the same factor count increases measurement work while leaving the number of sign combinations unchanged.

Given the factor path, target path, presample background shocks and parameters, this condition recovers the background signs and magnitudes one date at a time. Factor measurement error and proxy noise leave uncertainty about those paths. An analyst who wants a particular dense column to stand for a particular economic shock must supply labeling restrictions or informative priors. In particular, a unique inverse for given matrices does not resolve observational equivalence across parameter draws.

A dense sweep also proposes all free background entries jointly. When restrictions permit a sign reversal, the sampler can reflect a whole background shock and swap its signed responses. These moves allow transitions between determinant orientations. Finite chains can still mix slowly. `fit$diagnostics$orientation` reports the fraction of retained draws with negative determinants and the number of switches between retained draws in each chain.

Use `fair_impact(fixed=..., sign=..., mean=..., covariance=...)` to restrict impact slopes in anchor units. Named covariance blocks can couple signs, shocks, and factors. A restriction on a nonanchor response generally also involves its loadings. The implementation supports restrictions on entries of factor impact matrices. Multi-horizon, long-run and narrative restrictions would require additional code. [API and prior examples](../../man/fair_impact.Rd)

For a $+1$ observed shock relative to zero, series $i$ responds by $\lambda_i'g_h^+$. For a $-1$ observed shock its response is $-\lambda_i'g_h^-$. For latent shock $j$, replace $g_h^s$ with column $j$ of $B_h^s$. A horizon-specific asymmetry contrast subtracts the two *signed slopes*. It equals the sum of the actual $+1$ and $-1$ responses and vanishes under symmetry. The origin used to center the latent split cancels in these interventions.

The finite lag structure and Gaussian response shapes follow the FAIR approach of Barnichon and Matthes. The factor loadings impose a common structure on responses across series. The panel estimator and simulations here are specific to this repository. [Barnichon and Matthes (2018)](https://doi.org/10.1016/j.jmoneco.2018.04.013) · [Stock and Watson on structural dynamic factor models](https://www.princeton.edu/~mwatson/papers/Stock_Watson_HOM_Vol2.pdf)

## Fit a simulated panel

With this checkout installed, run the following from the repository root. Rows of `Y` and entries of `Z` refer to the same dates. The explicit seed controls the posterior simulation.

```r
source("validation/factor_fair/mc_design.R")
d <- factor_mc_data("asymmetric", 1L)
cfg <- read.csv("validation/factor_fair/results/configuration.csv")
fit <- FAIRR::factorfair(d$Y, d$Z, r = 2, anchors = c("series01", "series02"),
                        H = 12, K = 1, asym = TRUE, seed = d$fit_seed, impact = "legacy",
                        chains = cfg$chains, iter = cfg$iter,
                        warmup = cfg$warmup, thin = cfg$thin)
fit$irf$unit_response$mean["series03", "observed", "negative", "3"]
fit$irf$asymmetry$low90["series01", "observed", "3"]
fit$innovations$prob_positive[, "latent1"]
```

`unit_response` reports the realized unit-shock effects; `signed_slope` reports coefficients on signed regressors. Both have posterior means and pointwise 95% intervals. The central 90% asymmetry interval uses paired draws. The factor path begins at the first date with a complete observed-shock history. The first $H$ latent innovations enter as unobserved history and receive the same Gaussian prior as the others.

## Posterior algorithm

These steps describe the default sampler. The [joint sampler study](joint_sampler/README.md) explains two optional changes to steps 2 and 3. It compares the original sampler, each change in isolation and both changes together on identical panels.

1. Conditional on the innovations and response curves, compute every factor by convolution. Update the intercepts, free loadings, and measurement variances using their Gaussian and inverse-gamma conditional distributions.
2. For each latent innovation $u_{jt}$, use all observations it affects. At any such date the panel mean equals the fitted mean at $u_{jt}=0$ plus $G_h^s u_{jt}$, where $G_h^s=\Lambda B_{h,\cdot j}^s$ on sign branch $s$. If $r_h$ is the residual at zero, set $A_s=1+\sum_h(G_h^s)'D^{-1}G_h^s$ and $b_s=\sum_h(G_h^s)'D^{-1}r_h$. The branch is normal with mean $b_s/A_s$, variance $1/A_s$, truncated to its half-line. Its probability is proportional to $A_s^{-1/2}\exp[b_s^2/(2A_s)]\Phi(s b_s/\sqrt{A_s})$ with $s=+1,-1$. Integrating over each half-line accounts for uncertainty about the innovation's sign.
3. Conditional on both shock histories, draw amplitudes and impacts using the signed designs. Use a Metropolis step for each Gaussian center and log width.
4. Hold the factor path and presample innovations fixed and propose changes to the curve parameters or impact coefficients. Recover the innovations from the factor equation in date order. Recursive mode uses triangular substitution. Dense mode solves $M_s u_t=w_t$ using cached inverses and keeps the sign-consistent solution. The log density in factor coordinates includes $-\sum_{t=H+1}^T\log|\det M_{s_t}|$. Another proposal translates a factor and offsets the measurement intercepts. A joint scale proposal rescales one latent shock branch, compensating its coefficients and the mean shift from centering. Proposal scales adapt during warmup.
5. In each retained draw, multiply the factor responses by that draw's loadings to obtain series responses. Compare the chains at the series, sign and horizon of interest. The `diagnostics$interweaving` tables record acceptance and nonfinite proposals. Chronological inversion can amplify small perturbations for some filters, which makes holding the factor path fixed a poor way to move between those parameter values.

The priors use the supplied units. Free loadings and Gaussian amplitudes have standard-normal priors. The default impact prior has zero means and identity covariance on the free entries, restricted to the specified signs and admissible background matrices. This gives positive half-normal own impacts in recursive mode. Analysts can change the means and covariance or fix entries exactly. Intercepts have normal standard deviation 5. Measurement variances have inverse-gamma shape 3 and scale 2. A center has prior mean $H/2$ and standard deviation $\max(1,H/3)$; a width has lognormal prior with log-location $\log\max(1,H/4)$ and log-scale 0.55.

## Validation of the free-impact sampler

The [December 2026 sampler audit](audit/README.md) repeated the archived tests and added checks of the default recursive prior, unrestricted dense orientation, two estimated proxy reliabilities and a small asymmetric posterior computed independently. The audit also documents a numerical correction to fixed-path proposals in recursive and dense mode.

A joint-distribution test crossed recursive or dense impacts, symmetric or asymmetric responses, and observed or proxied targets. Each of the eight cells used 1,024 independent prior-predictive panels, a correlated Gaussian impact prior restricted by signs and support, and four posterior sweeps. **0 of 208 moment tests rejected** at 5% after Holm adjustment. Reversing the observed shock dates in 384 independent dense asymmetric panels made **9 of 25** tests reject. A separate deterministic check compares dated convolutions, shock-sign probabilities, the mixed-column inverses, and the numerical Jacobian with independent calculations. These checks test the implementation. They do not measure finite-sample recovery or convergence on a large panel. [Moment estimates, Monte Carlo errors and adjusted p-values](results/impact_geweke.csv) · [Geweke experiment](impact_geweke.R) · [Numerical regression](../../tests/factor-impact.R) · [Public API regression](../../tests/factor-impact-api.R)

Run `Rscript --vanilla validation/factor_fair/impact_geweke.R 4` from the repository root with this checkout installed to reproduce the moment table.

## Legacy study design and numerical validation

The two designs share each replication's standard-normal shocks and measurement noise. There are 12 indicators, 200 dates, two latent innovations, one observed innovation and 12 lags. The first two rows of the loading matrix are the anchors. Series 3 loads $(0.90,0.45)$, and series 4 loads $(-0.35,1)$. Both models are fit with asymmetric curves. Recovery is scored in the declared anchor orientation. Rows within one dataset share shocks, parameters and draws; Monte Carlo standard errors use the independent dataset as the sampling unit. [Data-generating parameters and prespecified contrasts](mc_design.R)

Four held-out fits guided the chain length before the 64 reporting seeds were used. Increasing the interwoven sampler from 40,000 to 200,000 sweeps raised the median bulk effective sample size for the observed-shock contrast at horizon 3 from 21 to 283 under symmetric truth and from 127 to 380 under asymmetric truth. Even at 200,000 sweeps, the corresponding fit-wide median maximum R-hat values were 1.41 and 1.28. We used the longer schedule for every reporting dataset and kept every returned fit in the recovery estimates. [Pilot settings, source fingerprints and per-fit diagnostics](results/pilot_comparison.csv)

An independent forward convolution tests dates, centering and signs. One-dimensional numerical integration checks a latent shock's sign probability at the beginning, middle and end of its history. Inverting the independent factor map recovers the shocks, and a finite-difference determinant checks the change of variables for both specifications. In the symmetric case, we integrate the compiled mean's impulse map over Gaussian innovations and compare the resulting likelihood and smoothed moments with an independently implemented Kalman filter and smoother. A Geweke experiment starts at an exact joint prior draw and compares moments before and after posterior updates. A separate run deliberately delays the observed shock. [Regression tests](../../tests/factorfair.R) · [Joint-distribution experiment](geweke.R) · [Geweke (2004)](https://doi.org/10.1198/016214504000001132)

## Reproduction

The free-impact source package (1.0.1.9003) passed all eight regression scripts in `R CMD check --no-manual --no-vignettes` on arm64 with R 4.5.1. The check reported zero errors, zero notes and one warning from Apple clang about a diagnostic group in R’s installed `R_ext/Boolean.h`. An explicit legacy refit reproduced the archived four-chain worked example at a tolerance of $10^{-12}$.

From the repository root, install FAIRR with its declared dependencies and a C++17 toolchain. The study uses four chains per fit. Reporting seeds are distinct from pilot seeds; each latent-shock score uses the orientation specified in the design. The archived fit on the first asymmetric reporting dataset can be inspected directly or refit with its archived sampling seed and controls.

```sh
R CMD INSTALL --preclean .
Rscript --vanilla validation/factor_fair/example.R
Rscript --vanilla validation/factor_fair/example.R --refit
Rscript --vanilla validation/factor_fair/report.R
(cd validation/factor_fair/slides && tectonic factor_fair.tex)
```

To regenerate the checks and all 128 fits, use an empty output directory. This command takes the controls from the published configuration. It uses up to eight independent dataset workers on Unix-like systems.

```sh
replay=$(mktemp -d)
FAIR_FACTOR_CHECKS_OUT="$replay/checks.csv" Rscript --vanilla tests/factorfair.R
Rscript --vanilla validation/factor_fair/geweke.R 4 "$replay"
Rscript --vanilla -e '
  x <- read.csv("validation/factor_fair/results/configuration.csv")
  source("validation/factor_fair/mc_run.R")
  factor_mc_main(c("report", commandArgs(TRUE)[1], x$iter, x$warmup, x$thin, 8))
' "$replay"
Rscript --vanilla validation/factor_fair/mc_summarize.R "$replay"
```

A checkpoint records each attempted fit, including any failure. The harness checks the saved configuration, source files and installed binary before resuming a partial run. The archived compressed CSVs retain replication-level responses, asymmetry decisions, shock and factor recovery, loadings and diagnostics. Rebuild the local figures and slide tables with [report.R](report.R). [Monte Carlo runner](mc_run.R) · [Aggregation](mc_summarize.R) · [Worked example](example.R) · [Source fingerprints](results/source_id.csv)
