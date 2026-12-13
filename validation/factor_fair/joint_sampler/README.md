# Joint updates for the factor FAIR posterior

The two switches in [factorfair()](../../../R/factorfair.R) address different sources of posterior dependence. The shock update moves innovations together across dates and series. The parameter update lets the impact slope and the lag curve of a given response move together. Both switches preserve the model, priors and identifying restrictions. Both default to `current`.

[Local efficiency comparison](benchmark.md) · [Geweke results by experiment](results/geweke_summary.csv) · [Independent posterior benchmark](results/fixed_panel.csv)

The [CRC comparison on 23 matched datasets](../../joint_crc/README.md) uses joint parameters and the original shock update, with the same data, seeds and chain lengths as the preceding FRED-QD-sized Monte Carlo.

## Choosing an update

**For an observed shock, start with `parameter_update = "joint"` and `shock_update = "current"`.** This moves free impact slopes and FAIR lag curves together while retaining the single-shock draws. With weak instruments, compare this setting with joint shock draws on your own panel. Check the impulse response at each horizon of interest, even if the shock history looks well estimated.

### Monte Carlo results

The [68 local fits](benchmark.md) compare four samplers on 17 matched cases. Each fit uses four chains. Within a case, the data, priors, chain seeds and run lengths are identical. We check the first anchor’s response three quarters after the target shock. A fit passes when R-hat is below 1.01 and both bulk and tail effective sample sizes (ESS) are at least 400.

| Sampler | `parameter_update` | `shock_update` | Small symmetric median bulk ESS | Small panels passing | Long asymmetric bulk ESS per second |
|---|---|---|---:|---:|---:|
| Default | `"current"` | `"current"` | 359 | 0/3 | 216 |
| Joint shocks | `"current"` | `"joint"` | 281 | 0/3 | 139 |
| **Joint parameters** | `"joint"` | `"current"` | **840** | **3/3** | **247** |
| Both | `"joint"` | `"joint"` | 789 | 3/3 | 151 |

Both experiments in the table use an observed shock. The small panels have 12 series and 144 dates. The chains ran for 16,000 sweeps each. In the longer one-factor experiment, all four samplers passed after 120,000 sweeps per chain. Joint parameters alone delivered **14% more bulk ESS per second** than the default for the difference in signed slopes. All four 90% intervals contained the true difference of 0.85. This timing comes from one dataset under concurrent local load.

**Large panels need longer runs.** None of the 16 FRED-QD-sized fits with 245 series and 271 dates passed at 16,000 sweeps per chain. In the symmetric example with two weak instruments, joint shocks alone increased bulk ESS from 6 to 44 and reduced R-hat from 1.687 to 1.085. In the asymmetric example with two instruments, only 3.2% of windows proposing a sign change were accepted.

![Bulk effective sample sizes and R-hat for the lag-three response across four samplers on small and FRED-QD-sized simulated panels](results/mixing.png)

On the six small panels with two instruments, the target shock at the midpoint passed the mixing checks in five fits with both updates, compared with two under the original sampler. None of the six lag-three responses passed with either configuration. The [secondary diagnostics](results/benchmark_mixing.csv) count passes separately for each quantity. The [path summaries](results/benchmark_paths.csv) score all likelihood dates. No short comparison passed for both the default and candidate samplers on the lag-three response, so we report efficiency ratios for that response only in the longer experiment.

## Examples

The examples reproduce two small-panel fits. Install the checkout and run them from the repository root.

```r
source("validation/impact_crc/design.R")

# Recommended starting point for an observed shock.
d <- large_data("symmetric", 901L, "pilot", p = 12, T = 144)
fit <- FAIRR::factorfair(d$Y, d$target, r = 2, anchors = 1:2, H = 8,
                         asym = FALSE, shock_update = "current",
                         parameter_update = "joint", seed = 83200010,
                         iter = 16000, warmup = 6000, thin = 10)
fit$data$shock_update
fit$diagnostics$parameter_blocks$chain1$accepted

# This short two-instrument example illustrates the convergence problem.
d <- impact_data("dense", 91L, "pilot", p = 12, T = 144)
instruments <- FAIRR::fair_proxy(d$m, reliability_prior = c(1, 1), center = 0, scale = 1)
fit <- FAIRR::factorfair(d$Y, instruments, r = 2, anchors = 1:2, H = 8,
                         asym = TRUE, impact = impact_model("dense"),
                         parameter_update = "joint", seed = 83200040,
                         iter = 16000, warmup = 6000, thin = 10)
```

To compare both updates on the same dataset, change `shock_update` to `"joint"` and keep the seed and other arguments fixed. Inspect `fit$diagnostics$shock_blocks$chain1` for joint draw counts and sign changes.

## Sampling histories

[Shock update in C++](../../../src/factorshocks.h) · [Independent numerical checks](../../../tests/factor-joint-shocks.R)

**Symmetric responses.** Let $x_t$ stack the $r$ background shocks. If there are proxy readings, prepend their common target shock to $x_t$. With an observed target, subtract its contribution as a known offset. Write $q$ for the dimension of $x_t$, $G_h$ for its $r \times q$ response matrix at lag $h$ and $D$ for the diagonal measurement covariance. Define

$$
W=\Lambda'D^{-1}\Lambda,\qquad
s_t=\Lambda'D^{-1}(y_t-\alpha-\Lambda f_t^{\mathrm{observed}}).
$$

Stack the innovations by date, including the $H$ presample dates. Start the precision $Q$ at the identity and the information vector $b$ at zero. For every panel likelihood date $t$ and all lags $h,k=0,\ldots,H$, the panel adds

$$
Q_{t-h,t-k}\mathrel{+}=G_h' W G_k,\qquad
b_{t-h}\mathrel{+}=G_h' s_t.
$$

The vector contribution is counted once per $h$. Each available proxy adds its own precision and linear term to the target coordinate on its measurement date, including presample dates. A missing reading contributes zero.

The scalar half-bandwidth is $q(H+1)-1$. For the wide panel with two factors, a proxied target, 271 dates and eight lags, the band stores 21,951 doubles for the precision of 813 innovations. A dense array would require 660,969. The sampler factors the lower band in place as $Q=CC'$ and solves

$$
C'x=C^{-1}b+\epsilon,\qquad \epsilon\sim N(0,I).
$$

This replaces the one-at-a-time shock sweep. The code calculates the observed contribution directly before forming the score. This matters for numerical accuracy. In a one-factor stress test, starting the previous shock at $10^{16}$ caused cancellation when subtracting its contribution from a rounded residual. The direct calculation recovers the correct conditional mean of 0.25 and a conditional mean factor of 0.75. Invalid pivots or nonfinite solves stop the chain. The solver never changes the target precision by adding a ridge.

**Asymmetric responses.** The sampler first performs the original exact single-site updates, then randomly shifts a partition of the history into windows. The maximum window length is $\min(H+1,\max(1,\lfloor24/q\rfloor))$ dates. All latent shocks in each window move together. For the current signs $s$, the response map within the window is linear after removing its raw contribution from the panel. The outside history and centering terms stay in the offset.

The proposal $q_s$ is the untruncated Gaussian obtained by extending that linear map across all signs. If $y$ has the same signs as the current window $x$, the update is accepted. Otherwise, recompute the Gaussian $q_{s'}$ under the proposed signs and use the log ratio

$$
\log \pi(y)-\log \pi(x)+\log q_{s'}(x)-\log q_s(y).
$$

The posterior difference includes the actual signed panel fit, the innovation prior and proxy terms. Both proposal densities include their log determinants. The single-site sweep remains useful when many sign changes in one proposal would be unlikely.

## Moving impacts and lag curves together

[Parameter update in C++](../../../src/factorparameters.h) · [Forward and reverse density checks](../../../tests/factor-joint-parameters.R)

Once per receiving factor and shock, the additional proposal groups both signs, or one shared branch under symmetry. The shape vector $\theta$ contains standardized centers and log widths. The linear coefficients $\beta$ contain the lag amplitudes and any free impact slopes. Fixed impacts remain in the offset. In legacy mode the target Gaussian starts at horizon zero.

At fixed shocks, propose $\theta'$ by a symmetric Gaussian random walk. At each shape the unrestricted conditional kernel in the linear coefficients is Gaussian. In absolute coordinates write its exponent as $c+h'\beta-\beta' A\beta/2$. With $X$ the block design, the precision is $A=P+W_{ii}X'X$. The prior term $P$ uses the appropriate submatrix of the full prior **precision**, and $h$ includes correlations with every impact held fixed in this proposal. The implementation computes the equivalent expressions in increments around the current coefficients.

Propose $\beta'$ from that unrestricted Gaussian at $\theta'$. The full Metropolis ratio simplifies to the difference in

$$
\log p(\theta)+c+\tfrac12 h'A^{-1}h-\tfrac12\log|A|.
$$

Reject a proposed block that violates a sign or any mixed-determinant restriction. Repeated drawing until admissibility would change the proposal density. On rejection all current coefficients, factors and cached quantities stay in place. For each block the random walk adapts its regularized covariance and scale during warmup, aiming at 25% acceptance. Tuning freezes before retained sampling. Existing coordinate updates, dense reflection and interweaving continue to run.

**Reading diagnostics.** Counts cover post-warmup sweeps before thinning. Shock counters distinguish windows with a sign change (`sign_proposed` and `sign_accepted`) from the number of individual shocks that switch (`flips_proposed` and `flips_accepted`). In symmetric mode each draw spans the full history. For parameters, matrix rows index receiving factors and columns index the target then background shocks in order. `rejected` counts ordinary Metropolis rejections. Sign, orientation, singularity and numerical rejections have separate counters. `tuning` times the corresponding `shape_cholesky` slice is the final proposal root in standardized shape coordinates.

## Posterior validation

The [Gaussian checks](../../../tests/factorfair.R) use zero and basis-vector inputs to the production sampler to recover the entire conditional mean and covariance. These agree with independent dense and Kalman calculations to within $10^{-10}$. The [asymmetric checks](../../../tests/factor-joint-shocks.R) compare both directions of the Metropolis proposal with a direct panel calculation and cover sign changes, presample dates, missing readings, an almost noiseless proxy, and more lags than likelihood dates. The [coefficient checks](../../../tests/factor-joint-parameters.R) exercise free, signed and fixed impacts, prior correlations across blocks, rejected proposals and frozen adaptation. The [interface tests](../../../tests/factor-joint-api.R) verify the combination of both updates, reconstruction of retained factors and reproducibility across sequential and parallel chains.

The [Geweke experiments](geweke.R) use the same 34,816 prior-predictive panels for each configuration. Each simulation starts at a draw from the joint model and runs four or twelve posterior sweeps with no adaptation. The paired difference should have mean zero. The tests include neighboring shocks, sign transitions, impact–shape relationships and reliability. We used a 5% Holm correction separately within each of five experiments, each sampler configuration and each deliberate-error control. The 695 statistics in each column include 631 from the earlier [audit](../audit/README.md).

| Experiment | Current | Joint shocks | Joint parameters | Both |
|---|---:|---:|---:|---:|
| Observed target, legacy | 0/54 | 0/54 | 0/54 | 0/54 |
| Proxy target, legacy | 0/104 | 0/104 | 0/104 | 0/104 |
| Restricted recursive and dense | 0/208 | 0/208 | 0/208 | 0/208 |
| Default recursive | 0/254 | 0/254 | 0/254 | 0/254 |
| Unrestricted dense orientation | 0/75 | 0/75 | 1/75 | 0/75 |
| Deliberate timing and reflection errors | 39/258 | 37/258 | 38/258 | 38/258 |

**One initial rejection.** With joint parameters alone, the statistic $\tanh^2(z_7)$ on the date when both proxies were missing changed by −0.02632 (Monte Carlo standard error 0.00626, Holm p = 0.0020). The [independent repeat](results/replicate.csv) used 32,768 fresh panels. The same change was 0.00135 (standard error 0.00220, unadjusted p = 0.538), and all 75 adjusted p-values were at least 0.744. The discrepancy did not persist. The [initial estimates](results/geweke.csv) remain available in full.

[Isolated control experiments](controls.R) apply eight transitions to 4,096 independent panels per case. The correct kernels yielded 0/5 and 0/6 rejections. Omitting the reverse and forward shock proposal correction yielded 3/5. Dropping the parameter block determinant term yielded 4/6. Only the decision in the validation script was changed. [Control estimates](results/controls.csv)

**Independent posterior calculation.** The [fixed-panel experiment](fixed.R) integrates out seven linear coefficients analytically, then uses 200,000 importance draws for the remaining uncertainty. It uses the asymmetric one-factor design from the earlier audit. With four chains of 400,000 sweeps each, 20,000 warmup and thinning by ten, the estimates were as follows.

| Method | Mean impact slope difference | Monte Carlo standard error | Largest absolute discrepancy in combined standard errors across ten means |
|---|---:|---:|---:|
| Direct integration | 0.8502 | 0.00064 | |
| Current | 0.8487 | 0.00245 | 1.25 |
| Joint shocks | 0.8466 | 0.00247 | 2.28 |
| Joint parameters | 0.8526 | 0.00252 | 2.30 |
| Both | 0.8510 | 0.00249 | 2.42 |

The largest R-hat across the [short and long comparisons](results/fixed_panel.csv) was below 1.001. The direct benchmark concerns one small fixed panel. It cannot establish mixing for larger panels.

## Reproduction

Install the checkout and run these scripts from the repository root. The example keeps results in a fresh directory. The first argument controls local parallelism on Unix-like systems.

```sh
out=$(mktemp -d)
study=validation/factor_fair/joint_sampler
Rscript --vanilla "$study/geweke.R" 2 "$out"
Rscript --vanilla "$study/replicate.R" 2 "$out"
Rscript --vanilla "$study/controls.R" 2 "$out"
Rscript --vanilla "$study/fixed.R" 2 "$out"
Rscript --vanilla "$study/verify.R" "$out"
```

The [benchmark instructions](benchmark.md) give the paired efficiency and recovery runs. After running those commands, use the same `work` and `dir` variables to check the saved diagnostics and reproduce the figure.

```sh
Rscript --vanilla "$dir/mixing.R" "$work/results"
Rscript --vanilla "$dir/plot.R" "$work/results"
```

All experiments are local. The two factor-only build recipes also include both new headers.
