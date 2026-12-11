# Does the factor sampler preserve the posterior?

**11 December 2026.** I repeated the three archived Geweke experiments on a clean build of FAIRR 1.0.1.9003 at `d14ae1c`. All three reproduced the saved moment tables. I then repeated them after the numerical corrections described below and added two experiments. Across 34,816 simulated panels, **none of 631 moment tests rejected** at 5% after Holm adjustment within each experiment. Deliberately introducing errors led to 39 rejections in 244 tests.

## What the test measures

Draw parameters and shocks from the prior, then simulate the panel and any proxy readings. Given these data, the original draw is already a draw from the posterior. Run the compiled sampler from that state, keeping the data fixed. A correct transition preserves the joint distribution. For each statistic, the [Geweke test](../geweke.R) compares the average change with its Monte Carlo standard error across independent panels. A sign or timing error can change how the simulated state relates to the data even when its marginal mean looks right.

| Experiment after correction | Panels | Sweeps per panel | Rejections | Deliberate error and rejections |
|---|---:|---:|---:|---|
| [Legacy, observed shock](../results/geweke.csv) | 2,048 | 4 | 0/54 | Delayed shock, 5/54 |
| [Legacy, one or two proxies](../../proxy_fair/results/factor_geweke.csv) | 4,096 | 4 | 0/104 | Shifted readings, 16/104 |
| [Free impacts, recursive and dense with restrictions](results/impact_geweke.csv) | 8,192 | 4 | 0/208 | Reversed shock dates, 9/25 |
| [Default recursive, all target impacts estimated](results/geweke_extended.csv) | 16,384 | 12 | 0/204 | |
| [Dense, either determinant orientation](results/geweke_extended.csv) | 4,096 | 12 | 0/61 | Forced reflection, 9/61 |

The panel counts exclude the deliberately incorrect runs. Each control uses fresh panels and a separate Holm adjustment. The two legacy tables still match the archives exactly. In the restricted free-impact experiment the largest change in any mean difference was less than 0.000007 of its Monte Carlo standard error.

The [additional experiments](geweke_extended.R) use five series, 20 likelihood dates and four lags. The recursive runs cross shared or sign-specific responses with observed or proxied targets. Both proxy reliabilities are estimated, the loadings have opposite signs, and both readings are missing on one date. The dense run uses one asymmetric factor and a correlated impact prior with nonzero means. In 863 of 4,096 panels, the final orientation differed from the initial orientation. The control reflects a background shock and its response coefficients without accounting for the change in prior density. That preserves the fitted panel while changing the posterior. Independent convolution reproduced the compiled factors to within $4\times10^{-14}$ across the new runs.

## A separate check on one fixed dataset

For a one-factor asymmetric model with one lag and four likelihood dates, [the benchmark](fixed_panel.R) integrates out the intercept, two target impacts and four lag amplitudes analytically. It samples the remaining unknowns from their priors and weights 200,000 draws by the marginal Gaussian likelihood. The effective importance sample was about 140,260. This calculation uses neither the compiled transition nor its initial state.

| Posterior mean | Direct integration | 100,000 sweeps per chain | 400,000 sweeps per chain |
|---|---:|---:|---:|
| Positive target slope | 0.6819 | 0.6902 | 0.6828 |
| Negative target slope | −0.1683 | −0.1671 | −0.1660 |
| Difference in slopes | 0.8502 | 0.8573 | 0.8487 |

Each fit uses four fresh chains, 20,000 warmup sweeps and thinning by ten. The largest discrepancy across [ten posterior means](results/fixed_panel.csv) was 2.55 combined Monte Carlo standard errors in the shorter run and 1.25 in the longer run. The largest split R-hat was below 1.001 in both. A negative unit shock multiplies the reported negative slope by −1.

## What the code review found

* **Fixed-path proposals.** With a target that is zero until the last date, changing its impact can change only the final background shock. Reconstructing the entire shock history from rounded factors amplified roundoff for some lag coefficients. In a [160-date regression](../../../tests/factor-impact.R), this caused the sampler to reject all 100 such proposals in each mode. The [C++ sampler](../../../src/factorfair.cpp) now solves for changes around the current innovations, recomputing levels when the sign branch changes. The same run accepted 97 proposals in recursive mode and 94 in dense mode. The model, priors and Jacobian are unchanged.
* **Proxy intervals.** Changing both proxy units by a factor of $10^{40}$ could cause the two-reading Fieller calculation to fail after estimation. A factor of $10^{-50}$ could turn a disjoint confidence set into the entire real line. The [diagnostic](../../../R/fair-proxy-moment.R) now uses bounded units internally, restores the requested units and evaluates the upper normal tail directly. The [regression](../../../tests/proxy-measurement.R) checks both rescalings. This diagnostic does not enter posterior sampling.
* **Shock updates.** The [independent check](conditional_sites.R) reconstructs the two conditional Gaussian kernels using residuals at zero and unit shocks. It covers 1,188 date and shock combinations in 36 designs, including presample dates, missing readings and one to three factors. The largest absolute error in the probability of a positive shock was $9.1\times10^{-14}$. The [symmetric likelihood and smoother](../../../tests/factorfair.R) also agreed with the independent Kalman calculations to within $2\times10^{-15}$.

These results support the tested posterior updates. They cannot establish convergence for a particular large panel. Holding factors fixed can still produce large changes in innovations when the inverse filter is ill-conditioned. The standalone inverse and `impact = "legacy"` retain the historical level calculation for reproducibility. A full four-chain legacy refit reproduced the archived impulse response summaries to a tolerance of $10^{-12}$. Inspect interweaving acceptance, R-hat and effective sample sizes for the responses of interest in each fit.

## Reproduce from the repository root

With the checkout installed, run the following on a Unix-like system. The output directory keeps the archived results intact. The package check on arm64 macOS with R 4.5.1 passed all eight test scripts. It reported one Apple clang warning for an unsupported diagnostic group in R's installed `R_ext/Boolean.h`.

```sh
out=$(mktemp -d)
Rscript --vanilla validation/factor_fair/geweke.R 4 "$out"
Rscript --vanilla validation/proxy_fair/geweke_factor.R 4 "$out"
Rscript --vanilla validation/factor_fair/impact_geweke.R 4 "$out"
Rscript --vanilla validation/factor_fair/audit/geweke_extended.R 4 "$out"
Rscript --vanilla validation/factor_fair/audit/conditional_sites.R
Rscript --vanilla validation/factor_fair/audit/fixed_panel.R 4 "$out"
Rscript --vanilla tests/factor-impact.R
Rscript --vanilla tests/proxy-measurement.R
```
