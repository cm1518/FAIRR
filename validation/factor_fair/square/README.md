# Posterior checks for square factor FAIR

All tests here use two factors and exactly two structural shocks. The target is the first shock. The second shock is latent. The baseline uses single-shock draws and joint impact and lag proposals for each receiving factor. The other three samplers add the full column update, transport of the shock histories with a response column, or both.

**None of the 2,516 [Geweke tests](results/geweke.csv) rejected at the adjusted 5% level.** The largest absolute difference between the final factor paths and an independent R reconstruction was $1.51\times 10^{-14}$.

| Sampler | Correct model rejections | Deliberate timing error rejections |
|---|---:|---:|
| Baseline | 0/629 | 18/158 |
| Joint columns | 0/629 | 19/158 |
| Transport | 0/629 | 18/158 |
| Both | 0/629 | 21/158 |

## Prior-predictive check

[The Geweke test](geweke.R) starts each chain from an independent draw of parameters, innovations and simulated observations from the joint model. Conditional on the observations, six sweeps with no adaptation must preserve this distribution. Matching the starting draws and observations across the four variants makes the comparisons reproducible.

Each variant uses 34,816 independent panels. Eight specifications each use 4,096 panels, crossing symmetric and asymmetric responses, recursive and dense impacts, and observed and instrumented targets. Another 2,048 asymmetric panels allow either determinant orientation. All designs have two lag periods, ten likelihood dates and four measured series. The proxy designs use two readings with opposite loading signs, intermittent missing values, and unknown reliabilities with prior mean 0.25. Rejection sampling imposes the impact restrictions on a correlated Gaussian prior.

The test compares paired changes in moments of impact contrasts, parameter and shock interactions, signs, lag shapes, measurement errors and proxy parameters. An independent R convolution checks every final factor path. The 5% Holm correction spans all four variants and all valid specifications together. Two deliberate timing errors each use 512 further panels per variant, scored against the true dates. Their tests form a separate family.

[Isolated checks](controls.R) also apply each new proposal eight times to 4,096 independent symmetric panels, using the C++ proposal and the acceptance decision in R. A separate run for each proposal deliberately drops its determinant term. The column proposal needs the Gaussian integration determinant. Transport needs the Jacobian of the change in the shock history. The correct runs share one Holm correction and the broken runs share another.

The [isolated tests](results/controls.csv) flagged 0/12 moments with the correct updates, 3/6 after omitting the column determinant and 6/6 after omitting the transport Jacobian.

## Independent posterior calculation

[The fixed-panel test](fixed.R) uses four likelihood dates, one lag, two anchors and an observed target. Both sign branches have positive own slopes, a negative price slope for shock 1 and a positive activity slope for shock 2. The restrictions ensure that every mixed impact matrix has a positive determinant.

Conditional on the latent shocks, impacts, variances and curve shapes, each factor's measurement equation is a Gaussian regression with one intercept and four lag amplitudes. Integrating these ten coefficients analytically gives the marginal likelihood used to weight 200,000 independent draws of the remaining parameters and shocks from their priors. The benchmark compares thirteen posterior means, including all four impact contrasts, against four chains of 160,000 sweeps per variant with 20,000 warmup sweeps and thinning by ten. The reported standardized discrepancies account for both importance sampling uncertainty and MCMC uncertainty.

The importance weights gave 36,920 effective draws. Across the [52 comparisons](results/fixed.csv), the largest R-hat was 1.000103. The table reports the activity response contrasts for the two shocks and the maximum absolute difference from integration across all thirteen means, in combined standard errors.

| Method | Activity impact asymmetry, shock 1 | Activity impact asymmetry, shock 2 | Maximum standardized difference |
|---|---:|---:|---:|
| Integration | 0.1764 | 0.0071 | — |
| Baseline | 0.1841 | 0.0018 | 1.65 |
| Joint columns | 0.1821 | 0.0060 | 2.05 |
| Transport | 0.1792 | 0.0056 | 1.78 |
| Both | 0.1883 | 0.0006 | 2.30 |

These checks test posterior invariance and recovery on a small fixed panel. Large-panel convergence requires the separate [CRC study](../../square_crc/README.md).

## Reproduction

Run from the repository root after installing the updated package. The first three commands take the number of local workers and an optional output directory. The Geweke script also accepts a third argument giving a seed offset for an independent repeat. The verifier accepts an optional results directory and recomputes tests from saved summaries.

```sh
Rscript --vanilla validation/factor_fair/square/geweke.R 4
Rscript --vanilla validation/factor_fair/square/controls.R 4
Rscript --vanilla validation/factor_fair/square/fixed.R 4
Rscript --vanilla validation/factor_fair/square/verify.R
```
