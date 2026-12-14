# FAIRR

FAIRR estimates Gaussian approximations to impulse responses. Use `exofair()` for one outcome or `factorfair()` for a panel driven by common factors. Both estimators accept an observed shock or noisy measurements of a latent shock. Use `varfair()` when a recursive VAR supplies the shock series and prior centers.

For an asymmetric response, let $Z_t^+ = \max(Z_t,0)$ and $Z_t^- = \min(Z_t,0)$. The two signed shock histories enter a single conditional mean with a common Gaussian disturbance.

$$
Y_t = \sum_{h=0}^H (Z_{t-h}^+\psi_h^+ + Z_{t-h}^-\psi_h^-) + \epsilon_t,
\qquad
\psi_h^s = \sum_{k=1}^K a_{sk}\exp\!\left(-\frac{(h-b_{sk})^2}{2c_{sk}^2}\right).
$$

The scalar estimators support one or two components per curve. The factor estimator uses one component. The width $c$ here is the Gaussian standard deviation. To use the width in Barnichon and Matthes's Gaussian formula, divide their width by $\sqrt{2}$. The symmetric specification uses one curve for the full signed shock. [Barnichon and Matthes (2018), *Functional Approximation of Impulse Responses*](https://doi.org/10.1016/j.jmoneco.2018.04.013)

## Installation and estimation

Install the package from this checkout with R, its declared dependencies, and a C++17 compiler for RStan.

```sh
R CMD INSTALL --preclean .
```

```r
fit <- FAIRR::exofair(Y, Z, H = 12, K = 1, asym = TRUE)
fit$fair$positive$unit_response
fit$fair$negative$unit_response
fit$fair$asymmetry$peak
```

The sign-specific `psi` summaries use slopes per signed shock unit. A −1 shock therefore has response $-\psi_h^-$, available directly in `negative$unit_response`. Under symmetry the two signed slopes coincide. The one-component peak contrast summarizes the paired posterior draws of $a_+-a_-$. The two-stage FAIR intervals in `varfair()` condition on the fitted VAR shocks and prior centers.

The corrected estimator and its Monte Carlo results are documented in the [validation report](validation/corrected/README.md). The earlier estimator is documented in the [baseline audit](validation/README.md).

## A panel with latent factors

**Choose `shock_structure = "square"` for as many structural shocks as factors.** With two factors, the observed or instrumented shock is the first of two structural innovations. The second is latent. The panel can have hundreds of series. The anchor rows of the loading matrix fix the factor units. Each shock has separate impact slopes and a FAIR lag curve beginning at horizon one.

The following example uses the recursive ordering of the activity and price anchors. Shock 2 cannot move activity on impact. The target can move both factors.

```r
fit <- FAIRR::factorfair(Y, Z, r = 2, anchors = c("activity", "prices"),
                         H = 12, K = 1, asym = TRUE, seed = 123,
                         shock_structure = "square",
                         parameter_update = "joint", shock_update = "current")
fit$irf$unit_response$mean["activity", "observed", "negative", "3"]
subset(fit$diagnostics$summary, group == "irf")
```

For two imperfect measurements of shock 1, replace `Z` with `FAIRR::fair_proxy(cbind(m1, m2), reliability_prior = c(1, 1), center = 0, scale = 1)` when the proxies are in standardized units. See the [square model and sampler derivations](validation/factor_fair/square/METHODS.md), [posterior checks](validation/factor_fair/square/README.md) and [two-shock CRC comparison](validation/square_crc/README.md).

### Reproducing the additional-target specification

The default `shock_structure = "additional"` keeps earlier calls reproducible. With two factors, this model has **three** shocks. To let both background shocks move activity and prices on impact while imposing a one-quarter delay on the target’s activity response, use `fair_impact()`. The target can still move prices on impact and activity at later horizons.

```r
timing <- FAIRR::fair_impact("dense",
  fixed = c("factor1:target:positive" = 0, "factor1:target:negative" = 0),
  sign = c("factor1:latent1:positive" = 1, "factor1:latent1:negative" = 1))
fit <- FAIRR::factorfair(Y, Z, r = 2, anchors = c("activity", "prices"),
                         H = 8, impact = timing)
fit$impact$factor$mean       # signed slopes on the anchored factors
fit$impact$measured$mean     # loadings times impacts in each posterior draw
fit$diagnostics$impact       # proposal and numerical diagnostics by chain
```

The impact prior accepts exact values, sign restrictions and a named joint Gaussian covariance on the free entries. Dense asymmetric draws require a common nonzero determinant sign across all combinations of background columns. This recovers a unique background shock vector conditional on the factors, target, presample shocks and parameters. The analyst supplies the economic labels. With noisy readings, the target sign has a posterior probability at each date. The factor sampler runs in C++ through Rcpp. The scalar estimators use Stan. [Identification and sampler slides](validation/factor_fair/slides/identification/factor_identification.pdf) · [Impact prior reference](man/fair_impact.Rd)

### Which factor sampler should I run?

[Monetary policy slides](paper/slides/monetary/monetary.pdf) · [Monetary estimates and replication](paper/slides/monetary/README.md)

For a square model, start with the baseline in the first example as a reference. In the [completed two-shock Monte Carlo](paper/data/crc/tables/RESULTS.md), 20 of 48 baseline fits passed every monitored contrast. The corresponding counts were 20 with joint response columns (`column_update = TRUE`), 19 with joint changes to responses and histories (`transport_update = TRUE`) and 18 with both. All four configurations passed the [small-panel posterior simulation checks](validation/factor_fair/square/README.md).

**For dense impacts**, `impact_update = "elliptical"` replaces the broad random walk with a joint update using the conditional covariance of all free impact coefficients. With `parameter_update = "coupled"`, the changes in impacts and lag amplitudes shrink with the step in FAIR shapes. A decreasing vector of `inverse_temperatures` beginning at one enables parallel tempering. Only the cold replica supplies posterior draws. All three changes are optional. See the [U.S. comparison and example](paper/us_mixing/README.md), [sampling derivations](paper/us_mixing/methods.md) and [effect of longer chains](paper/us_crc/README.md).

**For the two-factor U.S. monetary fit**, use the [tempered specification](paper/us_mixing/README.md#using-the-package) with both local changes and the calibrated 96 temperatures. It passed all 14 diagnostics with four independent chains. Adding shock windows and transport also passed and used 229 allocated core hours versus 167. For fiscal news, technology and oil supply news, [the chains still disagree](paper/us_mixing/README.md#where-do-the-other-chains-disagree) on both GDP and unemployment. I would withhold those joint posterior estimates. Extending the baseline to 24 million sweeps per chain left all eight one-year gaps across the four U.S. shocks below the convergence standard.

**For the earlier additional-target model with an observed shock, start with `parameter_update = "joint"` and `shock_update = "current"`.** This proposes free impacts and lag curves together and draws shocks one at a time. Both options default to `"current"`. To try joint shock draws, set `shock_update = "joint"`. This draws the whole Gaussian history under symmetry and adds proposals that can change several shock signs under asymmetry.

In [68 local Monte Carlo fits](validation/factor_fair/joint_sampler/README.md#choosing-an-update), joint parameters alone raised the median bulk effective sample size (ESS) of the lag-three response from 359 to 840 across three small symmetric panels with an observed shock. In one longer asymmetric example, bulk ESS per second rose by 14%.

With weak instruments or a large panel, check convergence for each response you plan to report. **None of the 16 simulated FRED-QD-sized fits** passed the lag-three checks at 16,000 sweeps per chain. [Results by sampler and panel size](validation/factor_fair/joint_sampler/benchmark.md)

### Related Monte Carlo studies

A matched one-factor experiment isolates the change in the target impact, with a true zero response on impact and a peak three quarters later. [Recovery estimates, mixing and Monte Carlo errors](validation/factor_fair/impact_recovery/README.md)

The current large-panel comparison fits the legacy, free recursive, and free dense models to the same simulated 245 indicators over 271 quarters. The earlier studies used `impact = "legacy"`, which evaluates the target’s lag curve at zero. Those simulations required long chains and mixing varied by response. [Free-impact CRC comparison](validation/impact_crc/README.md) · [Earlier large-panel CRC study](validation/large_panel_crc/README.md) · [Earlier factor results and slides](validation/factor_fair/README.md)

## A shock measured with error

Supply one or two date-aligned measurements in `fair_proxy()` when the shock sign and magnitude must be inferred. Reliability is the share of a proxy's variance attributable to the target shock. It can be calibrated or estimated with a Beta prior. A +1 intervention is one standard deviation of the underlying shock. Positive and negative proxy readings can each arise from either sign of the shock.

```r
p <- FAIRR::fair_proxy(cbind(narrative, surprise), reliability_prior = c(1, 1))
scalar <- FAIRR::exofair(y, p, H = 5, asym = TRUE)
panel  <- FAIRR::factorfair(Y, p, r = 2, anchors = c("activity", "prices"), H = 5)
head(scalar$proxy$shock)
panel$irf$unit_response$mean["activity", "target", "negative", "2"]
```

Missing readings are allowed. The joint estimator assumes that the proxies' measurement errors are independent of one another and of the structural shocks. The research materials compare calibrated and estimated reliability, historical shock signs, and asymmetric responses in both estimators. [Proxy study and reproducible examples](validation/proxy_fair/README.md) · [Research slides](validation/proxy_fair/slides/proxy_fair.pdf)
