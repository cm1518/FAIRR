# FAIRR

FAIRR estimates Gaussian approximations to impulse responses. Use `exofair()` when the shock series is observed and `varfair()` when a recursive VAR supplies the shock series and prior centers.

For an asymmetric response, let $Z_t^+ = \max(Z_t,0)$ and $Z_t^- = \min(Z_t,0)$. The two signed shock histories enter a single conditional mean with a common Gaussian disturbance.

$$
Y_t = \sum_{h=0}^H (Z_{t-h}^+\psi_h^+ + Z_{t-h}^-\psi_h^-) + \epsilon_t,
\qquad
\psi_h^s = \sum_{k=1}^K a_{sk}\exp\!\left(-\frac{(h-b_{sk})^2}{2c_{sk}^2}\right).
$$

The package supports one or two components per curve. The width $c$ here is the Gaussian standard deviation. To use the width in Barnichon and Matthes's Gaussian formula, divide their width by $\sqrt{2}$. The symmetric specification uses one curve for the full signed shock. [Barnichon and Matthes (2018), *Functional Approximation of Impulse Responses*](https://doi.org/10.1016/j.jmoneco.2018.04.013)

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

`factorfair()` fits a panel with an observed shock and latent common innovations. Each factor has sign-specific FAIR responses to all shocks. The anchor series set the factors' units and the order of the recursive impact restrictions. For a panel matrix `Y` with named columns and a date-aligned observed innovation `Z`, a two-factor fit is

```r
fit <- FAIRR::factorfair(Y, Z, r = 2, anchors = c("activity", "prices"),
                         H = 12, K = 1, asym = TRUE, seed = 123)
fit$irf$unit_response$mean["activity", "observed", "negative", "3"]
subset(fit$diagnostics$summary, group == "irf")
```

The default run is a starting point. The simulated two-factor panels required much longer chains, and mixing varied by response. The study documents the sampling settings, a reproducible fit, the sampler checks and the recovery results. [Factor-model study](validation/factor_fair/README.md) · [Research slides](validation/factor_fair/slides/factor_fair.pdf)
