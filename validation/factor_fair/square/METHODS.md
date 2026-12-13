# Square factor FAIR

Each structural innovation has one column of responses. With two factors, shock 1 is the observed or instrumented target and shock 2 is unmeasured. Both affect the same two factors. The 245 individual measurement errors in the [wide-panel experiment](../../square_crc/README.md) are idiosyncratic.

## Estimation in R

Run the example from the repository root with this version of FAIRR installed. It uses a small panel to illustrate the interface. Choose longer runs for inference and inspect each contrast across chains.

```r
source("validation/square_crc/design.R")
d <- square_data("dense", 1, "pilot", p = 12, T = 100)
proxy <- FAIRR::fair_proxy(d$m, reliability_prior = c(1, 1), center = 0, scale = 1)
fit <- FAIRR::factorfair(
  d$Y, proxy, r = 2, anchors = 1:2, H = 8, asym = TRUE,
  shock_structure = "square", impact = square_impact("dense"),
  parameter_update = "joint", shock_update = "current",
  column_update = TRUE, transport_update = TRUE,
  chains = 4, cores = 2, iter = 4000, warmup = 2000, thin = 5, seed = 173
)
fit$data$shocks
fit$irf$asymmetry$mean["series001", "latent1", "0"]
fit$diagnostics$column_blocks$chain1$accepted
fit$diagnostics$transport_blocks$chain1$sign_accepted
```

Replace `proxy` by `d$shocks[,1]` for the observed case. The first shock is then labeled `observed`. The first column in the impact prior always uses `target`. With two factors, `latent1` denotes structural shock 2. The array `fit$impact$factor$mean` includes both columns. The background path appears in `fit$innovations` and the inferred target in `fit$proxy$shock`. Exact observations stay fixed.

## Measurement and propagation

Let $f_t$ have $r$ components. Set the anchor rows of the loading matrix $L$ to the identity. The measurement errors are independent across dates and series with diagonal covariance $D$. Write

$$
Y_t=\alpha+L f_t+e_t,\qquad
f_t=\sum_{h=0}^{H}\left[B_h^+(\varepsilon_{t-h}^+-c)
                  +B_h^-(\varepsilon_{t-h}^-+c)\right].
$$

The simulated innovations are independent standard normals. Positive and negative parts are $\max(\varepsilon,0)$ and $\min(\varepsilon,0)$ componentwise. The first entry of $c$ is zero and each remaining entry is $1/\sqrt{2\pi}$. This keeps the established intercept convention for both target inputs. The symmetric model has $B_h^+=B_h^-$ and uses raw innovations directly. Each impact slope is free subject to restrictions. At $h\ge1$ each slope is $a\exp[-(h-b)^2/(2w^2)]$ with its own amplitude, center and positive width.

In the proxy specification, the first innovation also enters one or two independent Gaussian measurement equations. A reading with direction $d_j$, scale $\omega_j$ and reliability $\rho_j$ has conditional mean $\mu_j+d_j\omega_j\sqrt{\rho_j}\varepsilon_{1t}$ and variance $\omega_j^2(1-\rho_j)$. Missing readings contribute no likelihood. These measurements provide information about the existing first shock.

## What can the factors identify?

**Rank argument.** Fix all parameters and presample shocks. Suppose there are $q$ unknown structural innovations per date and consider $n$ likelihood dates. On the interior of a fixed sign history the full lag convolution is affine, $f=c_0+Gx$, with $G$ of dimension $rn\times qn$. When $q>r$, the null space has dimension at least $(q-r)n$. For each nonzero null vector, sufficiently small perturbations along it leave every sign and the complete factor path unchanged. Every measurement loading maps those identical paths to the same conditional panel mean. Thus factors alone cannot uniquely recover all the unrestricted shocks. Exact target observations can remove one unknown per date. Nondegenerate Gaussian readings weight the remaining possibilities continuously. The rank argument concerns realized shock histories and does not characterize identification of the response parameters from the joint law.

**Square inversion.** Given the true factors, past shocks and coefficients, subtract lag contributions and move impact centering constants to the left. The resulting vector satisfies $v=B_0^+x-B_0^-y$, where $x=\max(\varepsilon,0)$ and $y=\max(-\varepsilon,0)$. A recursive system with positive diagonal slopes determines each shock successively by its residual sign and the corresponding slope. For a single switching column, see [Barnichon and Matthes, online appendix, Section 4](https://cm1518.github.io/files/FAIR_OnlineAppendix.pdf#page=7).

For the dense case assume $B_0^-$ is invertible. Then $y=Ax-(B_0^-)^{-1}v$ with $A=(B_0^-)^{-1}B_0^+$, $x,y\ge0$ and $x_j y_j=0$. [Murty's complementarity theorem](https://www.sciencedirect.com/science/article/pii/0024379572900195) gives a unique solution for every right-hand side exactly when all principal minors of $A$ are positive. Switching the columns indexed by $I$ in $B_0^-$ to their positive counterparts multiplies its determinant by $\det A_{II}$. Consequently every mixed impact matrix must be nonsingular with common determinant sign. Induction gives the finite-sample shock history conditional on the initial shocks. With two asymmetric shocks the sampler checks all four combinations, including the two mixed cases. This condition does not by itself establish economic labeling, parameter point identification, or stability with an unknown remote past.

The older `"additional"` specification applies this argument to its background block conditional on the target history. The square sampler applies it to the entire structural matrix. The rectangular block remaining after conditioning on shock 1 has no two-sided inverse. Consequently all four square variants omit the old fixed-factor inversion moves while retaining admissible background rescaling.

## The two optional Metropolis proposals

Both moves run after the single-response updates and before dense reflection and rescaling. They share the [C++ implementation](../../../src/factorblocks.h). The original conditional coefficient and shape updates still run. Both proposals preserve fixed entries, signed slopes and admissibility of all mixed determinants. The regularized proposal covariance and scale adapt only during warmup.

### A. One full response column at fixed histories

Once per shock and sweep, make a symmetric random walk in the vector of prior-standardized centers and log widths across all factors and branches. Write $W=L'D^{-1}L$ and $E=(Y-\mathbf{1}\alpha'-FL')D^{-1}L$ with dates in rows. Let $U$ be the change in $F$ due to the shape proposal at the current linear coefficients. For each amplitude or free impact $k$, let $x_k$ be its proposed regressor and $i_k$ its receiving factor. The conditional Gaussian for coefficient increments uses

$$
A_{kl}=P_{kl}+W_{i_k i_l} x_k'x_l,\qquad
h_k=x_k'(E-UW)_{:,i_k}-g_k.
$$

Here $P$ is the appropriate block of the full prior precision and $g$ is the corresponding gradient of the negative log prior at the current coefficients, including correlations with other columns. Draw the increments once from $N(A^{-1}h,A^{-1})$. The log acceptance ratio is the change in $\tfrac12 h'A^{-1}h-\tfrac12\log|A|$ plus $\langle U,E-UW/2\rangle$ and the log shape-prior change. Use $U=0$ for the current shape. Reject the whole proposal if the draw violates support. Repeating the draw until feasible would change its density.

### B. One response column and all latent histories

On sweeps 1, 6, 11 and so on, choose a column uniformly. Make a symmetric proposal in its free impact slopes, amplitudes, standardized centers and log widths. Stack the latent innovations $x$ by date, including the $H$ initial dates and the target only when proxied. In the asymmetric model draw auxiliary signs independently with probability $\operatorname{logit}^{-1}(x_i/0.03)$ of a positive branch. Hold this auxiliary map $s$ fixed in both directions. The auxiliary signs guide the proposal and may differ from the actual signs.

At each parameter endpoint use the signed linear maps, centering offsets, observed target contribution and proxy information to construct the banded Gaussian precision $Q_\theta=C_\theta C_\theta'$ and information vector $b_\theta$. With $v_\theta=C_\theta^{-1}b_\theta$, set

$$
z=C_\theta' x-v_\theta,\qquad x'=C_{\theta'}^{-T}(z+v_{\theta'}).
$$

Exchanging the two endpoints recovers $x$. The derivative in the history coordinates has determinant $|C_\theta|/|C_{\theta'}|$. At the candidate, recompute the actual factor convolution using the realized shock signs. The log acceptance ratio is

$$
\Delta\log\pi(\theta,x\mid Y,\text{readings})
+\log|C_\theta|-\log|C_{\theta'}|
+\log p(s\mid x')-\log p(s\mid x).
$$

The posterior includes the measurement and proxy likelihoods and all changing priors in the proposal coordinates. This is a reversible change of variables on an augmented state. It permits true sign crossings. Under symmetry there are no auxiliary signs and the transport uses the exact Gaussian conditional. The factor path may change, so the Jacobian from fixed-factor inversion does not enter this ratio.

The [deterministic checks](../../../tests/factor-blocks.R) reconstruct the proposal laws independently in R. The [posterior validation](README.md) tests invariance and compares posterior means to independent integration. The [CRC comparison](../../square_crc/README.md) measures finite-sample recovery and mixing.
