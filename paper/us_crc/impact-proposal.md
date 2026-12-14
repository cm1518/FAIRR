# Why the proposal that moves every impact can fail

The dense sampler uses several different updates. The [proposal that perturbs every impact](../../src/factorfair.cpp#L557) uses eight independent innovations with standard deviation one in the U.S. exercise. The [joint impact and response proposal](../../src/factorparameters.h#L55) for one shock and one receiving factor uses Gaussian conditionals for its linear coefficients and adaptive proposals for centers and log widths. Both are present in the baseline. In a model with a different prior precision $Q$, the former uses $1/\sqrt{Q_{jj}}$ for each free coefficient it moves.

## Conditional calculation

Write $Y$ as a matrix with one row per likelihood date. Stack the two impact matrices side by side in $B=[\Psi_0^+\;\Psi_0^-]$. For a given state let $D$ contain the four corresponding contemporaneous regressors on those dates. If $x$ is the observed target and $u$ the remaining innovation, a row of $D$ is

$$
\left(x_t^+,\,u_t^+ - m,\,x_t^-,\,u_t^- + m\right),
\qquad m=1/\sqrt{2\pi},
\qquad z^+=\max(z,0),\quad z^-=\min(z,0).
$$

The two columns for the observed shock keep its economic zero. The latent shock uses the centered signed parts defined in the package. With $F$ the current factor path, let $E=Y-\mathbf 1\alpha'-F\Lambda'$ and $\Omega$ be the diagonal matrix of measurement error variances.

A simultaneous change $\Delta$ to the impacts changes $F$ by $D\Delta'$. Let $d=\operatorname{vec}(\Delta)$ in column order. The eight unrestricted impact priors in these runs are independent standard normals. The Gaussian part of the conditional posterior therefore gives a log-density difference

$$
q(d)=g'd-\tfrac12 d'P d,\qquad
g=\operatorname{vec}(\Lambda'\Omega^{-1}E'D-B),\qquad
P=I_8+(D'D)\otimes(\Lambda'\Omega^{-1}\Lambda).
$$

This follows by expanding the quadratic form of the new residual $E-D\Delta'\Lambda'$ and subtracting the change in $\lVert B\rVert_F^2/2$. It holds conditional on the entire history of both shocks, the lag coefficients, and the measurement parameters. Before imposing the support conditions, the conditional standard deviation of coefficient $j$ holding all seven other impacts fixed is $1/\sqrt{P_{jj}}$. This is a useful scale diagnostic. The eigenvalues and off-diagonal terms also matter for the joint move.

The actual proposal draws $d\sim N(0,I_8)$ in this specification. Write $S$ for the set satisfying the sign and common determinant restrictions. The acceptance probability averaged over this hypothetical proposal at the given state obeys

$$
\begin{aligned}
A &= \mathbb E_d\!\left[\mathbf 1_{\{B+\Delta\in S\}}\min(1,\exp(q(d)))\right] \\
&\le \min\left\{1,\;\mathbb E_d\exp(q(d)/2)\right\}\\
&=\min\left\{1,\;|I_8+P/2|^{-1/2}
  \exp\left(\frac{g'(I_8+P/2)^{-1}g}{8}\right)\right\}.
\end{aligned}
$$

The inequality uses $\min(1,e^q)\le e^{q/2}$. The last line follows by completing the square in the integral against the proposal density. Dropping the requirement that the candidate be admissible makes this an upper bound. It already accounts for proposing all eight coefficients at once.

## What the calculation measures

The [local replay](replay.R) reproduces the archived response parameters and selected loadings and evaluates [the bound](geometry.R) at each saved state. The code checks the quadratic expansion against the change computed directly from the residuals and prior. [Summary by shock](results/geometry.csv) · [Summary by chain](results/geometry_chains.csv)

| Observed shock | Median conditional SD | Median ratio of proposal SD to conditional SD | Largest bound on acceptance |
|---|---:|---:|---:|
| Monetary policy | 0.00577 | 173 | $1.83\times10^{-12}$ |
| Military spending news | 0.00466 | 215 | $8.38\times10^{-10}$ |
| Technology | 0.00402 | 249 | $5.07\times10^{-14}$ |
| Oil supply news | 0.00430 | 232 | $3.31\times10^{-13}$ |

Each row uses four chains and 1,200 states per chain. Across all 153,600 coefficient values, the median ratio is 216. At every one of the 19,200 states, the probability of accepting the eight-dimensional proposal is bounded above by one in a billion. The [elliptical update](../us_mixing/methods.md) uses the entire conditional precision $P$ at the current state.

The states are observed at the end of a sweep. The sampler attempts the broad proposal earlier in the sweep on a random subset of iterations. The calculation asks what would happen if the move were offered at a saved state. Actual attempts and acceptances on CRC are recorded separately in [the chain diagnostics](results/chains.csv). Even a very low bound describes only the particular all-impact move. It gives no bound on posterior mode probabilities, on the convergence time of the full algorithm or on the acceptance probability of a differently scaled proposal.

## What the other moves can do

* A single-entry change on one branch leaves some mixed-column matrices unchanged. It cannot reverse the common determinant sign. The sampler can change the sign by updating both branches together. The [joint response update](../../src/factorparameters.h) does this for one receiving factor and shock. Its [proposal counts](results/proposals.csv) separate rejections due to a wrong slope sign, incompatible determinant signs and the Metropolis step.
* The exact [background reflection](../../src/factorfair.cpp#L598) would reverse the signed impact slopes of the second shock and exchange its branches. It violates the positive inflation-slope restriction in the U.S. fits. The code exits before counting an admissible proposal.
* Scaling the magnitude of one latent half-shock changes its column by a positive factor. It preserves the determinant sign. Single-site changes to latent innovations can change their individual signs without changing the common impact orientation.

Shrinking the broad proposal can make small moves easier. That alone need not connect the distinct fitted histories. A useful diagnostic for a new sampler would compare how often it traverses the regions, how long it stays there and whether *independent* runs agree on the economically relevant responses. Allowing the dynamics of the second shock and its history to move with the response parameters matters because the observed first shock leaves little freedom to offset a large change through its history.
