# Sampling the factor FAIR posterior

How can two chains produce opposite signs for the output asymmetry and each look stable? With 209 series the conditional distribution of the impact coefficients can be quite concentrated for a given history of the second shock. A chain can explore that conditional distribution while spending millions of sweeps near a single history. I change the way the sampler moves the coefficients and the shock history. I keep the model, data, priors and identifying restrictions fixed.

The U.S. exercise conditions on the observed first shock. The second is latent. Real GDP growth and the change in inflation anchor the two factors. Both slopes of the second shock on the inflation factor must be positive on impact. Each of the four matrices obtained by choosing one column per shock from $\Psi_0^+$ or $\Psi_0^-$ must have a nonzero determinant. The four determinants must have the same sign within a draw. Either sign is admissible. These restrictions concern impact only. Each lagged response has its own Gaussian curve.

## A joint update of the two impact matrices

A standard deviation of one has an economic meaning in the prior. Its usefulness as a step size depends on how much information the panel contains. In the [baseline replay](../us_crc/impact-proposal.md), the median Gaussian conditional standard deviation of a single impact, holding the other seven fixed, was 0.0058 for monetary policy. Choosing a single smaller step still ignores the correlation across coefficients.

Let $D$ contain the signed contemporaneous regressors for the observed and latent shocks. The second shock enters through its centered positive and negative parts. Stack the two impact matrices side by side and collect their free entries in column order in $b$. Denote the set of free indices by $I$, their prior mean by $m$ and their prior precision by $Q$. Write $E$ for the current panel residuals, with one row per date, and let $W=\Lambda'\Omega^{-1}\Lambda$. At inverse temperature $\beta$, the log density of an increment $d$ on the admissible set changes by

$$
g'd-\tfrac12 d'Pd,\qquad
P=Q+\beta[(D'D)\otimes W]_{I,I},\qquad
g=\beta[\operatorname{vec}(\Lambda'\Omega^{-1} E'D)]_I-Q(b-m).
$$

To see this, put $d$ back into the two matrices, filling fixed entries with zero, and call the result $\Delta$. The new residual is $E-D\Delta'\Lambda'$. Expanding its weighted sum of squares gives the likelihood terms above. The Gaussian prior supplies the remaining terms. No inversion of the moving average enters this calculation.

Thus the conditional law is Gaussian with mean $\mu=b+P^{-1}g$ and precision $P$, restricted to the admissible impacts. The [C++ update](../../src/factorellipse.h) draws $\nu$ from $N(0,P^{-1})$ using a Cholesky solve and considers

$$
b(\theta)=\mu+(b-\mu)\cos\theta+\nu\sin\theta.
$$

The unrestricted joint law of $b-\mu$ and $\nu$ is invariant to rotation. All that remains in the slice likelihood is the indicator that $b(\theta)$ satisfies the restrictions. The sampler starts with a full turn, draws a trial angle, and shrinks the bracket toward the current point on any failure. This is the [elliptical slice sampler of Murray, Adams and MacKay (2010)](https://proceedings.mlr.press/v9/murray10a.html). The update can propose either determinant orientation. The fraction of completed updates measures neither the distance traveled nor the probability of changing orientation. The number of tested angles records the cost of the restrictions.

## Joint moves of the FAIR curves and the impact coefficients

The [response update](../../src/factorparameters.h) changes the responses of one factor to one shock on both branches. Write $s$ for the standardized centers and log widths, and $v$ for the lag amplitudes and free impact slopes in this block. Conditional on $s$, the unrestricted Gaussian law of $v$ has mean $\mu_s$ and precision $R_s'R_s$, with $R_s$ upper triangular. Let $M(s)$ be the unrestricted integral of the joint density over $v$, including the prior on $s$.

The baseline proposes a new shape $s'$ by a symmetric random walk and draws $v'$ independently from the unrestricted conditional at $s'$. As the shape step tends to zero, this independent draw can still violate a sign restriction almost every time. Further shrinking the shape step then has little effect on acceptance.

In the coupled update, define $z=R_s(v-\mu_s)$. With probability 0.9 set $\rho=\exp(-a^2/2)$, where $a$ is the current shape proposal multiplier. Otherwise set $\rho=0$. Independently draw $\eta\sim N(0,I)$ and use

$$
z'=\rho z+\sqrt{1-\rho^2}\,\eta,\qquad
v'=\mu_{s'}+R_{s'}^{-1}z'.
$$

For a fixed $\rho$, the joint standard normal law of $(z,z')$ is exchangeable. Hence the forward and reverse Gaussian transition densities cancel against the standard normal densities at the endpoints. The change of coordinates contributes $|R_s|$ or $|R_{s'}|$ in both the target and proposal densities, so these terms also cancel. The symmetric shape walk and state-independent mixture give the acceptance probability

$$
\mathbf{1}\{v'\text{ admissible}\}\min\{1,M(s')/M(s)\}.
$$

The algorithm draws a single candidate. Redrawing until feasible would change the proposal law. Adaptation uses the realized block outcomes during warmup and then stops. The independent component retains a chance of a large move even when the local scale is small.

## Moving between histories

The [temperature ladder](../../src/factortempering.h) links the posterior to a distribution that puts less weight on the panel. With $\vartheta$ denoting all parameters and shocks, the target at each temperature is

$$
\pi_\beta(\vartheta)\propto p(\vartheta\mid Z)
\,p(Y\mid\vartheta,Z)^\beta,\qquad 1=\beta_1>\cdots>\beta_K\ge0.
$$

The observed history $Z$ is fixed. In a proxy fit the first term instead contains the prior and the proxy measurement likelihood. A replica at zero retains the proxy information. The U.S. application has an observed first shock and uses the prior at zero.

All likelihood scores and precisions in the factor and shock updates receive the factor $\beta$. The measurement regressions use precision $\beta/\sigma_i^2$ per observation. With $n$ likelihood dates and residual sum of squares $S_i$, the conditional variance law is inverse gamma with shape $3+\beta n/2$ and scale $2+\beta S_i/2$. The priors, support checks and change-of-variable terms are unchanged.

Write $\ell_i$ for the ordinary panel log likelihood at state $i$, including the terms in the log variances. Exchanging neighboring states $i$ and $j$ changes the log product density by

$$
(\beta_i-\beta_j)(\ell_j-\ell_i).
$$

The chain accepts with probability one when the change is nonnegative and with its exponential otherwise. The sampler alternates disjoint even and odd pairs as in [Syed et al.](https://arxiv.org/abs/1905.02939). Each sweep at a fixed power and each exchange preserve the product law. Only the replica at $\beta=1$ supplies posterior draws. Tuning parameters and counters stay at their temperatures. A complete round trip means that the same state lineage has traveled from one to the smallest inverse temperature and back to one after warmup.

The package runs the temperatures in sequence within each independent chain. On CRC, eight R processes each own twelve consecutive temperatures. Separate processes use separate random streams. At a boundary, the colder process supplies the acceptance uniform. Both processes use the same two likelihoods and exchange the parameters, shocks, factor paths and route markers together. The receiving process rebuilds the branch inverses and the score in its own metric. The [distributed checks](test.R) exercise these exchanges at closely spaced temperatures, where a high fraction of them succeed.

### How much do neighboring swaps tell us?

A chain can exchange frequently with its neighbors and still fail to carry a state across the ladder. I use a [simple comparison](travel.R) that holds each pair's acceptance frequency fixed. Suppose each attempted exchange succeeds independently with that probability. I start with one label at each temperature, in the same order and with the same alternating schedule as after warmup. I compute the expected number of full round trips in 1.2 million sweeps under this assumption.

Let $u_i$ be the probability that the label at temperature $i$ has never visited the cold end, and $v_i$ the probability that it has since visited both ends in order and is on its way back. Initially $u_1=0$, all other $u_i=1$, and $v_i=0$ everywhere. For an active pair with probability $p$, replace $(u_i,u_j)$ by $((1-p)u_i+pu_j,pu_i+(1-p)u_j)$, and apply the same operation to $v$. Add the resulting $v_1$ to the expected count and reset $u_1=v_1=0$. At the hot end set $v_K=1-u_K$. Iterating these affine operations gives the exact finite-sample expectation under the independence assumption. The code checks this recursion by enumerating every swap sequence on a three-temperature example.

In the actual sampler the probability of acceptance depends on the two current likelihoods. A label can be likely to return to the temperature it came from and unlikely to move farther along the ladder. The [comparison](results/travel.csv) measures how much information is lost by looking only at average swap rates. Neither the calculated expectation nor the actual number of round trips establishes convergence of the cold draws.

## What the validation establishes

[Paired Geweke checks](geweke.R) start with draws from the joint model and compare moments before and after six sweeps without adaptation. For the observed-shock tempered tests, the additional states must have the correct law conditional on the same simulated data. At power $\beta$ I first draw the variances from inverse gamma distributions with shape $3+\beta n/2$ and scale 2. The remaining parameters and shocks come from their joint prior, including the impact restrictions. Acceptance with probability $\exp(-\beta\sum_i S_i/(2\sigma_i^2))$ gives the desired law. I use powers 1, 0.001 and 0 for this test. The untempered tests also cover two proxy series with missing readings. Deliberately reversing the timing of the target or its readings provides a negative control.

The [fixed-data comparison](fixed.R) uses an eight-temperature ladder for the two tempered methods. It checks that swaps occur across every edge and that every ladder makes a complete round trip. The reference integrates the intercepts and lag amplitudes analytically and uses 200,000 independent draws for the remaining unknowns. The reported differences account for simulation uncertainty in both calculations. These tests address posterior invariance in small models. The [U.S. comparison](README.md) asks if independent chains recover the same empirical distribution of the economic responses.

### An exact check with two instruments

The [replica test](replicas.R) checks exchanges when the two proxy equations have unknown reliabilities. It uses one likelihood date, two anchored series and three presample dates. This small panel lets me draw from all five distributions independently, including the cold posterior. I use the same panel and readings for every replication. I compare the moments of the cold draw before and after 16 sweeps with the full set of moves. In the observed-shock version the observed history is fixed throughout.

For the proxy version, first integrate over the target innovations at the three dates with both readings. The fourth date has no readings. Conditional on the two means, the covariance $V$ of the readings has diagonal entries $\omega_j^2$ and off-diagonal entry $-\omega_1\omega_2\sqrt{\rho_1\rho_2}$. The instruments have opposite signs. The columns of the $k\times 2$ matrix of observed readings $M$ each have sample mean zero. Integrating over independent $N(0,4)$ priors for their means gives the likelihood

$$
|V|^{-(k-1)/2}\exp\left\{-\tfrac12\operatorname{tr}(M'M V^{-1})\right\}
\left|4I+V/k\right|^{-1/2}.
$$

The first two terms attain their joint maximum at $V=M'M/(k-1)$. The last term is bounded by $1/4$. This gives a rejection sampler with proposals from the priors of the scales and reliabilities. I then draw the proxy means and the target innovations from their Gaussian conditionals. This step is identical at all temperatures.

For either information set, draw the remaining shock history and the response parameters from their priors. For series $i$, let $f_i$ be its implied factor and $v_i$ its observation variance. Conditional on these draws, integrating out the intercept with prior variance 25 gives the following contribution to the powered likelihood

$$
\frac{v_i^{(1-\beta)/2}}{\sqrt{v_i+25\beta}}
\exp\left\{-\frac{\beta (y_i-f_i)^2}{2(v_i+25\beta)}\right\}.
$$

At $\beta>0$, draw each variance from an inverse gamma with shape $3+(\beta-1)/2$ and scale 2. This absorbs the power of $v_i$. The remaining term is bounded by $1/\sqrt{25\beta}$ for each series. Rejection sampling of the entire candidate followed by a Gaussian draw of the intercepts gives independent starts at the required power. At zero I use the original priors for variances and intercepts. The check uses no draws from the production sampler to construct these starts.
