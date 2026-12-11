data {
  int<lower=1> T;
  int<lower=1, upper=T-1> H;
  int<lower=1, upper=2> K;
  int<lower=1, upper=2> S;
  vector[T-H] Y;
  int<lower=0, upper=T-H-1> nuisance_rank;
  matrix[T-H, nuisance_rank] nuisance_Q;
  int<lower=1> J;
  matrix[T,J] m;  // Standardized proxy readings, zero in unobserved cells.
  matrix<lower=0,upper=1>[T,J] observed;
  vector[J] direction;
  vector<lower=0,upper=1>[J] rho_fixed;
  int<lower=0,upper=J> n_free;
  array[n_free] int<lower=1,upper=J> free_idx;
  vector<lower=0>[n_free] shape1;
  vector<lower=0>[n_free] shape2;
  vector[K] prior_a;
  vector[K] prior_b;
  vector[K] prior_c;
  real<lower=0> sdpar;
  real<lower=0> sigma_scale;
}
transformed data {
  int N = T-H;
  vector[J] nobs = observed' * rep_vector(1, T);
}
parameters {
  array[S] vector[K] a;
  array[S] ordered[K] b;
  array[S] vector<lower=0>[K] c;
  real<lower=0> sigma;
  vector[J] proxy_mean;
  vector[J] log_omega;
  vector<lower=0,upper=1>[n_free] rho_free;
  vector[T] shock_raw;
}
transformed parameters {
  vector[J] rho = rho_fixed;
  vector[J] omega = exp(log_omega);
  vector[J] kappa;
  vector[J] tau;
  vector[T] shock;
  array[S] vector[H+1] psi;
  real shock_log_jacobian;
  if (n_free > 0) rho[free_idx] = rho_free;
  kappa = direction .* omega .* sqrt(rho);
  tau = omega .* sqrt(1 - rho);
  {
    // Conditional-on-proxies coordinates keep the shock step well scaled
    // at high reliability. On unmeasured dates these are the N(0,1) coordinates.
    vector[T] precision = rep_vector(1, T);
    vector[T] linear = rep_vector(0, T);
    for (j in 1:J) {
      precision += square(kappa[j] / tau[j]) * observed[,j];
      linear += (kappa[j] / square(tau[j])) * (m[,j] - proxy_mean[j] * observed[,j]);
    }
    shock = linear ./ precision + shock_raw ./ sqrt(precision);
    shock_log_jacobian = -0.5 * sum(log(precision));
  }
  for (s in 1:S) {
    for (h in 0:H) {
      psi[s,h+1] = 0;
      for (k in 1:K)
        psi[s,h+1] += a[s,k] * exp(-0.5 * square((h - b[s,k])/c[s,k]));
    }
  }
}
model {
  vector[N] fitted = rep_vector(0, N);
  proxy_mean ~ normal(0, 2);
  log_omega ~ std_normal();
  if (n_free > 0) rho_free ~ beta(shape1, shape2);
  // Joint density in original shock coordinates, including dq/d(shock_raw).
  shock ~ std_normal();
  target += shock_log_jacobian;
  for (j in 1:J) {
    vector[T] measurement_error = m[,j] - observed[,j] .* (proxy_mean[j] + kappa[j] * shock);
    target += -nobs[j] * log(tau[j]) - 0.5 * dot_self(measurement_error / tau[j]);
  }
  for (s in 1:S) {
    vector[T] x = shock;
    if (S == 2) {
      if (s == 1) x = (shock + abs(shock)) / 2;
      else x = (shock - abs(shock)) / 2;
    }
    a[s] ~ normal(prior_a, sigma_scale);
    b[s] ~ normal(prior_b, sdpar);
    c[s] ~ normal(prior_c, sdpar);
    for (h in 0:H)
      fitted += psi[s,h+1] * segment(x, H+1-h, N);
  }
  sigma ~ exponential(1 / sigma_scale);
  if (nuisance_rank == 0) {
    Y ~ normal(fitted, sigma);
  } else {
    // Integrate the trend on exactly the complete likelihood dates, after
    // constructing the latent signed mean. N-rank(Q) residual coordinates.
    vector[N] residual = Y - fitted;
    residual -= nuisance_Q * (nuisance_Q' * residual);
    target += -(N - nuisance_rank) * log(sigma) - 0.5 * dot_self(residual / sigma);
  }
}
