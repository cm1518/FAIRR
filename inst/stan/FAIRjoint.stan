data {
  int<lower=1, upper=2> K; // Gaussian components per curve
  int<lower=1, upper=2> S; // one curve, or separate positive and negative slopes
  int<lower=0> H;
  int<lower=1> N; // rows after trimming and any nuisance projection
  vector[N] Y;
  array[S] matrix[N, H + 1] Z_lags;
  vector[K] prior_a;
  vector[K] prior_b;
  vector[K] prior_c;
  real<lower=0> sdpar;
  real<lower=0> sigma_scale;
}

parameters {
  array[S] vector[K] a;
  array[S] ordered[K] b;
  array[S] vector<lower=0>[K] c;
  real<lower=0> sigma;
}

transformed parameters {
  array[S] vector[H + 1] psi;
  for (s in 1:S) {
    for (h in 0:H) {
      psi[s, h + 1] = 0;
      for (k in 1:K) {
        psi[s, h + 1] += a[s, k] * exp(-0.5 * square((h - b[s, k]) / c[s, k]));
      }
    }
  }
}

model {
  vector[N] mu = rep_vector(0, N);
  for (s in 1:S) {
    a[s] ~ normal(prior_a, sigma_scale);
    b[s] ~ normal(prior_b, sdpar);
    c[s] ~ normal(prior_c, sdpar);
    mu += Z_lags[s] * psi[s];
  }
  sigma ~ exponential(1 / sigma_scale);
  Y ~ normal(mu, sigma);
}
