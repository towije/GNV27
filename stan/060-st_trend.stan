// -----------------------------------------------------------------------------
// Smoking tobacco (ST) prevalence trend model, step 4 of SitRep 2027
// Used by: 060-trend-model-st.r
//
// True prevalence (current use, reference age 15+) in country c, year t:
//   logit p[c,t] = a[c] + b[c] * time[t] + eta[c,t]
//   a, b    : country intercept and linear slope (per decade, logit scale),
//             correlated, partially pooled towards their WHO-region means,
//             which are themselves pooled towards a global mean;
//   eta     : stationary AR(1) country-year deviation from the linear trend.
//             Stationarity keeps extrapolation bounded: the deviation cannot
//             drift away from the trend line beyond s_eta / sqrt(1 - rho^2).
// Observation i (logit of the reported prevalence):
//   y[i] ~ Normal(logit p[c,t] + X_age[i] * gamma, sqrt(v[i] + tau2))
//   v[i]    : sampling variance (survey n_eff, or WHO published interval),
//   tau2    : between-source variance estimated in 040 (fixed),
//   gamma   : effect of the survey's minimum age, relative to 15+.
// -----------------------------------------------------------------------------
functions {
  // AR(1) deviations from standard-normal innovations (non-centred), started
  // from the stationary distribution. Computed locally (not stored) to keep
  // the output files small.
  matrix ar1_matrix(matrix z, real rho, real s) {
    int T = cols(z);
    matrix[rows(z), T] e;
    e[, 1] = s / sqrt(1 - square(rho)) * z[, 1];
    for (t in 2:T) e[, t] = rho * e[, t - 1] + s * z[, t];
    return e;
  }
}
data {
  int<lower=1> N;                       // observations
  int<lower=1> C;                       // countries
  int<lower=1> R;                       // regions
  int<lower=1> T;                       // years on the grid
  int<lower=0> A;                       // minimum-age categories (non-reference)
  array[C] int<lower=1, upper=R> region;
  array[N] int<lower=1, upper=C> cc;
  array[N] int<lower=1, upper=T> tt;
  vector[N] y;
  vector<lower=0>[N] v;
  matrix[N, A] X_age;
  real<lower=0> tau2;
  vector[T] time;                       // (year - centre) / 10
  // held-out observations (validation fit), predicted but not used to fit
  int<lower=0> N_ho;
  array[N_ho] int<lower=1, upper=C> cc_ho;
  array[N_ho] int<lower=1, upper=T> tt_ho;
  vector[N_ho] y_ho;
  vector<lower=0>[N_ho] v_ho;
  matrix[N_ho, A] X_age_ho;
}
parameters {
  real mu_a;                            // global mean intercept
  real mu_b;                            // global mean slope
  vector[R] z_ra;
  vector[R] z_rb;
  real<lower=0> s_ra;                   // SD of region intercepts
  real<lower=0> s_rb;                   // SD of region slopes
  matrix[2, C] z_c;
  vector<lower=0>[2] s_c;               // SD of country intercepts, slopes
  cholesky_factor_corr[2] L_c;
  real<lower=0, upper=1> rho;           // AR(1) autocorrelation
  real<lower=0> s_eta;                  // AR(1) innovation SD
  matrix[C, T] z_eta;
  vector[A] gamma;
}
transformed parameters {
  vector[C] a;
  vector[C] b;
  {
    matrix[2, C] u = diag_pre_multiply(s_c, L_c) * z_c;
    for (c in 1:C) {
      a[c] = mu_a + s_ra * z_ra[region[c]] + u[1, c];
      b[c] = mu_b + s_rb * z_rb[region[c]] + u[2, c];
    }
  }
}
model {
  matrix[C, T] eta = ar1_matrix(z_eta, rho, s_eta);
  vector[N] mu;
  for (i in 1:N) mu[i] = a[cc[i]] + b[cc[i]] * time[tt[i]] + eta[cc[i], tt[i]];
  if (A > 0) mu += X_age * gamma;

  // Priors (logit scale). mu_a: ~18% at the centre year; mu_b: per decade.
  mu_a ~ normal(-1.5, 1);
  mu_b ~ normal(0, 0.5);
  z_ra ~ std_normal();
  z_rb ~ std_normal();
  s_ra ~ normal(0, 0.5);
  s_rb ~ normal(0, 0.25);
  to_vector(z_c) ~ std_normal();
  s_c[1] ~ normal(0, 1);
  s_c[2] ~ normal(0, 0.25);
  L_c ~ lkj_corr_cholesky(2);
  rho ~ beta(3, 2);
  s_eta ~ normal(0, 0.1);
  to_vector(z_eta) ~ std_normal();
  gamma ~ normal(0, 0.5);

  y ~ normal(mu, sqrt(v + tau2));
}
generated quantities {
  // True prevalence on the 15+ reference scale, for every country and year.
  matrix[C, T] p;
  // Held-out observations: posterior predictive draw and log density.
  vector[N_ho] y_ho_rep;
  vector[N_ho] log_lik_ho;
  {
    matrix[C, T] eta = ar1_matrix(z_eta, rho, s_eta);
    for (c in 1:C) for (t in 1:T) p[c, t] = inv_logit(a[c] + b[c] * time[t] + eta[c, t]);
    for (i in 1:N_ho) {
      real m = a[cc_ho[i]] + b[cc_ho[i]] * time[tt_ho[i]] + eta[cc_ho[i], tt_ho[i]];
      if (A > 0) m += X_age_ho[i] * gamma;
      real sd_i = sqrt(v_ho[i] + tau2);
      y_ho_rep[i] = normal_rng(m, sd_i);
      log_lik_ho[i] = normal_lpdf(y_ho[i] | m, sd_i);
    }
  }
}
