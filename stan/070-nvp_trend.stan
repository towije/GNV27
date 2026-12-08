// -----------------------------------------------------------------------------
// Nicotine vaping product (NVP) prevalence trend model, step 4 of SitRep 2027
// Used by: 070-trend-model-nvp.r
//
// True prevalence (current use, reference age 15+, scale of non-Eurobarometer
// surveys) in country c, s years after the NVP start year:
//   mu[c,s]      = K[c] * g(r[c] * (s - m[c]))       one common growth curve
//                  g = logistic (curve = 1) or Gompertz (curve = 2)
//   logit p[c,s] = logit mu[c,s] + eta[c,s]
//   K[c]   : saturation level, hierarchical:
//            logit K = mu_k + X[c] * beta + region effect + country effect
//            (X: log GNI, logit ST in start year, legal status; standardised)
//   r[c]   : growth rate (per year), log-normal around a common mean
//   m[c]   : midpoint (years after start), log-normal around a common mean
//   eta    : stationary AR(1) deviation from the curve (captures declines and
//            surges such as USA 2019-2020), bounded in extrapolation.
// Observation i:
//   y[i] ~ Normal(logit p + delta * EB[i] + X_age[i] * gamma, sqrt(v[i] + tau2))
//   delta  : Eurobarometer offset, prior from the pair analysis (040);
//            reference = non-Eurobarometer surveys (SitRep decision 2026-12-03)
//   tau2   : between-source variance net of the offset (040), fixed.
// -----------------------------------------------------------------------------
functions {
  // AR(1) deviations from standard-normal innovations (non-centred), started
  // from the stationary distribution. Computed locally (not stored).
  matrix ar1_matrix(matrix z, real rho, real s) {
    int T = cols(z);
    matrix[rows(z), T] e;
    e[, 1] = s / sqrt(1 - square(rho)) * z[, 1];
    for (t in 2:T) e[, t] = rho * e[, t - 1] + s * z[, t];
    return e;
  }
  // logit of the growth curve K * g(r (s - m)), computed on the log scale
  // for numerical stability when the curve is close to 0.
  real logit_curve(real logit_K, real r, real m, real s, int curve) {
    real log_K = log_inv_logit(logit_K);
    real log_g;
    if (curve == 1) log_g = log_inv_logit(r * (s - m));
    else log_g = -exp(-r * (s - m));
    real log_mu = log_K + log_g;
    return log_mu - log1m_exp(log_mu);
  }
}
data {
  int<lower=1> N;                       // observations
  int<lower=1> C;                       // countries
  int<lower=1> R;                       // regions
  int<lower=1> S;                       // grid of years since start: 0..S-1
  int<lower=0> P;                       // country covariates for K
  int<lower=0> A;                       // minimum-age categories (non-ref.)
  int<lower=1, upper=2> curve;          // 1 logistic, 2 Gompertz
  array[C] int<lower=1, upper=R> region;
  matrix[C, P] X;
  array[N] int<lower=1, upper=C> cc;
  array[N] int<lower=1, upper=S> ss;    // index = years since start + 1
  vector[N] y;
  vector<lower=0>[N] v;
  vector[N] eb;                         // 1 = Eurobarometer
  matrix[N, A] X_age;
  real<lower=0> tau2;
  real delta_prior_mean;
  real<lower=0> delta_prior_sd;
  vector<lower=0>[P] beta_prior_sd;
  vector[A] gamma_prior_mean;           // minimum-age effects: priors bounded
  vector<lower=0>[A] gamma_prior_sd;    // by the population share of the ages
  // Sensitivity switches (main model: 0.3, 0.3, 0)
  real<lower=0> s_r_prior_sd;           // prior SD (half-normal) of the SD of
  real<lower=0> s_m_prior_sd;           // log growth rate and log midpoint
  real<lower=0, upper=0.999> rho_fixed; // 0 = estimate rho; > 0 = fix rho
  // held-out observations (validation fit)
  int<lower=0> N_ho;
  array[N_ho] int<lower=1, upper=C> cc_ho;
  array[N_ho] int<lower=1, upper=S> ss_ho;
  vector[N_ho] y_ho;
  vector<lower=0>[N_ho] v_ho;
  vector[N_ho] eb_ho;
  matrix[N_ho, A] X_age_ho;
}
parameters {
  real mu_k;                            // mean logit K at average covariates
  vector[P] beta;
  vector[R] z_rk;
  real<lower=0> s_rk;                   // SD of region effects on logit K
  vector[C] z_k;
  real<lower=0> s_k;                    // SD of country effects on logit K
  real mu_lr;                           // mean log growth rate
  real<lower=0> s_r;
  vector[C] z_r;
  real mu_lm;                           // mean log midpoint (years)
  real<lower=0> s_m;
  vector[C] z_m;
  real<lower=0, upper=1> rho;
  real<lower=0> s_eta;
  matrix[C, S] z_eta;
  real delta;
  vector[A] gamma;
}
transformed parameters {
  vector[C] logit_K = mu_k + X * beta + s_rk * z_rk[region] + s_k * z_k;
  vector<lower=0>[C] r = exp(mu_lr + s_r * z_r);
  vector<lower=0>[C] m = exp(mu_lm + s_m * z_m);
}
model {
  matrix[C, S] eta = ar1_matrix(z_eta, rho_fixed > 0 ? rho_fixed : rho, s_eta);
  vector[N] mu;
  for (i in 1:N) {
    mu[i] = logit_curve(logit_K[cc[i]], r[cc[i]], m[cc[i]], ss[i] - 1, curve)
            + eta[cc[i], ss[i]];
  }
  mu += delta * eb;
  if (A > 0) mu += X_age * gamma;

  // Priors. mu_k: K about 8% at average covariates; mu_lr: r about 0.3/year;
  // mu_lm: midpoint about 12 years after start. Covariate effects and the
  // legal-status effects are weakly informative (SD from the data block).
  mu_k ~ normal(-2.5, 1);
  beta ~ normal(0, beta_prior_sd);
  z_rk ~ std_normal();
  s_rk ~ normal(0, 0.5);
  z_k ~ std_normal();
  s_k ~ normal(0, 1);
  mu_lr ~ normal(log(0.3), 0.5);
  s_r ~ normal(0, s_r_prior_sd);
  z_r ~ std_normal();
  mu_lm ~ normal(log(12), 0.5);
  s_m ~ normal(0, s_m_prior_sd);
  z_m ~ std_normal();
  rho ~ beta(3, 2);                     // unused when rho_fixed > 0
  s_eta ~ normal(0, 0.3);
  to_vector(z_eta) ~ std_normal();
  delta ~ normal(delta_prior_mean, delta_prior_sd);
  gamma ~ normal(gamma_prior_mean, gamma_prior_sd);

  y ~ normal(mu, sqrt(v + tau2));
}
generated quantities {
  matrix[C, S] p;                       // true prevalence, 15+, ref. scale
  vector<lower=0, upper=1>[C] K = inv_logit(logit_K);
  vector[N_ho] y_ho_rep;
  vector[N_ho] log_lik_ho;
  {
    matrix[C, S] eta = ar1_matrix(z_eta, rho_fixed > 0 ? rho_fixed : rho, s_eta);
    for (c in 1:C) for (s in 1:S) {
      p[c, s] = inv_logit(logit_curve(logit_K[c], r[c], m[c], s - 1, curve) + eta[c, s]);
    }
    for (i in 1:N_ho) {
      real mi = logit_curve(logit_K[cc_ho[i]], r[cc_ho[i]], m[cc_ho[i]], ss_ho[i] - 1, curve)
                + eta[cc_ho[i], ss_ho[i]] + delta * eb_ho[i];
      if (A > 0) mi += X_age_ho[i] * gamma;
      real sd_i = sqrt(v_ho[i] + tau2);
      y_ho_rep[i] = normal_rng(mi, sd_i);
      log_lik_ho[i] = normal_lpdf(y_ho[i] | mi, sd_i);
    }
  }
}
