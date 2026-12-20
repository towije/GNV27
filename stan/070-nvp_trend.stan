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
//            country effect SD s_k[kg[c]]: one SD (G = 1) or one per
//            country group (G = 2: high income / other; added 2026-12-18,
//            because one SD, estimated mainly from high-income countries,
//            gave too narrow intervals elsewhere in cross-validation)
//   r[c]   : growth rate (per year), log-normal around a common mean
//   m[c]   : midpoint (years after start), log-normal around a common mean
//   eta    : stationary AR(1) deviation from the curve (captures declines and
//            surges such as USA 2019-2020), bounded in extrapolation.
// Observation i:
//   y[i] ~ Normal(logit p + delta * EB[i] + X_age[i] * gamma, sqrt(v[i] + tau2))
//   delta  : Eurobarometer offset; reference = non-Eurobarometer surveys
//            (SitRep decision 2026-12-03). Prior from the data block: weak
//            N(0, 1) in the main model since 2026-12-18 (estimated jointly,
//            no double use of the pairs of 040), N(-0.48, 0.15) in variant
//            eb_informative.
//   tau2   : between-source variance net of the offset (040), fixed.
// Added 2026-12-18 (reviewer comment 6):
//   curve = 3: logistic rise followed by a sustained decline,
//            mu = K * logistic(r (s - m)) * exp(-lambda[c] * softplus(s - m[c] - d)),
//            lambda[c] >= 0 log-normal around a common mean (country decline
//            rate per year on the log scale), d >= 0 common delay of the
//            decline after the midpoint. With lambda -> 0 it is the logistic.
//   prior_only = 1: the likelihood is skipped (prior predictive simulation).
//   Prior means of mu_k, mu_lr and mu_lm come from the data block (prior
//   sensitivity variants).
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
  real logit_curve(real logit_K, real r, real m, real s, int curve,
                   real lam, real dpk) {
    real log_K = log_inv_logit(logit_K);
    real log_g;
    if (curve == 2) log_g = -exp(-r * (s - m));
    else log_g = log_inv_logit(r * (s - m));
    if (curve == 3) log_g -= lam * log1p_exp(s - m - dpk);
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
  int<lower=1, upper=3> curve;          // 1 logistic, 2 Gompertz, 3 rise-decline
  array[C] int<lower=1, upper=R> region;
  int<lower=1> G;                       // groups with their own SD of the
  array[C] int<lower=1, upper=G> kg;    // country effect on logit K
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
  int<lower=0, upper=1> prior_only;     // 1 = no likelihood
  real mu_k_prior_mean;                 // main model: -2.5
  real mu_lr_prior_mean;                // main model: log(0.3)
  real mu_lm_prior_mean;                // main model: log(12)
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
  vector<lower=0>[G] s_k;               // SD of country effects on logit K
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
  // decline (curve 3 only; zero-length otherwise)
  array[curve == 3 ? 1 : 0] real mu_ll;            // mean log decline rate
  array[curve == 3 ? 1 : 0] real<lower=0> s_l;     // SD of log decline rate
  vector[curve == 3 ? C : 0] z_l;
  array[curve == 3 ? 1 : 0] real<lower=0> d_pk;    // delay after midpoint
}
transformed parameters {
  vector[C] logit_K = mu_k + X * beta + s_rk * z_rk[region] + s_k[kg] .* z_k;
  vector<lower=0>[C] r = exp(mu_lr + s_r * z_r);
  vector<lower=0>[C] m = exp(mu_lm + s_m * z_m);
  vector<lower=0>[C] lam = rep_vector(0, C);
  real dpk = 0;
  if (curve == 3) {
    lam = exp(mu_ll[1] + s_l[1] * z_l);
    dpk = d_pk[1];
  }
}
model {
  matrix[C, S] eta = ar1_matrix(z_eta, rho_fixed > 0 ? rho_fixed : rho, s_eta);
  vector[N] mu;
  for (i in 1:N) {
    mu[i] = logit_curve(logit_K[cc[i]], r[cc[i]], m[cc[i]], ss[i] - 1, curve,
                        lam[cc[i]], dpk)
            + eta[cc[i], ss[i]];
  }
  mu += delta * eb;
  if (A > 0) mu += X_age * gamma;

  // Priors. mu_k: K about 8% at average covariates; mu_lr: r about 0.3/year;
  // mu_lm: midpoint about 12 years after start. Covariate effects and the
  // legal-status effects are weakly informative (SD from the data block).
  mu_k ~ normal(mu_k_prior_mean, 1);
  beta ~ normal(0, beta_prior_sd);
  z_rk ~ std_normal();
  s_rk ~ normal(0, 0.5);
  z_k ~ std_normal();
  s_k ~ normal(0, 1);
  mu_lr ~ normal(mu_lr_prior_mean, 0.5);
  s_r ~ normal(0, s_r_prior_sd);
  z_r ~ std_normal();
  mu_lm ~ normal(mu_lm_prior_mean, 0.5);
  s_m ~ normal(0, s_m_prior_sd);
  z_m ~ std_normal();
  rho ~ beta(3, 2);                     // unused when rho_fixed > 0
  s_eta ~ normal(0, 0.3);
  to_vector(z_eta) ~ std_normal();
  delta ~ normal(delta_prior_mean, delta_prior_sd);
  gamma ~ normal(gamma_prior_mean, gamma_prior_sd);
  // Decline (curve 3): rate about 0.05 per year (log scale; 0.007-0.35 within
  // 2 SD), country spread half-N(0, 0.5), delay half-N(0, 5) years.
  mu_ll ~ normal(log(0.05), 1);
  s_l ~ normal(0, 0.5);
  z_l ~ std_normal();
  d_pk ~ normal(0, 5);

  if (!prior_only) y ~ normal(mu, sqrt(v + tau2));
}
generated quantities {
  matrix[C, S] p;                       // true prevalence, 15+, ref. scale
  vector<lower=0, upper=1>[C] K = inv_logit(logit_K);
  vector[N_ho] y_ho_rep;
  vector[N_ho] log_lik_ho;
  {
    matrix[C, S] eta = ar1_matrix(z_eta, rho_fixed > 0 ? rho_fixed : rho, s_eta);
    for (c in 1:C) for (s in 1:S) {
      p[c, s] = inv_logit(logit_curve(logit_K[c], r[c], m[c], s - 1, curve, lam[c], dpk)
                          + eta[c, s]);
    }
    for (i in 1:N_ho) {
      real mi = logit_curve(logit_K[cc_ho[i]], r[cc_ho[i]], m[cc_ho[i]], ss_ho[i] - 1, curve,
                            lam[cc_ho[i]], dpk)
                + eta[cc_ho[i], ss_ho[i]] + delta * eb_ho[i];
      if (A > 0) mi += X_age_ho[i] * gamma;
      real sd_i = sqrt(v_ho[i] + tau2);
      y_ho_rep[i] = normal_rng(mi, sd_i);
      log_lik_ho[i] = normal_lpdf(y_ho[i] | mi, sd_i);
    }
  }
}
