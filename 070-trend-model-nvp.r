# ------------------------------------------------------------------------------
# Trend model for nicotine vaping product (NVP) prevalence, start year - 2027
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Step 4 of the SitRep 2027 plan: reconstruct NVP prevalence (current use,
#   both sexes, reference age 15+, on the scale of non-Eurobarometer surveys)
#   for every panel country from its NVP start year to 2027, with
#   uncertainty intervals.
#
#   Model (stan/070-nvp_trend.stan), following the SitRep decisions:
#     - one common growth curve from start_dt, with a country saturation
#       level K that is partially pooled ("Kraje z zakazem NVP", decision 1):
#       logit K = mean + log GNI Atlas + logit ST in start year + legal status
#                 + WHO-region effect + country effect
#       ("Kowarianty krajowe", decision 1; legal status is a weak,
#       time-invariant covariate with prior SD 0.5);
#     - country growth rate and midpoint, log-normal around common means;
#     - stationary AR(1) deviations from the curve on the logit scale, to
#       allow declines and surges without unbounded extrapolation;
#     - Eurobarometer offset delta with prior N(-0.48, 0.15) from the pair
#       analysis (040), non-Eurobarometer surveys as reference (SitRep
#       decision 2026-12-03), tau2 = 0.0929 (net of the offset);
#     - minimum-age effects (<15, 16-17, 18+ vs 15+).
#   The curve is fitted in two variants, logistic and Gompertz. Choice rule,
#   fixed before fitting: the Gompertz curve becomes the main model only if
#   its out-of-sample log predictive density on the held-out observations
#   exceeds that of the logistic curve by more than 2 standard errors of the
#   difference; otherwise the logistic curve (listed first in the SitRep
#   decision) is the main model. The other curve is kept for step 5.
#
#   Minimum-age effects (gamma) have informative priors derived from the
#   population arithmetic, not N(0, 0.5): with weak priors the model gave
#   surveys of adults 18+ a large positive effect (logit ~ +0.4), because
#   18+ surveys come mainly from high-prevalence countries (USA, GBR, CAN);
#   the age effect absorbed between-country differences and put the 15+
#   trajectories of those countries ~30% below all their observations
#   (first run, 2026-12-03). Ages 15-17 are ~5% of the population 15+; even
#   if they vaped 2-3 times as often as adults, 15+ prevalence would be at
#   most ~5-10% (relative) above 18+ prevalence, i.e. a logit effect of
#   about -0.05 to -0.10 for 18+ vs 15+. Priors (logit, mean and SD):
#     18+ vs 15+    N(-0.05, 0.05)
#     16-17 vs 15+  N(-0.02, 0.02)   (one age year, ~1.5% of 15+)
#     <15 vs 15+    N( 0.00, 0.05)   (adds ages 12-14; direction unknown)
#
#   Validation: in every country with >= 3 NVP observations, all observations
#   from the latest year with data are held out; the model is refitted and
#   the held-out values are compared with their posterior predictive
#   distribution.
#
#   Prior SD of the Eurobarometer offset: 040 reports the point estimate only.
#   0.15 approximates its standard error (root-mean-square pair difference
#   0.70 logit over 20 countries with Eurobarometer~survey pairs:
#   0.70/sqrt(20) = 0.16). The offset is also informed by the 14 countries
#   with both kinds of source in this model.
#
# Inputs
#   data/derived/panel_observations.csv       030-analysis-panel.r
#   data/derived/country_covariates.csv       050-country-covariates.r
#   data/derived/between_source_variance.csv  040-between-source-variance.r
#   stan/070-nvp_trend.stan
#
# Outputs
#   data/derived/nvp_trajectories.csv      country x year (start year - 2027),
#                                          main curve: median, 80% and 95%
#                                          intervals of true prevalence (%)
#   data/derived/nvp_trajectory_draws.rds  1000 posterior draws per
#                                          country-year (main curve)
#   data/derived/nvp_trajectories_alt_curve.csv  same summary, other curve
#                                          (for step 5)
#   tab/070-model_data_summary.csv         observations and countries used
#   tab/070-diagnostics.csv                convergence diagnostics (4 fits)
#   tab/070-parameters.csv                 hyperparameters, both curves
#   tab/070-K_by_country.csv               saturation level K by country
#   tab/070-holdout_validation.csv         per held-out observation, both curves
#   tab/070-holdout_summary.csv            coverage, error and elpd by curve
#   tab/070-curve_choice.csv               elpd difference and chosen curve
#
# Sensitivity variants (step 5)
#   `Rscript 070-trend-model-nvp.r` fits the main model (above).
#   `Rscript 070-trend-model-nvp.r variant=<name>` fits one sensitivity
#   variant (section 0a; run by 100-sensitivity-fits.r): logistic curve
#   unless the variant says otherwise, no curve choice, outputs in
#   data/derived/sensitivity/ named nvp_<variant>-*.csv and
#   nvp_<variant>_trajectories.csv / _trajectory_draws.rds. The main
#   outputs listed above are not touched.
#
# Dependencies: R packages data.table, jsonlite, parallel; CmdStan
#   (lib/cmdstan_helpers.r). Runtime: about 10-20 minutes (four fits).
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
source("lib/cmdstan_helpers.r")
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_obs        <- "data/derived/panel_observations.csv"
path_covariates <- "data/derived/country_covariates.csv"
path_tau2       <- "data/derived/between_source_variance.csv"
path_stan       <- "stan/070-nvp_trend.stan"

path_out_traj     <- "data/derived/nvp_trajectories.csv"
path_out_draws    <- "data/derived/nvp_trajectory_draws.rds"
path_out_traj_alt <- "data/derived/nvp_trajectories_alt_curve.csv"
dir_tables        <- "tab"
dir_stan_out      <- file.path(tempdir(), "cmdstan-070")

year_last       <- 2027L
delta_prior_sd  <- 0.15      # see header
legal_prior_sd  <- 0.5       # legal status: weak covariate (SitRep decision)
covar_prior_sd  <- 0.5       # log GNI, logit ST start (standardised)
seed            <- 20261203L
n_chains        <- 4L
n_warmup        <- 1000L
n_sampling      <- 4000L     # per chain; thinned by 16 -> 1000 draws
n_thin          <- 16L       # (1000 iterations: ESS ~150 for s_k and rho;
                             # 2000: R-hat 1.014 for s_k)
curves          <- c(logistic = 1L, gompertz = 2L)
shape_prior_sd  <- 0.3       # half-normal prior SD of s_r and s_m
rho_fixed       <- 0         # 0 = AR(1) autocorrelation estimated

# ------------------------------------------------------------------------------
# 0a. Variant (step 5). Each variant changes one thing relative to the main
#     model:
#   neff_x0.5, neff_x2  provisional n_eff of every survey halved / doubled
#                       (SitRep "Niepewność", decision 3); tau2 unchanged
#   no_legal            legal status removed from the K regression
#                       ("Kraje z zakazem NVP", decision 5)
#   no_eb_offset        no Eurobarometer offset, tau2 = 0.174 (main variant
#                       of 040 without the offset; SitRep decision 3)
#   gompertz            Gompertz curve (the curve not chosen in step 4)
#   shape_free          prior SD of the country spread of growth rate and
#                       midpoint 1 instead of 0.3 (step 4: the midpoint was
#                       nearly common to all countries, SD 0.08)
#   persistent_dev      AR(1) autocorrelation fixed at 0.95 instead of
#                       estimated (~0.75): departures from the curve, such
#                       as recent surges, persist into the extrapolation
#                       (step 4: the model under-predicted the latest point)
#   chains8             main model with 8 chains and another seed: Monte
#                       Carlo stability (step 4: max R-hat 1.018)
#   Variants marked holdout = TRUE are also refitted without the latest
#   observation of every country with >= 3 points, as in the main model.
# ------------------------------------------------------------------------------
variant_settings <- list(
  main           = list(holdout = TRUE),
  neff_x0.5      = list(neff_multiplier = 0.5),
  neff_x2        = list(neff_multiplier = 2),
  no_legal       = list(use_legal = FALSE, holdout = TRUE),
  no_eb_offset   = list(eb_offset = FALSE, holdout = TRUE),
  gompertz       = list(curve = "gompertz"),
  shape_free     = list(shape_prior_sd = 1, holdout = TRUE),
  persistent_dev = list(rho_fixed = 0.95, holdout = TRUE),
  chains8        = list(n_chains = 8L, seed = 20261204L)
)
args <- commandArgs(trailingOnly = TRUE)
variant <- if (length(args)) sub("^variant=", "", args[1]) else "main"
if (!variant %in% names(variant_settings)) stop("Unknown variant: ", variant)
setting <- modifyList(
  list(neff_multiplier = 1, use_legal = TRUE, eb_offset = TRUE, curve = NA,
       shape_prior_sd = shape_prior_sd, rho_fixed = rho_fixed, holdout = FALSE,
       n_chains = n_chains, seed = seed),
  variant_settings[[variant]])
is_main <- variant == "main"
n_chains <- setting$n_chains
seed <- setting$seed
dir_sensitivity <- "data/derived/sensitivity"
if (!is_main) {
  dir.create(dir_sensitivity, showWarnings = FALSE, recursive = TRUE)
  curves <- curves[if (is.na(setting$curve)) "logistic" else setting$curve]
  path_out_traj  <- file.path(dir_sensitivity, sprintf("nvp_%s_trajectories.csv", variant))
  path_out_draws <- file.path(dir_sensitivity, sprintf("nvp_%s_trajectory_draws.rds", variant))
  dir_stan_out   <- file.path(tempdir(), paste0("cmdstan-070-", variant))
}
# Output table path: tab/070-<name> (main) or sensitivity/nvp_<variant>-<name>.
table_path <- function(name) {
  if (is_main) file.path(dir_tables, paste0("070-", name))
  else file.path(dir_sensitivity, sprintf("nvp_%s-%s", variant, name))
}
message("NVP model, variant: ", variant)

# ------------------------------------------------------------------------------
# 1. Load inputs and check keys
# ------------------------------------------------------------------------------
obs <- fread(path_obs)[product == "NVP"]
cov <- fread(path_covariates)
tau2_tab <- fread(path_tau2)[product == "NVP"]
tau2_nvp <- tau2_tab$tau2_net_of_eb_offset
delta_prior_mean <- tau2_tab$eb_offset_logit
# Without the Eurobarometer offset, tau2 is the value estimated without it.
if (!setting$eb_offset) tau2_nvp <- tau2_tab$tau2

stopifnot(nrow(obs) == 285L,                 # SitRep profile: 285 NVP records
          nrow(cov) == 174L, !anyDuplicated(cov$iso),
          all(obs$iso %in% cov$iso),
          length(tau2_nvp) == 1L, abs(delta_prior_mean - (-0.477)) < 0.01,
          !anyNA(cov[, .(log_gni_atlas, logit_st_prv_start, legal_status,
                         region_who, start_year)]),
          setequal(unique(cov$legal_status),
                   c("allowed", "banned", "no_law_or_no_info")))

# ------------------------------------------------------------------------------
# 2. Country-level design (174 countries)
# ------------------------------------------------------------------------------
setorder(cov, iso)
cov[, c_idx := .I]
region_levels <- sort(unique(cov$region_who))
cov[, r_idx := match(region_who, region_levels)]
# Continuous covariates are standardised over the 174 countries so that the
# prior SD (0.5 on logit K per 1 SD of the covariate) is comparable.
standardise <- function(x) (x - mean(x)) / sd(x)
X_country <- cbind(
  log_gni   = standardise(cov$log_gni_atlas),
  st_start  = standardise(cov$logit_st_prv_start),
  banned    = as.numeric(cov$legal_status == "banned"),
  no_law    = as.numeric(cov$legal_status == "no_law_or_no_info")
)
beta_labels <- c("log GNI Atlas (per SD)", "logit ST in start year (per SD)",
                 "legal: banned vs allowed", "legal: no law/no info vs allowed")
beta_prior <- c(covar_prior_sd, covar_prior_sd, legal_prior_sd, legal_prior_sd)
if (!setting$use_legal) {          # variant no_legal: GNI and ST only
  X_country <- X_country[, c("log_gni", "st_start")]
  beta_labels <- beta_labels[1:2]
  beta_prior <- beta_prior[1:2]
}

# Grid: years since start, 0 .. (2027 - earliest start year).
S <- year_last - min(cov$start_year) + 1L

# ------------------------------------------------------------------------------
# 3. Observation-level data
# ------------------------------------------------------------------------------
obs <- merge(obs, cov[, .(iso, c_idx, start_year_cov = start_year)], by = "iso")
stopifnot(all(obs$start_year == obs$start_year_cov),
          obs[year < start_year, .N] == 0L,      # SitRep: none before start
          !anyNA(obs$n_eff_provisional))
obs[, s := year - start_year]
obs[, s_idx := s + 1L]

# Sampling variance on the logit scale (n_eff from 030, times the variant's
# multiplier; p floored at 0.5/n_eff for the three zero records, SitRep
# decision).
obs[, n_eff := n_eff_provisional * setting$neff_multiplier]
obs[, p := prv / 100]
obs[, p_adj := pmin(pmax(p, 0.5 / n_eff), 1 - 0.5 / n_eff)]
obs[, y := qlogis(p_adj)]
obs[, v := 1 / (n_eff * p_adj * (1 - p_adj))]
# Eurobarometer indicator; set to 0 in the variant without the offset, so
# that delta is informed by its prior only and does not enter the fit.
obs[, eb := as.numeric(source_type == "eurobarometer" & setting$eb_offset)]

# Minimum-age categories, reference 15+.
obs[, age_cat := fcase(age_min < 15L, "lt15", age_min == 15L, "15",
                       age_min %in% 16:17, "16_17", age_min >= 18L, "18plus")]
stopifnot(!anyNA(obs$age_cat))
age_levels <- c("lt15", "16_17", "18plus")
gamma_prior_mean <- c(lt15 = 0, `16_17` = -0.02, `18plus` = -0.05)  # see header
gamma_prior_sd   <- c(lt15 = 0.05, `16_17` = 0.02, `18plus` = 0.05)

# Hold-out set: countries with >= 3 observations, latest year with data.
obs[, n_country := .N, by = iso]
obs[, holdout := n_country >= 3L & year == max(year), by = iso]

# Data tier of each country (open question 1 of the SitRep document: the
# reporting threshold is not decided here; the tier is carried to outputs).
cov <- merge(cov, obs[, .(n_obs_nvp = .N, last_obs_year_nvp = max(year)), by = iso],
             by = "iso", all.x = TRUE)
cov[is.na(n_obs_nvp), n_obs_nvp := 0L]
cov[, data_tier := fcase(n_obs_nvp >= 3L, "3+ points", n_obs_nvp == 2L, "2 points",
                         n_obs_nvp == 1L, "1 point", default = "no data (covariates only)")]
setorder(cov, c_idx)

data_summary <- rbind(
  data.table(item = "NVP records used", value = nrow(obs)),
  data.table(item = "  of which Eurobarometer", value = obs[eb == 1, .N]),
  data.table(item = "  of which prevalence = 0 (floored)", value = obs[p == 0, .N]),
  data.table(item = "countries in model", value = nrow(cov)),
  cov[, .(item = paste("countries:", data_tier), value = .N), by = data_tier][
    order(-value), .(item, value)],
  data.table(item = "held-out records (validation fit)", value = obs[holdout == TRUE, .N]),
  data.table(item = "countries with held-out records", value = obs[holdout == TRUE, uniqueN(iso)]),
  data.table(item = "grid length (years since start)", value = S)
)
fwrite(data_summary, table_path("model_data_summary.csv"))
print(data_summary)

# ------------------------------------------------------------------------------
# 4. Stan data and fits (2 curves x {main, holdout})
# ------------------------------------------------------------------------------
age_matrix <- function(d) {
  matrix(sapply(age_levels, function(l) as.numeric(d$age_cat == l)),
         nrow = nrow(d), dimnames = NULL)
}
make_stan_data <- function(d_fit, d_ho, curve) {
  list(
    N = jsonlite::unbox(nrow(d_fit)), C = jsonlite::unbox(nrow(cov)),
    R = jsonlite::unbox(length(region_levels)), S = jsonlite::unbox(S),
    P = jsonlite::unbox(ncol(X_country)), A = jsonlite::unbox(length(age_levels)),
    curve = jsonlite::unbox(curve),
    region = cov$r_idx, X = unname(X_country),
    cc = d_fit$c_idx, ss = d_fit$s_idx, y = d_fit$y, v = d_fit$v,
    eb = d_fit$eb, X_age = age_matrix(d_fit),
    tau2 = jsonlite::unbox(tau2_nvp),
    delta_prior_mean = jsonlite::unbox(delta_prior_mean),
    delta_prior_sd = jsonlite::unbox(delta_prior_sd),
    beta_prior_sd = beta_prior,
    gamma_prior_mean = unname(gamma_prior_mean[age_levels]),
    gamma_prior_sd = unname(gamma_prior_sd[age_levels]),
    s_r_prior_sd = jsonlite::unbox(setting$shape_prior_sd),
    s_m_prior_sd = jsonlite::unbox(setting$shape_prior_sd),
    rho_fixed = jsonlite::unbox(setting$rho_fixed),
    N_ho = jsonlite::unbox(nrow(d_ho)),
    cc_ho = d_ho$c_idx, ss_ho = d_ho$s_idx, y_ho = d_ho$y, v_ho = d_ho$v,
    eb_ho = d_ho$eb,
    X_age_ho = if (nrow(d_ho)) age_matrix(d_ho) else matrix(0, 0, length(age_levels))
  )
}

exe <- compile_stan(path_stan)
fit_args <- list(exe = exe, out_dir = dir_stan_out, chains = n_chains,
                 iter_warmup = n_warmup, iter_sampling = n_sampling,
                 thin = n_thin, seed = seed, adapt_delta = 0.95, max_depth = 12L)

files <- list()
for (cv in names(curves)) {
  files[[paste0(cv, "_main")]] <- do.call(run_stan, c(fit_args, list(
    data_list = make_stan_data(obs, obs[0], curves[[cv]]),
    tag = paste0("nvp_", cv, "_main"))))
  if (setting$holdout) {
    files[[paste0(cv, "_holdout")]] <- do.call(run_stan, c(fit_args, list(
      data_list = make_stan_data(obs[holdout == FALSE], obs[holdout == TRUE], curves[[cv]]),
      tag = paste0("nvp_", cv, "_holdout"))))
  }
}

# Convergence diagnostics (thresholds: R-hat < 1.01, ESS > 400 for substantive quantities, no
# divergences, E-BFMI > 0.3).
diags <- lapply(files, diagnose_fit, max_depth = 12L)
diagnostics <- rbindlist(lapply(names(diags), function(n)
  cbind(fit = n, diags[[n]]$overview)))
fwrite(diagnostics, table_path("diagnostics.csv"))
print(diagnostics)
if (any(diagnostics$max_rhat_substantive > 1.01 | diagnostics$divergences > 0)) {
  warning("Convergence problems: see ", table_path("diagnostics.csv"))
}

# ------------------------------------------------------------------------------
# 5. Out-of-sample validation and choice of curve
# ------------------------------------------------------------------------------
ho_base <- obs[holdout == TRUE]
last_train <- obs[holdout == FALSE, .(last_train_year = max(year)), by = iso]
validate <- function(f, curve_name) {
  d <- read_draws(f, columns = "^(y_ho_rep|log_lik_ho)\\.")
  rep_mat <- as.matrix(d[, grep("^y_ho_rep\\.", names(d)), with = FALSE])
  ll_mat <- as.matrix(d[, grep("^log_lik_ho\\.", names(d)), with = FALSE])
  stopifnot(ncol(rep_mat) == nrow(ho_base))
  # Predictions are for the observation itself (including the Eurobarometer
  # offset, age effect, sampling and between-source variance).
  pred <- plogis(rep_mat) * 100
  h <- copy(ho_base)[, curve := curve_name]
  h[, `:=`(pred_median = apply(pred, 2, median),
           pred_lo95 = apply(pred, 2, quantile, 0.025),
           pred_hi95 = apply(pred, 2, quantile, 0.975),
           pred_lo80 = apply(pred, 2, quantile, 0.10),
           pred_hi80 = apply(pred, 2, quantile, 0.90),
           lpd = apply(ll_mat, 2, function(x) max(x) + log(mean(exp(x - max(x))))))]
  h[, `:=`(error_pp = pred_median - prv,
           in95 = prv >= pred_lo95 & prv <= pred_hi95,
           in80 = prv >= pred_lo80 & prv <= pred_hi80)]
  merge(h, last_train, by = "iso", all.x = TRUE)[, horizon := year - last_train_year][]
}
if (setting$holdout) {
  ho <- rbindlist(lapply(names(curves), function(cv)
    validate(files[[paste0(cv, "_holdout")]], cv)))
  fwrite(ho[, .(curve, iso, year, source_type, prv, last_train_year, horizon,
                pred_median, pred_lo80, pred_hi80, pred_lo95, pred_hi95,
                error_pp, in80, in95, lpd)],
         table_path("holdout_validation.csv"))
  ho_summary <- ho[, .(n = .N, countries = uniqueN(iso),
                       coverage80 = mean(in80), coverage95 = mean(in95),
                       mean_error_pp = mean(error_pp),
                       mean_abs_error_pp = mean(abs(error_pp)),
                       median_abs_error_pp = median(abs(error_pp)),
                       elpd = sum(lpd)), by = curve]
  fwrite(ho_summary, table_path("holdout_summary.csv"))
  print(ho_summary)
}

# Pre-specified choice rule (see header); main model only (variants fit one
# curve).
if (is_main) {
lpd_wide <- dcast(ho, iso + year + prv + source_type ~ curve, value.var = "lpd")
elpd_diff <- sum(lpd_wide$gompertz - lpd_wide$logistic)
elpd_diff_se <- sd(lpd_wide$gompertz - lpd_wide$logistic) * sqrt(nrow(lpd_wide))
main_curve <- if (elpd_diff > 2 * elpd_diff_se) "gompertz" else "logistic"
alt_curve <- setdiff(names(curves), main_curve)
curve_choice <- data.table(elpd_logistic = sum(lpd_wide$logistic),
                           elpd_gompertz = sum(lpd_wide$gompertz),
                           elpd_diff_gompertz_minus_logistic = elpd_diff,
                           se_diff = elpd_diff_se, n_heldout = nrow(lpd_wide),
                           main_curve = main_curve)
fwrite(curve_choice, table_path("curve_choice.csv"))
print(curve_choice)
} else {
  main_curve <- names(curves)[1]
}

# ------------------------------------------------------------------------------
# 6. Parameters (both curves) and K by country
# ------------------------------------------------------------------------------
label_param <- function(name) {
  out <- fcase(
    name == "mu_k", "mean logit K (average covariates, allowed)",
    name == "s_rk", "SD region effects on logit K",
    name == "s_k", "SD country effects on logit K",
    name == "mu_lr", "mean log growth rate r (per year)",
    name == "s_r", "SD log growth rate",
    name == "mu_lm", "mean log midpoint m (years after start)",
    name == "s_m", "SD log midpoint",
    name == "rho" & setting$rho_fixed > 0, "AR(1) autocorrelation (not used: fixed)",
    name == "rho", "AR(1) autocorrelation", name == "s_eta", "AR(1) innovation SD",
    name == "delta", "Eurobarometer offset (logit)",
    name == "gamma.1", "age effect: min age < 15 vs 15+",
    name == "gamma.2", "age effect: min age 16-17 vs 15+",
    name == "gamma.3", "age effect: min age 18+ vs 15+",
    default = NA_character_)
  is_beta <- grepl("^beta\\.", name)
  out[is_beta] <- beta_labels[as.integer(sub("beta\\.", "", name[is_beta]))]
  out
}
params <- rbindlist(lapply(names(curves), function(cv) {
  s <- diags[[paste0(cv, "_main")]]$summary
  s <- s[grepl("^(mu_|s_|rho$|delta$|gamma\\.|beta\\.)", name)]
  s[, `:=`(curve = cv, label = label_param(name))][]
}))
params <- params[!is.na(label)]
fwrite(params, table_path("parameters.csv"))
print(params[curve == main_curve, .(label, Mean, `5%`, `95%`, R_hat, ESS_bulk)])

K_main <- diags[[paste0(main_curve, "_main")]]$summary[grepl("^K\\.", name)]
K_main[, c_idx := as.integer(sub("K\\.", "", name))]
K_main <- merge(cov[, .(c_idx, iso, region_who, legal_status, data_tier, n_obs_nvp)],
                K_main[, .(c_idx, K_median = `50%` * 100, K_p5 = `5%` * 100,
                           K_p95 = `95%` * 100)], by = "c_idx")
fwrite(K_main[, -"c_idx"], table_path("K_by_country.csv"))

# ------------------------------------------------------------------------------
# 7. Reconstructed trajectories (start year - 2027)
# ------------------------------------------------------------------------------
summarise_trajectories <- function(f) {
  d <- read_draws(f, columns = "^p\\.")
  long <- draws_matrix_long(d, "p")
  setnames(long, c("i", "j", "value"), c("c_idx", "s_idx", "p"))
  long <- merge(long, cov[, .(c_idx, iso, start_year)], by = "c_idx")
  long[, year := start_year + s_idx - 1L]
  # Keep only the period of interest: start year to 2027.
  long <- long[year <= year_last]
  long[, c("c_idx", "s_idx", "start_year") := NULL]
  long[]
}
make_summary <- function(long) {
  tr <- long[, .(prv_median = median(p) * 100,
                 prv_lo95 = quantile(p, 0.025) * 100,
                 prv_hi95 = quantile(p, 0.975) * 100,
                 prv_lo80 = quantile(p, 0.10) * 100,
                 prv_hi80 = quantile(p, 0.90) * 100), by = .(iso, year)]
  tr <- merge(tr, cov[, .(iso, start_year, region_who, legal_status, n_obs_nvp,
                          last_obs_year_nvp, data_tier)], by = "iso")
  tr[, extrapolated := is.na(last_obs_year_nvp) | year > last_obs_year_nvp]
  setorder(tr, iso, year)
  tr[]
}
long_main <- summarise_trajectories(files[[paste0(main_curve, "_main")]])
stopifnot(long_main[, uniqueN(iso)] == 174L, !anyNA(long_main$p),
          long_main[, .(n = uniqueN(year)), by = iso][, all(n >= 2027 - 2014 + 1)])
traj_main <- make_summary(long_main)
traj_main[, `:=`(curve = main_curve, variant = variant)]
fwrite(traj_main, path_out_traj)
saveRDS(long_main[, .(iso, year, draw = .draw_id, p)], path_out_draws, compress = "xz")

if (is_main) {
  traj_alt <- make_summary(summarise_trajectories(files[[paste0(alt_curve, "_main")]]))
  traj_alt[, curve := alt_curve]
  fwrite(traj_alt, path_out_traj_alt)
}

cat("\nNVP 2027, countries with 3+ points (median %, 95% interval):\n")
print(traj_main[year == 2027 & data_tier == "3+ points",
                .(iso, prv_median, prv_lo95, prv_hi95, last_obs_year_nvp)])
