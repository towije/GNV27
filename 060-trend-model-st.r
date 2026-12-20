# ------------------------------------------------------------------------------
# Trend model for smoking tobacco (ST) prevalence, 2000-2027
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Step 4 of the SitRep 2027 plan (document "SitRep 2027 - podejście do
#   rekonstrukcji trendów ST i NVP do 2027"): reconstruct ST prevalence
#   (current use, both sexes, reference age 15+) for every panel country
#   from 2000 to 2027, with uncertainty intervals.
#
#   Model (stan/060-st_trend.stan), on the logit scale:
#     logit p[c,t] = a[c] + b[c] * (t - 2015)/10 + eta[c,t]
#     - a, b: country intercept and linear slope, partially pooled to WHO
#       region means (decision: region = WHO region, as for the WHO
#       estimates that make up 73% of the ST data);
#     - eta: stationary AR(1) deviation, so that short-term departures from
#       the linear trend are captured but extrapolation stays bounded.
#   WHO modelled estimates are harmonised to the latest WHO edition
#   (decisions 2026-12-03). Each WHO edition revises the whole series of a
#   country (in 8 countries by more than 5 pp: LBN, TLS, NRU, KGZ, VUT, PER,
#   IDN, MMR), so records from different editions are not repeated
#   measurements of one series:
#     - WHO records from the 2019, 2021 and 2024 editions and the World Bank
#       WDI records (PHL) are replaced by the 2025-edition value for the same
#       country and year (WHO GHO M_Est_smk_curr, with its 95% interval);
#       years between GHO years (2018; PHL 2001-2016) are interpolated
#       linearly on the logit scale, value and interval bounds alike;
#     - countries without a GHO series (BRB, DOM, ERI, NAM, YEM) keep their
#       original WHO records;
#     - the 2025-edition estimates for 2007, 2010 and 2015 are added as
#       observations where the country has no WHO record for that year, so
#       that 2007-2017 rests on WHO estimates and not on back-extrapolation.
#   Records in the source files stay unchanged; the swap is done here and
#   listed in tab/060-who_harmonisation.csv.
#   Observations: logit(prv) ~ Normal(logit p + age effect, sqrt(v + tau2))
#     - v: WHO modelled estimates -> variance from the 95% interval of the
#       edition used; surveys -> 1/(n_eff p (1-p)) with the
#       provisional n_eff (030), p floored at 0.5/n_eff;
#     - tau2 = 0.0085 (040, WHO~survey pairs with 2025-edition WHO values,
#       net of WHO model variance; decision 2026-12-03, before: 0.0152 from
#       the original editions);
#     - age effect: minimum age <15, 16-17 and 18+ relative to 15+, so the
#       reconstructed series is on the 15+ scale.
#
#   Validation: the latest year of data in every country with >= 3
#   observations is held out, the model is refitted, and the held-out values
#   are compared with their posterior predictive distribution (out-of-sample
#   extrapolation check: mostly 2024 predicted from data up to 2022). After
#   the harmonisation the training WHO values come from the same WHO model
#   run as the held-out 2024 value, so this check is optimistic for WHO.
#
# Inputs
#   data/derived/panel_observations.csv  030-analysis-panel.r
#   data/derived/panel_countries.csv     030-analysis-panel.r
#   data/derived/st_who_intervals.csv    035-who-st-estimates.r
#   data/derived/st_who_gho.csv          035-who-st-estimates.r (2025 edition)
#   data/derived/between_source_variance.csv  040-between-source-variance.r
#   data/derived/country_covariates.csv  050-country-covariates.r (WHO region)
#   stan/060-st_trend.stan
#
# Outputs
#   data/derived/st_trajectories.csv     country x year (2000-2027): posterior
#                                        median, 80% and 95% intervals of
#                                        true prevalence (%, 15+)
#   data/derived/st_trajectory_draws.rds 1000 posterior draws per country-year
#                                        (for population aggregates in 080)
#   tab/060-model_data_summary.csv       observations used / excluded
#   tab/060-who_harmonisation.csv        every WHO record replaced, kept or
#                                        added, with old and new values
#   tab/060-diagnostics.csv              convergence diagnostics (both fits)
#   tab/060-parameters.csv               posterior summaries, hyperparameters
#   tab/060-holdout_validation.csv       per held-out observation
#   tab/060-holdout_summary.csv          coverage and error summary
#
# Sensitivity variants (step 5)
#   `Rscript 060-trend-model-st.r` fits the main model (above).
#   `Rscript 060-trend-model-st.r variant=<name>` fits one variant (section
#   0a; run by 100-sensitivity-fits.r) without the validation fit; outputs in
#   data/derived/sensitivity/ named st_<variant>-*.csv and
#   st_<variant>_trajectories.csv / _trajectory_draws.rds. The main outputs
#   listed above are not touched.
#
# Dependencies: R packages data.table, jsonlite, parallel; CmdStan
#   (lib/cmdstan_helpers.r). Runtime: a few minutes (two fits, 4 chains).
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
source("lib/cmdstan_helpers.r")
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_obs        <- "data/derived/panel_observations.csv"
path_countries  <- "data/derived/panel_countries.csv"
path_who_int    <- "data/derived/st_who_intervals.csv"
path_who_gho    <- "data/derived/st_who_gho.csv"
path_tau2       <- "data/derived/between_source_variance.csv"
path_covariates <- "data/derived/country_covariates.csv"
path_stan       <- "stan/060-st_trend.stan"

# Since 2026-12-18 the main ST series are the WHO 2025-edition estimates
# (065-st-who-trajectories.r writes data/derived/st_trajectories.csv); this
# model is a sensitivity analysis and its main fit is written as st_model_*.
path_out_traj   <- "data/derived/st_model_trajectories.csv"
path_out_draws  <- "data/derived/st_model_trajectory_draws.rds"
dir_tables      <- "tab"
# Raw CmdStan output is large and fully reproducible: keep it out of Dropbox.
dir_stan_out    <- file.path(tempdir(), "cmdstan-060")

year_first  <- 2000L     # first year of the grid; earlier data are excluded
year_last   <- 2027L     # target year of the extrapolation
year_centre <- 2015L     # centring year of the linear trend
gho_years_added <- c(2007L, 2010L, 2015L)  # 2025-edition years added

# ------------------------------------------------------------------------------
# 0a. Variant (step 5). Each variant changes one thing relative to the main
#     model:
#   neff_x0.5, neff_x2  provisional n_eff of every survey halved / doubled
#                       (SitRep "Niepewność", decision 3); WHO variances and
#                       tau2 unchanged
#   tau2_original       tau2 = 0.0152, estimated in 040 on WHO~survey pairs
#                       with the WHO values of their original editions (the
#                       main value, 0.0085, uses 2025-edition values)
#   Reviewer comment 5 (2026-12-18): annual WHO estimates of a country come
#   from one WHO model run and are not independent observations.
#   who_var_inflate     variance of every WHO record multiplied by the number
#                       of WHO records of the country: the whole WHO series
#                       of a country carries the information of one
#                       estimate (correlation 1, the upper bound)
#   who_thin5           only WHO records from years divisible by 5 (2000,
#                       2005, ..., 2025) are kept
# ------------------------------------------------------------------------------
variant_settings <- list(
  main         = list(),
  neff_x0.5    = list(neff_multiplier = 0.5),
  neff_x2      = list(neff_multiplier = 2),
  tau2_original = list(tau2_column = "tau2_original_who_editions"),
  who_var_inflate = list(who_var_inflate = TRUE),
  who_thin5     = list(who_thin5 = TRUE)
)
args <- commandArgs(trailingOnly = TRUE)
variant <- if (length(args)) sub("^variant=", "", args[1]) else "main"
if (!variant %in% names(variant_settings)) stop("Unknown variant: ", variant)
setting <- modifyList(list(neff_multiplier = 1, tau2_column = "tau2",
                           who_var_inflate = FALSE, who_thin5 = FALSE),
                      variant_settings[[variant]])
is_main <- variant == "main"
dir_sensitivity <- "data/derived/sensitivity"
if (!is_main) {
  dir.create(dir_sensitivity, showWarnings = FALSE, recursive = TRUE)
  path_out_traj  <- file.path(dir_sensitivity, sprintf("st_%s_trajectories.csv", variant))
  path_out_draws <- file.path(dir_sensitivity, sprintf("st_%s_trajectory_draws.rds", variant))
  dir_stan_out   <- file.path(tempdir(), paste0("cmdstan-060-", variant))
}
# Output table path: tab/060-<name> (main) or sensitivity/st_<variant>-<name>.
table_path <- function(name) {
  if (is_main) file.path(dir_tables, paste0("060-", name))
  else file.path(dir_sensitivity, sprintf("st_%s-%s", variant, name))
}
message("ST model, variant: ", variant)
seed        <- 20261203L
n_chains    <- 4L
n_warmup    <- 1000L
n_sampling  <- 2000L     # per chain; thinned by 8 -> 1000 draws in total
n_thin      <- 8L        # (2000 iterations: the AR(1) innovations of ST are
                         # weakly identified, s_eta ~ 0.01, and need longer
                         # chains for R-hat < 1.01)

# ------------------------------------------------------------------------------
# 1. Load inputs and check keys
# ------------------------------------------------------------------------------
obs <- fread(path_obs)[product == "ST"]
countries <- fread(path_countries)
covariates <- fread(path_covariates, select = c("iso", "region_who"))
who_int <- fread(path_who_int)[origin == "panel"]
gho <- fread(path_who_gho)[, .(iso, year, prv, prv_lo, prv_hi)]
tau2_tab <- fread(path_tau2)
tau2_st <- tau2_tab[product == "ST", get(setting$tau2_column)]

stopifnot(nrow(obs) == 831L,                 # SitRep profile: 831 ST records
          nrow(countries) == 174L, !anyDuplicated(countries$iso),
          setequal(countries$iso, covariates$iso),
          !anyNA(covariates$region_who),
          length(tau2_st) == 1L, !anyDuplicated(who_int$id),
          !anyDuplicated(gho, by = c("iso", "year")), gho[, all(prv_lo > 0)])

# ------------------------------------------------------------------------------
# 2. Observation-level data
# ------------------------------------------------------------------------------
# 2a. Restrict to the modelling window. The panel holds a few long historical
#     series (one record per year back to 1973); a linear logit trend fitted
#     over 50 years would be dominated by them, and the target period starts
#     at the earliest NVP start year (2004). Records before 2000 are dropped.
n_before_window <- obs[year < year_first, .N]
iso_before_window <- obs[year < year_first, paste(unique(iso), collapse = ", ")]
obs <- obs[year >= year_first]

# 2b. Harmonise WHO modelled estimates to the 2025 edition (see header).
obs <- merge(obs, who_int[, .(id, edition, se_logit_who = se_logit)], by = "id", all.x = TRUE)
stopifnot(obs[source_type == "who_modelled" & is.na(edition), .N] == 0L,
          obs[source_type == "who_modelled", all(edition %in% c("2019", "2021", "2024", "2025", "WDI"))])

#     Annual 2025-edition series 2000-2025: GHO years as published, years in
#     between interpolated linearly on the logit scale (value and bounds).
gho_annual <- gho[year <= 2025L, {
  yy <- min(year):max(year)
  interp <- function(x) plogis(approx(year, qlogis(x / 100), xout = yy)$y) * 100
  .(year = yy, prv_gho = interp(prv), lo_gho = interp(prv_lo), hi_gho = interp(prv_hi),
    gho_published_year = yy %in% year)
}, by = iso]
gho_annual[, se_logit_gho := (qlogis(hi_gho / 100) - qlogis(lo_gho / 100)) / (2 * qnorm(0.975))]

#     Replace WHO records of older editions (and WDI) where a 2025-edition
#     value exists; keep them otherwise.
obs <- merge(obs, gho_annual, by = c("iso", "year"), all.x = TRUE)
obs[, who_harmonisation := fcase(
  source_type != "who_modelled", NA_character_,
  edition == "2025", "2025 edition (unchanged)",
  !is.na(prv_gho) & gho_published_year, "replaced: 2025 edition, published year",
  !is.na(prv_gho), "replaced: 2025 edition, interpolated year",
  default = "kept: no 2025-edition series")]
harmonisation_log <- obs[source_type == "who_modelled",
                         .(iso, year, id, edition, prv_original = prv,
                           prv_used = fifelse(grepl("^replaced", who_harmonisation), prv_gho, prv),
                           who_harmonisation)]
obs[grepl("^replaced", who_harmonisation), `:=`(prv = prv_gho, se_logit_who = se_logit_gho)]
# The 2025-edition records in the panel equal GHO 2024 (checked in 035/050).
stopifnot(obs[who_harmonisation == "2025 edition (unchanged)", all(abs(prv - prv_gho) < 0.05)])

#     Add the 2025-edition values for 2007, 2010 and 2015 where the country
#     has no WHO record for that year.
who_keys <- obs[source_type == "who_modelled", .(iso, year)]
added <- gho_annual[year %in% gho_years_added & iso %in% countries$iso][
  !who_keys, on = .(iso, year)]
added_obs <- added[, .(iso, year, prv = prv_gho, se_logit_who = se_logit_gho,
                       source_type = "who_modelled", age_min = 15L,
                       n_eff_provisional = NA_real_, id = NA_integer_,
                       edition = "2025 (GHO)",
                       who_harmonisation = "added: 2025 edition, published year")]
harmonisation_log <- rbind(harmonisation_log,
                           added_obs[, .(iso, year, id, edition, prv_original = NA_real_,
                                         prv_used = prv, who_harmonisation)])
obs <- rbind(obs[, names(added_obs), with = FALSE], added_obs)
stopifnot(!anyDuplicated(obs[source_type == "who_modelled"], by = c("iso", "year")))
setorder(harmonisation_log, iso, year)
fwrite(harmonisation_log, table_path("who_harmonisation.csv"))
print(harmonisation_log[, .(records = .N, countries = uniqueN(iso),
                            median_abs_change_pp = median(abs(prv_used - prv_original), na.rm = TRUE)),
                        by = who_harmonisation])

# 2c. Sampling variance on the logit scale.
#     WHO modelled estimates: SE from the 95% interval of the edition used.
stopifnot(obs[source_type == "who_modelled" & is.na(se_logit_who), .N] == 0L,
          obs[source_type != "who_modelled" & is.na(n_eff_provisional), .N] == 0L)
#     Surveys: binomial variance with the provisional n_eff; a prevalence of 0
#     is floored at 0.5/n_eff so the logit is finite (SitRep decision).
obs[, p := prv / 100]
obs[, n_eff := n_eff_provisional * setting$neff_multiplier]   # variant multiplier
obs[, p_floor := fifelse(source_type == "who_modelled", 0, 0.5 / n_eff)]
obs[, p_adj := pmin(pmax(p, p_floor), 1 - p_floor)]
stopifnot(obs[p_adj <= 0 | p_adj >= 1, .N] == 0L)
obs[, y := qlogis(p_adj)]
obs[, v := fifelse(source_type == "who_modelled", se_logit_who^2,
                   1 / (n_eff * p_adj * (1 - p_adj)))]
# Variants for the correlation of WHO estimates (section 0a).
if (setting$who_thin5) obs <- obs[source_type != "who_modelled" | year %% 5L == 0L]
if (setting$who_var_inflate) obs[source_type == "who_modelled", v := v * .N, by = iso]

# 2d. Minimum-age categories (reference: 15+, the WHO standard and the most
#     common value). Effects are estimated, not used to correct the data.
obs[, age_cat := fcase(age_min < 15L, "lt15",
                       age_min == 15L, "15",
                       age_min %in% 16:17, "16_17",
                       age_min >= 18L, "18plus")]
stopifnot(!anyNA(obs$age_cat))
age_levels <- c("lt15", "16_17", "18plus")

# 2e. Index countries, regions and years.
countries <- merge(countries[, .(iso, start_year)], covariates, by = "iso")
setorder(countries, iso)
countries[, c_idx := .I]
region_levels <- sort(unique(countries$region_who))
countries[, r_idx := match(region_who, region_levels)]
years <- year_first:year_last
obs <- merge(obs, countries[, .(iso, c_idx)], by = "iso")
obs[, t_idx := match(year, years)]
stopifnot(!anyNA(obs$c_idx), !anyNA(obs$t_idx))

# 2f. Hold-out set for validation: in countries with >= 3 observations in the
#     window, all observations from the latest year with data.
obs[, n_country := .N, by = iso]
obs[, holdout := n_country >= 3L & year == max(year), by = iso]

# Summary of the data used.
data_summary <- rbind(
  data.table(item = "ST records in panel", value = 831L),
  data.table(item = sprintf("excluded: year < %d (%s)", year_first, iso_before_window),
             value = n_before_window),
  harmonisation_log[, .(item = paste("WHO records:", who_harmonisation), value = .N),
                    by = who_harmonisation][, .(item, value)],
  data.table(item = "records used", value = nrow(obs)),
  data.table(item = "  of which WHO modelled", value = obs[source_type == "who_modelled", .N]),
  data.table(item = "  of which surveys", value = obs[source_type != "who_modelled", .N]),
  data.table(item = "countries with >= 1 record", value = uniqueN(obs$iso)),
  data.table(item = "countries without records (region-level prediction)",
             value = nrow(countries) - uniqueN(obs$iso)),
  data.table(item = "held-out records (validation fit)", value = obs[holdout == TRUE, .N]),
  data.table(item = "countries with held-out records", value = obs[holdout == TRUE, uniqueN(iso)])
)
fwrite(data_summary, table_path("model_data_summary.csv"))
print(data_summary)

# ------------------------------------------------------------------------------
# 3. Stan data and fits
# ------------------------------------------------------------------------------
age_matrix <- function(d) {
  m <- sapply(age_levels, function(l) as.numeric(d$age_cat == l))
  matrix(m, nrow = nrow(d), dimnames = NULL)
}
make_stan_data <- function(d_fit, d_ho) {
  list(
    N = jsonlite::unbox(nrow(d_fit)), C = jsonlite::unbox(nrow(countries)),
    R = jsonlite::unbox(length(region_levels)), T = jsonlite::unbox(length(years)),
    A = jsonlite::unbox(length(age_levels)),
    region = countries$r_idx,
    cc = d_fit$c_idx, tt = d_fit$t_idx, y = d_fit$y, v = d_fit$v,
    X_age = age_matrix(d_fit),
    tau2 = jsonlite::unbox(tau2_st),
    time = (years - year_centre) / 10,
    N_ho = jsonlite::unbox(nrow(d_ho)),
    cc_ho = d_ho$c_idx, tt_ho = d_ho$t_idx, y_ho = d_ho$y, v_ho = d_ho$v,
    X_age_ho = if (nrow(d_ho)) age_matrix(d_ho) else matrix(0, 0, length(age_levels))
  )
}

exe <- compile_stan(path_stan)
fit_args <- list(exe = exe, out_dir = dir_stan_out, chains = n_chains,
                 iter_warmup = n_warmup, iter_sampling = n_sampling,
                 thin = n_thin, seed = seed, adapt_delta = 0.95)

# 3a. Main fit: all observations.
files_main <- do.call(run_stan, c(fit_args, list(
  data_list = make_stan_data(obs, obs[0]), tag = "st_main")))
# 3b. Validation fit: held-out observations removed from the likelihood
#     (main model only).
if (is_main) {
  files_ho <- do.call(run_stan, c(fit_args, list(
    data_list = make_stan_data(obs[holdout == FALSE], obs[holdout == TRUE]),
    tag = "st_holdout")))
}

# 3c. Convergence diagnostics. Thresholds: R-hat < 1.01, bulk/tail ESS > 400 (substantive quantities),
#     no divergences, E-BFMI > 0.3.
diag_main <- diagnose_fit(files_main)
diagnostics <- cbind(fit = "main", diag_main$overview)
if (is_main) {
  diag_ho <- diagnose_fit(files_ho)
  diagnostics <- rbind(diagnostics, cbind(fit = "holdout", diag_ho$overview))
}
fwrite(diagnostics, table_path("diagnostics.csv"))
print(diagnostics)
if (any(diagnostics$max_rhat_substantive > 1.01 | diagnostics$divergences > 0)) {
  warning("Convergence problems: see ", table_path("diagnostics.csv"))
}

# ------------------------------------------------------------------------------
# 4. Posterior summaries of the hyperparameters
# ------------------------------------------------------------------------------
hyper <- diag_main$summary[grepl("^(mu_|s_|rho|gamma|L_c\\.2\\.1)", name)]
hyper[, label := fcase(
  name == "mu_a", "global mean intercept (logit, 2015)",
  name == "mu_b", "global mean slope (logit per decade)",
  name == "s_ra", "SD region intercepts", name == "s_rb", "SD region slopes",
  name == "s_c.1", "SD country intercepts", name == "s_c.2", "SD country slopes",
  name == "L_c.2.1", "correlation country intercept-slope",
  name == "rho", "AR(1) autocorrelation", name == "s_eta", "AR(1) innovation SD",
  name == "gamma.1", "age effect: min age < 15 vs 15+",
  name == "gamma.2", "age effect: min age 16-17 vs 15+",
  name == "gamma.3", "age effect: min age 18+ vs 15+",
  default = name)]
fwrite(hyper, table_path("parameters.csv"))
print(hyper[, .(label, Mean, `5%`, `95%`, R_hat, ESS_bulk)])

# ------------------------------------------------------------------------------
# 5. Out-of-sample validation (held-out latest year)
# ------------------------------------------------------------------------------
if (is_main) {
draws_ho <- read_draws(files_ho, columns = "^(y_ho_rep|log_lik_ho)\\.")
# Stan holds the held-out rows in the order they were passed (same order as
# obs[holdout == TRUE]); recover that order explicitly.
ho <- obs[holdout == TRUE]
rep_mat <- as.matrix(draws_ho[, grep("^y_ho_rep\\.", names(draws_ho)), with = FALSE])
ll_mat <- as.matrix(draws_ho[, grep("^log_lik_ho\\.", names(draws_ho)), with = FALSE])
stopifnot(ncol(rep_mat) == nrow(ho))
pred_pct <- plogis(rep_mat) * 100
ho[, `:=`(
  pred_median = apply(pred_pct, 2, median),
  pred_lo95 = apply(pred_pct, 2, quantile, 0.025),
  pred_hi95 = apply(pred_pct, 2, quantile, 0.975),
  pred_lo80 = apply(pred_pct, 2, quantile, 0.10),
  pred_hi80 = apply(pred_pct, 2, quantile, 0.90),
  # pointwise log predictive density: log mean exp over draws
  lpd = apply(ll_mat, 2, function(x) max(x) + log(mean(exp(x - max(x)))))
)]
ho[, `:=`(error_pp = pred_median - prv,
          in95 = prv >= pred_lo95 & prv <= pred_hi95,
          in80 = prv >= pred_lo80 & prv <= pred_hi80)]
# Years from the last training observation to the held-out year.
last_train <- obs[holdout == FALSE, .(last_train_year = max(year)), by = iso]
ho <- merge(ho, last_train, by = "iso", all.x = TRUE)
ho[, horizon := year - last_train_year]
fwrite(ho[, .(iso, year, source_type, prv, last_train_year, horizon,
              pred_median, pred_lo80, pred_hi80, pred_lo95, pred_hi95,
              error_pp, in80, in95, lpd)],
       table_path("holdout_validation.csv"))
ho_summary <- ho[, .(n = .N, countries = uniqueN(iso),
                     coverage80 = mean(in80), coverage95 = mean(in95),
                     mean_error_pp = mean(error_pp),
                     mean_abs_error_pp = mean(abs(error_pp)),
                     median_abs_error_pp = median(abs(error_pp)),
                     elpd = sum(lpd)),
                 by = .(group = fifelse(source_type == "who_modelled",
                                        "WHO modelled", "survey"))]
ho_summary <- rbind(ho_summary,
                    ho[, .(group = "all", n = .N, countries = uniqueN(iso),
                           coverage80 = mean(in80), coverage95 = mean(in95),
                           mean_error_pp = mean(error_pp),
                           mean_abs_error_pp = mean(abs(error_pp)),
                           median_abs_error_pp = median(abs(error_pp)),
                           elpd = sum(lpd))])
fwrite(ho_summary, table_path("holdout_summary.csv"))
print(ho_summary)
}

# ------------------------------------------------------------------------------
# 6. Reconstructed trajectories
# ------------------------------------------------------------------------------
draws_p <- read_draws(files_main, columns = "^p\\.")
p_long <- draws_matrix_long(draws_p, "p")
setnames(p_long, c("i", "j", "value"), c("c_idx", "t_idx", "p"))
p_long[, year := years[t_idx]]
p_long <- merge(p_long, countries[, .(c_idx, iso)], by = "c_idx")
stopifnot(p_long[, uniqueN(.draw_id)] == n_chains * n_sampling / n_thin,
          p_long[, uniqueN(iso)] == 174L, !anyNA(p_long$p))

traj <- p_long[, .(prv_median = median(p) * 100,
                   prv_lo95 = quantile(p, 0.025) * 100,
                   prv_hi95 = quantile(p, 0.975) * 100,
                   prv_lo80 = quantile(p, 0.10) * 100,
                   prv_hi80 = quantile(p, 0.90) * 100),
               by = .(iso, year)]
# Flag the period of interest (from the NVP start year) and the data support.
traj <- merge(traj, countries[, .(iso, start_year, region_who)], by = "iso")
traj[, in_target_period := year >= start_year]
n_obs_country <- obs[, .(n_obs_st = .N, last_obs_year_st = max(year)), by = iso]
traj <- merge(traj, n_obs_country, by = "iso", all.x = TRUE)
traj[is.na(n_obs_st), n_obs_st := 0L]
traj[, extrapolated := is.na(last_obs_year_st) | year > last_obs_year_st]
setorder(traj, iso, year)
fwrite(traj, path_out_traj)

saveRDS(p_long[, .(iso, year, draw = .draw_id, p)], path_out_draws, compress = "xz")

cat("\nST 2027 (median %, 95% interval), first 10 countries:\n")
print(traj[year == 2027][1:10, .(iso, prv_median, prv_lo95, prv_hi95, n_obs_st)])
