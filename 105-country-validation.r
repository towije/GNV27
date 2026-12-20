# ------------------------------------------------------------------------------
# Validation of the NVP model for countries with few or no data
# Created by: Tomasz Jerzyński
# Date: 2026-12-18
#
# Purpose
#   Response to a reviewer comment: 85 of 174 countries have no NVP record
#   and 36 have one, so their trajectories rest on the covariate model for
#   the saturation level K and on information borrowed from other countries.
#   The hold-out validation of 070 (latest year held out in countries with
#   >= 3 records) does not test this. This script adds three checks:
#
#   1. Country-blocked cross-validation (cv_country). The 89 countries with
#      NVP data are split into 10 folds, stratified by number of records and
#      WHO region. In each fold all NVP records of its countries are held
#      out and predicted from covariates, start year and shared parameters,
#      i.e. as for a country without data.
#   2. Thinning to one record (cv_thin1). Same folds; fold countries with
#      >= 2 records keep one randomly chosen record, and the records from
#      other years are predicted, i.e. as for a country with one record.
#   3. Population perspective.
#      a. Validation errors expressed as numbers of users (error x population
#         15+ of the country and year) and population-weighted MAE.
#      b. Share of the 2027 global NVP total from countries with 0, 1, 2 and
#         3+ records (main model, draw by draw).
#      c. Influence of the largest countries with data: the main model is
#         refitted without all records of one country at a time (CHN, IND,
#         USA, IDN; JPN since 2026-12-18) and the 2027 global total compared.
#      d. Covariate overlap: how far the countries without data lie outside
#         the covariate range of the countries that inform K (>= 2 records).
#
#   4. Country-effect SD of K (added 2026-12-18 after check 1 found 95%
#      coverage 0.84 outside high-income countries): both cross-validation
#      designs and the last-year hold-out are run with one SD ("single") and
#      with one SD per income group ("income", high income / other), and
#      compared under a rule fixed before fitting (section 5a).
#
#   Every fit uses the logistic main model of 070 with its sampler settings
#   (070 section 0a, variants cv_country, cv_thin1, drop_country, ksd_*).
#   Run names end in _ksd-<setting>.
#   Benchmarks without a model: cv_country - median of training records in
#   the same WHO region within +-2 years; cv_thin1 and the last-year hold-out
#   - the country's own kept / latest training value (persistence).
#
# Inputs
#   data/derived/panel_observations.csv   030
#   data/derived/country_covariates.csv   050
#   data/derived/population_wpp.csv       050
#   data/derived/nvp_trajectory_draws.rds 070 (main model)
#   tab/070-holdout_validation.csv        070 (last-year hold-out)
#   070-trend-model-nvp.r                 fits (called with variant=...)
#
# Outputs
#   data/derived/validation/cv_folds.csv  fold of each country with data and
#                                         the record kept in the thinning design
#   data/derived/validation/nvp_<run>-*   per-fit outputs of 070 (logs/ too)
#   tab/105-fit_log.csv                   status and run time of every fit
#   tab/105-diagnostics.csv               convergence diagnostics of every fit
#   tab/105-validation_records.csv        every held-out record, all designs
#   tab/105-validation_summary.csv        coverage and errors by design
#   tab/105-validation_by_group.csv       the same by region, data tier,
#                                         income group and horizon
#   tab/105-users_by_data_tier.csv        2027 users by number of records
#   tab/105-drop_country.csv              influence of the largest countries
#   tab/105-covariate_overlap.csv         covariate range check by region
#   tab/105-ksd_comparison.csv            single vs income-group SD of K
#   tab/105-ksd_decision.csv              the pre-specified rule, criterion by
#                                         criterion
#   fig/105-validation_observed_vs_predicted.png
#
# Dependencies: R packages data.table, ggplot2, parallel; CmdStan.
#   Runtime: 45 fits, about 2 hours on 8 cores (two fits at a time).
#   A fit whose output exists is skipped unless refresh_fits is TRUE.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
library(ggplot2)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_obs   <- "data/derived/panel_observations.csv"
path_cov   <- "data/derived/country_covariates.csv"
path_pop   <- "data/derived/population_wpp.csv"
path_draws <- "data/derived/nvp_trajectory_draws.rds"
path_ho070 <- "tab/070-holdout_validation.csv"
dir_val    <- "data/derived/validation"
dir_logs   <- file.path(dir_val, "logs")
path_folds <- file.path(dir_val, "cv_folds.csv")
dir_tables <- "tab"
dir_fig    <- "fig"
dir.create(dir_logs, showWarnings = FALSE, recursive = TRUE)

n_folds       <- 10L
seed_folds    <- 20261218L
drop_isos     <- c("CHN", "IND", "USA", "IDN", "JPN")  # largest populations with data; JPN added 2026-12-18 (reviewer comment 3: one record of uncertain definition)
refresh_fits  <- FALSE
parallel_runs <- 2L                             # each fit uses 4 cores
reference_age <- 15L                            # trajectories are on the 15+ scale
year_total    <- 2027L
bench_window  <- 2L                             # +- years, regional benchmark
# Country-effect SD of K in the main model (070 section 0, k_sd_groups); it
# is checked against tab/070-parameters.csv below. Both settings are
# cross-validated and compared (section 5a).
main_ksd      <- "single"
ksd_levels    <- c("single", "income")
alt_ksd       <- setdiff(ksd_levels, main_ksd)
dir_sens      <- "data/derived/sensitivity"
# `Rscript 105-country-validation.r compare_only` runs only the fits needed
# for section 5a and stops after it (used before the main model is chosen).
compare_only  <- "compare_only" %in% commandArgs(trailingOnly = TRUE)

# ------------------------------------------------------------------------------
# 1. Inputs and checks
# ------------------------------------------------------------------------------
obs <- fread(path_obs)[product == "NVP"]
cov <- fread(path_cov)
pop <- fread(path_pop)[age_from == reference_age, .(iso, year, pop15 = as.numeric(pop))]
# main_ksd must match the fitted main model: one s_k for "single", two for
# "income".
n_sk <- fread("tab/070-parameters.csv")[curve == "logistic" & grepl("^s_k\\.", name), .N]
stopifnot(n_sk == c(single = 1L, income = 2L)[[main_ksd]])
stopifnot(nrow(obs) == 286L, !anyDuplicated(obs$id), nrow(cov) == 174L,
          all(obs$iso %in% cov$iso), !anyDuplicated(pop[, .(iso, year)]),
          all(cov$iso %in% pop$iso), all(drop_isos %in% obs$iso))

# Number of NVP records per country and data tier (as in 070).
n_rec <- obs[, .(n_obs = .N), by = iso]
cov <- merge(cov, n_rec, by = "iso", all.x = TRUE)
cov[is.na(n_obs), n_obs := 0L]
cov[, data_tier := fcase(n_obs >= 3L, "3+ records", n_obs == 2L, "2 records",
                         n_obs == 1L, "1 record", default = "no data")]
tier_levels <- c("no data", "1 record", "2 records", "3+ records")
stopifnot(cov[n_obs == 0L, .N] == 85L, cov[n_obs == 1L, .N] == 36L)

# ------------------------------------------------------------------------------
# 2. Folds (fixed seed). Countries with data are ordered by data tier, WHO
#    region and a random number, and dealt to the folds in turn, so every
#    fold has a similar mix of tiers and regions. For the thinning design one
#    record is drawn at random in every country with >= 2 records.
# ------------------------------------------------------------------------------
set.seed(seed_folds)
folds <- cov[n_obs > 0L, .(iso, region_who, n_obs, data_tier)]
folds[, u := runif(.N)]
folds[, tier_order := match(data_tier, rev(tier_levels))]
setorder(folds, tier_order, region_who, u)
folds[, fold := (seq_len(.N) - 1L) %% n_folds + 1L]
keep_ids <- obs[iso %in% folds[n_obs >= 2L, iso],
                .(keep_id = id[sample.int(.N, 1L)]), by = iso]
folds <- merge(folds, keep_ids, by = "iso", all.x = TRUE)
folds[, c("u", "tier_order") := NULL]
setorder(folds, fold, iso)
stopifnot(nrow(folds) == 89L, folds[n_obs >= 2L, !anyNA(keep_id)],
          folds[, .(n2 = sum(n_obs >= 2L)), by = fold][, all(n2 >= 1L)])

# The folds file is written once; a later run must reproduce it (otherwise
# existing fits would belong to other folds).
if (file.exists(path_folds) && !refresh_fits) {
  old <- fread(path_folds)
  setorder(old, fold, iso)
  if (!isTRUE(all.equal(old[, .(iso, fold, keep_id)], folds[, .(iso, fold, keep_id)],
                        check.attributes = FALSE))) {
    stop("cv_folds.csv differs from the folds generated now: set refresh_fits = TRUE")
  }
}
fwrite(folds, path_folds)
print(folds[, .(countries = .N, `with >= 2 records` = sum(n_obs >= 2L),
                records = sum(n_obs)), by = fold])

# ------------------------------------------------------------------------------
# 3. Fits (070 with variant=...): 10 + 10 cross-validation folds for each
#    setting of the country-effect SD of K, the last-year hold-out of the
#    setting that is not the main model (sensitivity variant ksd_<alt>), and
#    one refit of the main model without each of the largest countries.
# ------------------------------------------------------------------------------
cv_jobs <- CJ(variant = c("cv_country", "cv_thin1"), fold = seq_len(n_folds), ksd = ksd_levels)
cv_jobs[, `:=`(arg = sprintf("fold=%d", fold),
               run = sprintf("%s_f%02d_ksd-%s", variant, fold, ksd))][, fold := NULL]
jobs <- rbind(
  data.table(variant = paste0("ksd_", alt_ksd), arg = "", ksd = alt_ksd,
             run = paste0("ksd_", alt_ksd)),
  data.table(variant = "drop_country", arg = paste0("iso=", drop_isos), ksd = main_ksd,
             run = sprintf("drop_%s_ksd-%s", drop_isos, main_ksd)),
  cv_jobs, use.names = TRUE)
jobs[, dir := fifelse(startsWith(variant, "ksd_"), dir_sens, dir_val)]
jobs[, output := file.path(dir, sprintf("nvp_%s-holdout_validation.csv", run))]
jobs[variant == "drop_country",
     output := file.path(dir_val, sprintf("nvp_%s_trajectory_draws.rds", run))]
jobs[, log := file.path(dir_logs, paste0(run, ".log"))]
if (compare_only) jobs <- jobs[variant != "drop_country"]

run_job <- function(i) {
  j <- jobs[i]
  if (!refresh_fits && file.exists(j$output)) {
    return(data.table(run = j$run, status = "skipped (exists)", minutes = NA_real_))
  }
  t0 <- Sys.time()
  args <- c("070-trend-model-nvp.r", paste0("variant=", j$variant), j$arg,
            paste0("ksd=", j$ksd))
  status <- system2("Rscript", args[nzchar(args)], stdout = j$log, stderr = j$log)
  data.table(run = j$run,
             status = if (identical(as.integer(status), 0L) && file.exists(j$output))
                        "ok" else paste("failed, see", j$log),
             minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}
fit_log <- rbindlist(parallel::mclapply(seq_len(nrow(jobs)), run_job,
                                        mc.cores = parallel_runs, mc.preschedule = FALSE))
fit_log[, finished := format(Sys.time(), "%Y-%m-%d %H:%M")]
fwrite(fit_log, file.path(dir_tables, "105-fit_log.csv"))
print(fit_log)
if (any(grepl("failed", fit_log$status))) stop("Some fits failed: see tab/105-fit_log.csv")

# Convergence diagnostics of every fit.
diagnostics <- rbindlist(lapply(seq_len(nrow(jobs)), function(i) {
  cbind(run = jobs$run[i], fread(file.path(jobs$dir[i], sprintf("nvp_%s-diagnostics.csv", jobs$run[i]))))
}), fill = TRUE)
fwrite(diagnostics, file.path(dir_tables, "105-diagnostics.csv"))
print(diagnostics[, .(run, divergences, max_rhat_substantive, min_ess_bulk_substantive)])

# ------------------------------------------------------------------------------
# 4. Held-out records of all designs, with benchmarks and numbers of users
# ------------------------------------------------------------------------------
read_val <- function(r) fread(file.path(dir_val, sprintf("nvp_%s-holdout_validation.csv", r)))
# All held-out records of one setting of the country-effect SD: the two
# cross-validation designs and the last-year hold-out (070 main model, or the
# sensitivity variant ksd_<setting> when the setting is not the main one).
read_setting <- function(k) {
  v <- rbindlist(lapply(jobs[startsWith(variant, "cv_") & ksd == k, run], read_val))
  path_ly <- if (k == main_ksd) path_ho070 else
    file.path(dir_sens, sprintf("nvp_ksd_%s-holdout_validation.csv", k))
  ly <- fread(path_ly)[curve == "logistic"]
  ly <- merge(ly, obs[, .(iso, year, source_type, prv, id, age_min)],
              by = c("iso", "year", "source_type", "prv"), all.x = TRUE)
  stopifnot(!anyNA(ly$id), !anyDuplicated(ly$id))
  ly[, `:=`(run = paste0("last_year_ksd-", k), scheme = "last_year")]
  rbind(v, ly, use.names = TRUE)[, ksd := k][]
}
val_by_ksd <- rbindlist(lapply(ksd_levels, read_setting))
val <- val_by_ksd[ksd == main_ksd][, ksd := NULL]
fold_of <- folds[, .(iso, fold)]
val <- merge(val, fold_of, by = "iso", all.x = TRUE)
stopifnot(val[scheme == "country_fold", .N] == 286L,        # every record once
          val[scheme == "country_fold", !anyDuplicated(id)],
          val[scheme == "thin1", !anyDuplicated(id)])

# Benchmark, country-blocked design: median of the training records (other
# folds) from the same WHO region within +-2 years; if fewer than 3, the
# same region in any year; if still fewer than 3, all regions within +-2
# years.
obs_reg <- merge(obs[, .(iso, year, prv)], cov[, .(iso, region_who)], by = "iso")
regional_benchmark <- function(k, region, yr) {
  train <- obs_reg[!iso %in% folds[fold == k, iso]]
  b <- train[region_who == region & abs(year - yr) <= bench_window, prv]
  if (length(b) < 3L) b <- train[region_who == region, prv]
  if (length(b) < 3L) b <- train[abs(year - yr) <= bench_window, prv]
  median(b)
}
val <- merge(val, cov[, .(iso, region_who, income_wb, n_obs, data_tier)], by = "iso")
val[scheme == "country_fold",
    bench_pred := mapply(regional_benchmark, fold, region_who, year)]
# Benchmark, thinning: the kept record's value (persistence).
keep_val <- merge(folds[!is.na(keep_id), .(iso, keep_id)],
                  obs[, .(keep_id = id, keep_prv = prv)], by = "keep_id")
val <- merge(val, keep_val[, .(iso, keep_prv)], by = "iso", all.x = TRUE)
val[scheme == "thin1", bench_pred := keep_prv]
# Benchmark, last-year hold-out: mean of the latest training year's records.
latest_train <- obs[, .(iso, year, prv)][
  unique(val[scheme == "last_year", .(iso, last_train_year)]),
  on = .(iso, year = last_train_year)][
  , .(last_prv = mean(prv)), by = iso]
val <- merge(val, latest_train, by = "iso", all.x = TRUE)
val[scheme == "last_year", bench_pred := last_prv]
val[, c("keep_prv", "last_prv") := NULL]
stopifnot(!anyNA(val$bench_pred))
val[, bench_error_pp := bench_pred - prv]

# Errors as numbers of users: error in prevalence x population 15+ of the
# country and year (the record's own minimum age is ignored here: the
# error is put on the 15+ scale of the trajectories).
val <- merge(val, pop, by = c("iso", "year"), all.x = TRUE)
stopifnot(!anyNA(val$pop15))
val[, error_users_m := error_pp / 100 * pop15 / 1e6]

# Groups for reporting.
val[, horizon_class := fcase(
  scheme != "thin1", NA_character_,
  horizon < 0L, "before the kept record",
  horizon <= 2L, "1-2 years after",
  horizon <= 5L, "3-5 years after",
  default = "6+ years after")]
scheme_labels <- c(last_year = "Last-year hold-out (070)",
                   country_fold = "Country-blocked CV (no records kept)",
                   thin1 = "Thinned to one record")
val[, design := factor(scheme_labels[scheme], levels = scheme_labels)]
setorder(val, design, iso, year, id)
fwrite(val[, .(design, scheme, run, fold, iso, region_who, income_wb, n_obs, data_tier,
               id, year, source_type, age_min, prv, last_train_year, horizon, horizon_class,
               pred_median, pred_lo80, pred_hi80, pred_lo95, pred_hi95, error_pp,
               in80, in95, lpd, bench_pred, bench_error_pp, pop15, error_users_m)],
       file.path(dir_tables, "105-validation_records.csv"))

# ------------------------------------------------------------------------------
# 5. Summaries
# ------------------------------------------------------------------------------
summarise_val <- function(d) d[, .(
  records = .N, countries = uniqueN(iso),
  coverage80 = mean(in80), coverage95 = mean(in95),
  mean_error_pp = mean(error_pp), mean_abs_error_pp = mean(abs(error_pp)),
  median_abs_error_pp = median(abs(error_pp)),
  bench_mean_abs_error_pp = mean(abs(bench_error_pp)),
  share_model_closer = mean(abs(error_pp) < abs(bench_error_pp)),
  median_width95_pp = median(pred_hi95 - pred_lo95),
  pop_weighted_mae_pp = sum(abs(error_pp) * pop15) / sum(pop15),
  sum_abs_error_users_m = sum(abs(error_users_m)),
  sum_error_users_m = sum(error_users_m))]

val_summary <- val[, summarise_val(.SD), by = design][order(design)]
fwrite(val_summary, file.path(dir_tables, "105-validation_summary.csv"))
print(val_summary)

summarise_by <- function(d, var, label) {
  out <- d[, summarise_val(.SD), by = c("design", var)]
  setnames(out, var, "level")
  out[, group := label][]
}
by_group <- rbind(
  summarise_by(val, "region_who", "WHO region"),
  summarise_by(val, "data_tier", "data tier"),
  summarise_by(val, "income_wb", "income group"),
  summarise_by(val[scheme == "thin1"], "horizon_class", "horizon"))
setorder(by_group, design, group, level)
fwrite(by_group, file.path(dir_tables, "105-validation_by_group.csv"))
print(by_group[group %in% c("WHO region", "data tier"),
               .(design, group, level, records, coverage95, mean_error_pp, mean_abs_error_pp)])

# Countries contributing most to the absolute error in users (cv_country).
top_users <- val[scheme == "country_fold",
                 .(records = .N, abs_error_users_m = sum(abs(error_users_m)),
                   mean_error_pp = mean(error_pp)), by = iso][
  order(-abs_error_users_m)][, share := abs_error_users_m / sum(abs_error_users_m)][]
cat("\nCountry-blocked CV: countries with the largest error in users\n")
print(top_users[1:10])

# ------------------------------------------------------------------------------
# 5a. Country-effect SD of K: one SD ("single") vs one per income group
#     ("income"). Rule fixed before fitting (SitRep decision 2026-12-18):
#     "income" is preferred if (1) in none of the three designs its log
#     predictive density is worse than that of "single" by more than 2
#     standard errors of the paired difference, and (2) in country-blocked
#     cross-validation its 95% coverage outside high-income countries is at
#     least 0.90.
# ------------------------------------------------------------------------------
vk <- merge(val_by_ksd, cov[, .(iso, income_wb)], by = "iso")
vk[, income_group := fifelse(income_wb == "High income", "high income", "other")]
ksd_metrics <- vk[, .(records = .N, countries = uniqueN(iso), elpd = sum(lpd),
                      coverage95 = mean(in95), coverage80 = mean(in80),
                      mean_abs_error_pp = mean(abs(error_pp)),
                      median_width95_pp = median(pred_hi95 - pred_lo95),
                      coverage95_high_income = mean(in95[income_group == "high income"]),
                      coverage95_other = mean(in95[income_group == "other"]),
                      width95_high_income = median((pred_hi95 - pred_lo95)[income_group == "high income"]),
                      width95_other = median((pred_hi95 - pred_lo95)[income_group == "other"])),
                  by = .(scheme, ksd)]
paired <- dcast(vk, scheme + id ~ ksd, value.var = "lpd")
stopifnot(!anyNA(paired$single), !anyNA(paired$income))
ksd_diff <- paired[, .(n = .N, elpd_diff_income_minus_single = sum(income - single),
                       se_diff = sd(income - single) * sqrt(.N)), by = scheme]
ksd_diff[, not_worse := elpd_diff_income_minus_single > -2 * se_diff]
ksd_comparison <- merge(ksd_metrics, ksd_diff, by = "scheme")
setorder(ksd_comparison, scheme, ksd)
fwrite(ksd_comparison, file.path(dir_tables, "105-ksd_comparison.csv"))
print(ksd_comparison[, .(scheme, ksd, elpd, coverage95, coverage95_high_income, coverage95_other,
                         mean_abs_error_pp, median_width95_pp, elpd_diff_income_minus_single,
                         se_diff)])
rule_elpd <- ksd_diff[, all(not_worse)]
rule_cov <- ksd_metrics[scheme == "country_fold" & ksd == "income", coverage95_other] >= 0.90
ksd_decision <- data.table(
  criterion = c("elpd not worse by > 2 SE in all three designs",
                "country-blocked 95% coverage outside high income >= 0.90",
                "income-group SD preferred"),
  met = c(rule_elpd, rule_cov, rule_elpd & rule_cov))
fwrite(ksd_decision, file.path(dir_tables, "105-ksd_decision.csv"))
print(ksd_decision)
if ((rule_elpd & rule_cov) != (main_ksd == "income")) {
  warning("The pre-specified rule prefers ksd = ", if (rule_elpd & rule_cov) "income" else "single",
          ", but the main model uses ", main_ksd, ": update 070 (k_sd_groups) and main_ksd here.")
}
if (compare_only) {
  message("compare_only: stopped after section 5a")
  quit(save = "no", status = 0)
}

# ------------------------------------------------------------------------------
# 6. Population perspective
# ------------------------------------------------------------------------------
# 6a. 2027 users by data tier, main model (summed within draws).
users_draws <- function(path) {
  d <- as.data.table(readRDS(path))[year == year_total]
  d <- merge(d, pop[year == year_total, .(iso, pop15)], by = "iso")
  stopifnot(d[, uniqueN(iso)] == 174L, !anyNA(d$pop15))
  d[, users := p * pop15 / 1e6][]
}
main_draws <- users_draws(path_draws)
main_draws <- merge(main_draws, cov[, .(iso, data_tier)], by = "iso")
tier_draws <- main_draws[, .(users = sum(users)), by = .(draw, data_tier)]
tier_draws[, share := users / sum(users), by = draw]
users_tier <- tier_draws[, .(users_m_median = median(users),
                             users_m_lo95 = quantile(users, 0.025),
                             users_m_hi95 = quantile(users, 0.975),
                             share_median = median(share),
                             share_lo95 = quantile(share, 0.025),
                             share_hi95 = quantile(share, 0.975)), by = data_tier]
users_tier <- merge(users_tier,
                    cov[, .(countries = .N), by = data_tier],
                    by = "data_tier")
users_tier <- merge(users_tier,
                    merge(cov[, .(iso, data_tier)], pop[year == year_total], by = "iso")[
                      , .(pop15_m = sum(pop15) / 1e6), by = data_tier], by = "data_tier")
users_tier[, data_tier := factor(data_tier, levels = tier_levels)]
setorder(users_tier, data_tier)
fwrite(users_tier, file.path(dir_tables, "105-users_by_data_tier.csv"))
print(users_tier)

# 6b. Influence of the largest countries: global 2027 total without all
#     records of one country, against the main model; the dropped country's
#     own 2027 prevalence and the prediction of its records.
total_main <- main_draws[, .(users = sum(users)), by = draw]
prv_main <- main_draws[, .(prv_main = median(p) * 100), by = iso]
drop_tab <- rbindlist(lapply(drop_isos, function(i) {
  d <- users_draws(file.path(dir_val, sprintf("nvp_drop_%s_ksd-%s_trajectory_draws.rds", i, main_ksd)))
  tot <- d[, .(users = sum(users)), by = draw]
  v <- read_val(sprintf("drop_%s_ksd-%s", i, main_ksd))
  data.table(
    iso = i, records_dropped = nrow(v),
    total_m_median = median(tot$users),
    total_m_lo95 = quantile(tot$users, 0.025), total_m_hi95 = quantile(tot$users, 0.975),
    change_vs_main_pct = 100 * (median(tot$users) / median(total_main$users) - 1),
    country_prv2027_main = prv_main[iso == i, prv_main],
    country_prv2027_dropped = d[iso == i, median(p) * 100],
    country_users2027_change_m = d[iso == i, median(users)] -
                                 main_draws[iso == i, median(users)],
    heldout_mean_error_pp = mean(v$error_pp), heldout_coverage95 = mean(v$in95))
}))
drop_tab <- rbind(data.table(iso = "none (main model)", records_dropped = 0L,
                             total_m_median = median(total_main$users),
                             total_m_lo95 = quantile(total_main$users, 0.025),
                             total_m_hi95 = quantile(total_main$users, 0.975),
                             change_vs_main_pct = 0),
                  drop_tab, fill = TRUE)
fwrite(drop_tab, file.path(dir_tables, "105-drop_country.csv"))
print(drop_tab)

# 6c. Covariate overlap. K is informed by countries with >= 2 records; for
#     every country without data: is each K covariate (log GNI Atlas, logit
#     ST in start year) inside the range of those countries, and how far is
#     it from the nearest of them (Euclidean distance in SD units of the 174
#     countries).
kcov <- c("log_gni_atlas", "logit_st_prv_start")
z <- scale(as.matrix(cov[, ..kcov]))
cov[, `:=`(z_gni = z[, 1], z_st = z[, 2])]
inform <- cov[n_obs >= 2L]
cov[, in_range := between(log_gni_atlas, min(inform$log_gni_atlas), max(inform$log_gni_atlas)) &
                  between(logit_st_prv_start, min(inform$logit_st_prv_start),
                          max(inform$logit_st_prv_start))]
cov[, nn_dist := sapply(seq_len(.N), function(k)
  min(sqrt((z_gni[k] - inform$z_gni)^2 + (z_st[k] - inform$z_st)^2)))]
# Reference: distance of each informing country to its nearest other one.
inform_nn <- sapply(seq_len(nrow(inform)), function(k)
  min(sqrt((inform$z_gni[k] - inform$z_gni[-k])^2 + (inform$z_st[k] - inform$z_st[-k])^2)))
nn_ref <- quantile(inform_nn, 0.9)
pop27 <- pop[year == year_total, .(iso, pop15)]
cov <- merge(cov, pop27, by = "iso")
overlap <- rbind(
  cov[n_obs == 0L, .(countries_no_data = .N,
                     informing_countries_in_region = NA_integer_,
                     out_of_range = sum(!in_range),
                     far_from_informing = sum(nn_dist > nn_ref),
                     median_nn_dist_sd = median(nn_dist),
                     pop15_m_no_data = sum(pop15) / 1e6), by = region_who],
  cov[n_obs == 0L, .(region_who = "All", countries_no_data = .N,
                     informing_countries_in_region = nrow(inform),
                     out_of_range = sum(!in_range),
                     far_from_informing = sum(nn_dist > nn_ref),
                     median_nn_dist_sd = median(nn_dist),
                     pop15_m_no_data = sum(pop15) / 1e6)])
overlap[region_who != "All", informing_countries_in_region :=
          sapply(region_who, function(r) inform[region_who == r, .N])]
overlap[, nn_dist_reference_p90 := nn_ref]
fwrite(overlap, file.path(dir_tables, "105-covariate_overlap.csv"))
print(overlap)

# ------------------------------------------------------------------------------
# 7. Figure: observed vs predicted for the three designs (log scales; the
#    three records of 0% are shown at 0.1%).
# ------------------------------------------------------------------------------
col_nvp <- "#257de0"          # as in 080 / 110
ink_secondary <- "#666666"
theme_sitrep <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.25),
        axis.text = element_text(colour = ink_secondary),
        axis.title = element_text(colour = ink_secondary),
        strip.text = element_text(face = "bold", hjust = 0),
        plot.title.position = "plot", legend.position = "none")
facet_lab <- val_summary[, .(design, lab = sprintf(
  "%s\n%d records, %d countries; 95%% coverage %.2f; MAE %.2f pp",
  design, records, countries, coverage95, mean_abs_error_pp))]
pd <- merge(val, facet_lab, by = "design")
pd[, lab := factor(lab, levels = facet_lab[order(design), lab])]
floor_pct <- 0.1
g <- ggplot(pd, aes(pmax(prv, floor_pct), pmax(pred_median, floor_pct))) +
  geom_abline(slope = 1, intercept = 0, colour = "#c2c2c2", linewidth = 0.4) +
  geom_linerange(aes(ymin = pmax(pred_lo95, floor_pct), ymax = pmax(pred_hi95, floor_pct)),
                 colour = col_nvp, alpha = 0.25, linewidth = 0.4) +
  geom_point(colour = col_nvp, size = 1.3, alpha = 0.8) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30)) +
  scale_y_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30)) +
  facet_wrap(~ lab, nrow = 1) +
  coord_equal() +
  labs(title = "NVP model: observed vs predicted prevalence of held-out records",
       subtitle = "Point: posterior predictive median; line: 95% predictive interval; grey line: perfect prediction; values below 0.1% shown at 0.1%",
       x = "Observed (%)", y = "Predicted (%)") +
  theme_sitrep
ggsave(file.path(dir_fig, "105-validation_observed_vs_predicted.png"), g,
       width = 11, height = 4.4, dpi = 150, bg = "white")
