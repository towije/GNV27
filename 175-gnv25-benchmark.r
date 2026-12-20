# ------------------------------------------------------------------------------
# Predictive performance: Bayesian model vs the GNV25 method and simple
# benchmarks, on identical training and validation sets
# Created by: Tomasz Jerzyński
# Date: 2026-12-18
#
# Purpose
#   Reviewer comment 8: a more sophisticated model is not necessarily more
#   accurate. The held-out records of the three validation designs of 070 and
#   105 (last-year hold-out, country-blocked cross-validation, thinning to one
#   record) are predicted, from exactly the same training records, by
#     - the main model (predictions taken from tab/105-validation_records.csv);
#     - the GNV25 method (Jerzyński, Mzhavanadze, Stimson 2026, Global
#       Epidemiology 11:100257), as far as it can be reproduced:
#         Stage 1, countries without training records: deterministic
#           stratified group-mean imputation of the latest training value of
#           every training country, in the GNV25 order of strata:
#           WBG x UNR x SALE, WBG x SALE, UNR x SALE, WBG x UNR, SALE
#           (WBG: World Bank income group; UNR: UN subregion; SALE: legal
#           status of NVP sales);
#         Stage 2, projection to the target year: GNV25 multiplied the base
#           prevalence by the ratio of inflation-adjusted national vaping
#           market size (target year / base year). These market data are not
#           available in this project, so the ratio is set to 1 (the base
#           value is carried forward). This is the part of GNV25 that cannot
#           be reproduced; the result benchmarks the GNV25 imputation, not its
#           market-based projection;
#     - simple benchmarks: the median of training records of the same WHO
#       region within +-2 years (from 105), and the latest training value of
#       the country carried forward (designs where the country keeps records).
#   Metrics per design: mean error, mean absolute error (pp), MAE weighted by
#   population 15+, and the share of records where the model is closer.
#   Benchmarks give point predictions only, so coverage and log predictive
#   density are reported for the model alone (in 105).
#
# Inputs
#   tab/105-validation_records.csv            105 (held-out records, model
#                                             predictions, regional benchmark)
#   data/derived/validation/cv_folds.csv      105 (folds, kept record)
#   data/derived/panel_observations.csv       030
#   data/derived/country_covariates.csv       050 (income group, legal status)
#
# Outputs
#   tab/175-benchmark_records.csv   one row per held-out record and method
#   tab/175-benchmark_summary.csv   metrics by design and method
#   tab/175-gnv25_imputation_log.csv  stratum used for every imputed country
#
# Dependencies: R packages data.table, countrycode.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
library(countrycode)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------
path_records <- "tab/105-validation_records.csv"
path_folds   <- "data/derived/validation/cv_folds.csv"
path_obs     <- "data/derived/panel_observations.csv"
path_cov     <- "data/derived/country_covariates.csv"

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
rec <- fread(path_records)
folds <- fread(path_folds)
obs <- fread(path_obs)[product == "NVP", .(iso, year, id, prv)]
cov <- fread(path_cov, select = c("iso", "income_wb", "legal_status"))
# UN subregion (M49); Taiwan is not in M49 and is assigned Eastern Asia.
cov[, unr := countrycode(iso, "iso3c", "un.regionsub.name", warn = FALSE)]
cov[iso == "TWN", unr := "Eastern Asia"]
stopifnot(!anyNA(cov), nrow(cov) == 174L,
          setequal(unique(rec$scheme), c("last_year", "country_fold", "thin1")),
          all(rec$id %in% obs$id), all(obs$iso %in% cov$iso))
# Only the main model's runs (the k_sd setting of the main model).
rec <- rec[grepl("ksd-single$", run)]
stopifnot(rec[, .N, by = scheme][, sum(N)] == 40L + 286L + 197L)

# ------------------------------------------------------------------------------
# 2. Training set of every run
# ------------------------------------------------------------------------------
# last_year: countries with >= 3 records lose their latest year (070).
# country_fold: all records of the fold's countries are held out.
# thin1: fold countries with >= 2 records keep only the kept record (105).
training_set <- function(scheme, k) {
  o <- copy(obs)
  if (scheme == "last_year") {
    o[, held := .N >= 3L & year == max(year), by = iso]
    return(o[held == FALSE, .(iso, year, id, prv)])
  }
  fold_iso <- folds[fold == k, iso]
  if (scheme == "country_fold") return(o[!iso %in% fold_iso])
  keep <- folds[fold == k & !is.na(keep_id), .(iso, keep_id)]
  o[!(iso %in% keep$iso & !id %in% keep$keep_id)]
}
# The last_year rule must reproduce the held-out set of 070.
o_chk <- training_set("last_year")
stopifnot(setequal(setdiff(obs$id, o_chk$id), rec[scheme == "last_year", id]))

# ------------------------------------------------------------------------------
# 3. GNV25 Stage 1: stratified group-mean imputation
# ------------------------------------------------------------------------------
strata <- list(c("income_wb", "unr", "legal_status"), c("income_wb", "legal_status"),
               c("unr", "legal_status"), c("income_wb", "unr"), "legal_status")
gnv25_predict <- function(train, targets) {
  # Base value of every training country: its latest training record (mean
  # if a year has more than one record).
  base <- train[, .SD[year == max(year)], by = iso][, .(base_prv = mean(prv)), by = iso]
  base <- merge(base, cov, by = "iso")
  out <- merge(data.table(iso = unique(targets)), cov, by = "iso")
  out[, `:=`(gnv25_pred = NA_real_, gnv25_stratum = NA_character_)]
  # Countries with own training data: their base value (Stage 2 ratio = 1).
  own <- out$iso %in% base$iso
  out[own, `:=`(gnv25_pred = base$base_prv[match(iso, base$iso)], gnv25_stratum = "own data")]
  for (s in strata) {
    means <- base[, .(m = mean(base_prv)), by = s]
    todo <- out[is.na(gnv25_pred)]
    if (!nrow(todo)) break
    hit <- merge(todo[, c("iso", s), with = FALSE], means, by = s)
    out[hit, on = "iso", `:=`(gnv25_pred = i.m, gnv25_stratum = paste(s, collapse = " x "))]
  }
  stopifnot(!anyNA(out$gnv25_pred))
  out[, .(iso, gnv25_pred, gnv25_stratum)]
}

# ------------------------------------------------------------------------------
# 4. Predictions for every run
# ------------------------------------------------------------------------------
# One training set per run. In last_year the fold column is the country's
# cross-validation fold, not part of the design.
runs <- unique(rec[, .(run, scheme, fold = fifelse(scheme == "last_year", NA_integer_, fold))])
stopifnot(!anyDuplicated(runs$run))
pred <- rbindlist(lapply(seq_len(nrow(runs)), function(i) {
  r <- runs[i]
  train <- training_set(r$scheme, r$fold)
  held <- rec[run == r$run]
  stopifnot(!any(held$id %in% train$id))
  g <- gnv25_predict(train, held$iso)
  # Carry forward: latest training value of the country (none if the country
  # has no training record).
  cf <- train[, .SD[year == max(year)], by = iso][, .(carry_forward = mean(prv)), by = iso]
  h <- merge(held, g, by = "iso")
  merge(h, cf, by = "iso", all.x = TRUE)
}))
stopifnot(nrow(pred) == nrow(rec))
# In 105 the benchmark of the last_year and thin1 designs is the country's own
# training value (the same as carry_forward here); the regional median exists
# for country_fold only.
stopifnot(pred[scheme != "country_fold", isTRUE(all.equal(bench_pred, carry_forward))])
pred[scheme != "country_fold", bench_pred := NA_real_]
fwrite(unique(pred[, .(scheme, run, iso, gnv25_stratum)]), "tab/175-gnv25_imputation_log.csv")

long <- melt(pred, id.vars = c("scheme", "design", "run", "iso", "id", "year", "prv", "pop15",
                               "region_who", "income_wb", "data_tier"),
             measure.vars = c("pred_median", "gnv25_pred", "bench_pred", "carry_forward"),
             variable.name = "method", value.name = "prediction")
long[, method := factor(method, levels = c("pred_median", "gnv25_pred", "bench_pred", "carry_forward"),
                        labels = c("Bayesian model (median)", "GNV25 method (Stage 1; market ratio = 1)",
                                   "regional median +-2 years", "country's latest value carried forward"))]
long <- long[!is.na(prediction)]
long[, error_pp := prediction - prv]
fwrite(long, "tab/175-benchmark_records.csv")

# ------------------------------------------------------------------------------
# 5. Metrics
# ------------------------------------------------------------------------------
model_err <- long[method == "Bayesian model (median)", .(id, run, model_abs = abs(error_pp))]
long <- merge(long, model_err, by = c("id", "run"))
summary_tab <- long[, .(n = .N, countries = uniqueN(iso),
                        mean_error_pp = mean(error_pp),
                        mae_pp = mean(abs(error_pp)),
                        median_ae_pp = median(abs(error_pp)),
                        mae_pp_pop_weighted = weighted.mean(abs(error_pp), pop15),
                        share_model_closer = mean(model_abs < abs(error_pp))),
                    by = .(design, scheme, method)]
summary_tab[method == "Bayesian model (median)", share_model_closer := NA_real_]
setorder(summary_tab, scheme, method)
# Same metrics outside high-income countries (where the model under-covered).
summary_nhi <- long[income_wb != "High income",
                    .(n = .N, mae_pp = mean(abs(error_pp)),
                      share_model_closer = mean(model_abs < abs(error_pp))),
                    by = .(scheme, method)]
fwrite(merge(summary_tab, summary_nhi, by = c("scheme", "method"), all.x = TRUE,
             suffixes = c("", "_not_high_income")),
       "tab/175-benchmark_summary.csv")
print(summary_tab[, .(scheme, method, n, me = round(mean_error_pp, 2), mae = round(mae_pp, 2),
                      mae_pop = round(mae_pp_pop_weighted, 2),
                      model_closer = round(share_model_closer, 2))])
message("Written: tab/175-benchmark_records.csv, tab/175-benchmark_summary.csv, ",
        "tab/175-gnv25_imputation_log.csv")
