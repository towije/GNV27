# ------------------------------------------------------------------------------
# Between-source variance of prevalence estimates
# Created by: Tomasz Jerzyński
# Date: 2026-12-02
#
# Purpose
#   Estimate the between-source variance component (tau^2, logit scale) that
#   is added to the sampling variance of every observation in the trend model
#   (SitRep document, section "Niepewność", decision 2). tau^2 captures the
#   disagreement between two different sources measuring the same country,
#   product and (nearly) the same year that sampling error does not explain:
#   differences in definition of current use, mode, age range, wording, etc.
#
# Method (summary; details in the comments of each section)
#   1. Pool the panel records and the same-year duplicates that
#      006-prv-dup-src.r removed (classified by 030).
#   2. Form all pairs of records of the same country and product that are at
#      most one year apart and come from *different sources*.
#   3. For a pair (i, j) with logit values y_i, y_j, sampling variances v_i,
#      v_j and time gap dt = year_j - year_i:
#          d = y_j - y_i ~ Normal(beta * dt, v_i + v_j + 2 * tau^2)
#      beta absorbs the average one-year change (product-specific). tau^2 is
#      estimated by maximum likelihood; 95% intervals come from a bootstrap
#      that resamples countries (pairs within a country are not independent).
#   4. WHO modelled estimates have no sampling variance; their variance is
#      the WHO model variance from the published 95% intervals (logit-scale
#      SE from 035-who-st-estimates.r; before 2026-12-03 v = 0 was used and
#      tau^2 contained half of the WHO model variance). Pairs with a WHO
#      estimate are still analysed separately (pair class who_vs_survey),
#      because WHO estimates are smoothed by a model and are not survey
#      results.
#   5. WHO edition (decision 2026-12-03). The ST trend model (060) uses WHO
#      values of the 2025 edition only. For the value carried to the model,
#      the WHO side of every used ST WHO~survey pair is therefore replaced by
#      the 2025-edition value for the same country and year (WHO GHO, years
#      between GHO years interpolated on the logit scale, as in 060), with
#      the variance from the 2025-edition interval (variant who2025_values).
#      The estimate from the original editions (variant main, 0.0152) is
#      kept in the output as tau2_original_who_editions.
#
# Inputs
#   data/derived/panel_observations.csv  030-analysis-panel.r
#   data/derived/duplicate_records.csv   030-analysis-panel.r
#   data/derived/st_who_intervals.csv    035-who-st-estimates.r (logit SE of
#                                        every WHO modelled record)
#   data/derived/st_who_gho.csv          035-who-st-estimates.r (WHO series,
#                                        2025 edition)
#
# Outputs
#   tab/040-candidate_pairs.csv     every pair within one year, with the
#                                   reason it is used or excluded
#   tab/040-pair_counts.csv         pairs, countries and records by group
#   tab/040-tau2_estimates.csv      tau^2 for every product x pair class x
#                                   variant (main + sensitivity)
#   data/derived/between_source_variance.csv
#                                   tau^2 chosen for the trend model, by
#                                   product
#   fig/040-pair_differences.png    logit differences of the pairs used
#
# Dependencies: R packages data.table, ggplot2.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
library(ggplot2)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_panel_obs  <- "data/derived/panel_observations.csv"
path_duplicates <- "data/derived/duplicate_records.csv"
path_who_intervals <- "data/derived/st_who_intervals.csv"
path_who_gho       <- "data/derived/st_who_gho.csv"

dir_derived <- "data/derived"
dir_tables  <- "tab"
dir_figures <- "fig"
for (d in c(dir_derived, dir_tables, dir_figures)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}
path_out_tau2 <- file.path(dir_derived, "between_source_variance.csv")

# Maximum distance in years between the two records of a pair ("the same or
# an adjacent year").
max_year_gap <- 1L

# Two records of the same year whose values agree after rounding to one
# decimal are treated as the same estimate published twice (e.g. a
# Eurobarometer value and the same value cited in the WHO 2025 report). Such
# pairs carry no information on between-source variance and would pull tau^2
# towards zero.
republished_digits <- 1L

# Records excluded from all pairs because the value is a data error rather
# than a disagreement between sources. Empty: the only case found (id 25731,
# LCA ST 2023, prv = 0.2) was confirmed as an error and is now removed from
# the panel by 030-analysis-panel.r (section 6). Kept as a hook for new cases.
suspected_data_errors <- character(0)

# Bootstrap over countries.
n_bootstrap <- 2000L
set.seed(20261202)

# ------------------------------------------------------------------------------
# 1. Record pool
# ------------------------------------------------------------------------------
panel_obs  <- fread(path_panel_obs)
duplicates <- fread(path_duplicates)
stopifnot(
  !anyDuplicated(panel_obs$id),
  !anyDuplicated(duplicates$id),
  # Ids of the duplicates are not in the panel, so pairs can be keyed on id.
  !any(duplicates$id %in% panel_obs$id),
  all(duplicates$kept_id %in% panel_obs$id)
)

# 1a. Minimum age of the duplicates. The removed file of 006 has no age_min.
#     It is read from the reference/comment text where the text states it
#     ("aged 15 years and older", "Cohort: 18+", "aged 18 and over", ...);
#     otherwise it stays NA. age_min is used only in a sensitivity variant
#     (pairs with the same known minimum age), so an NA only drops the pair
#     from that variant.
extract_age_min <- function(text) {
  pattern <- paste0(
    "(?i)(?:aged |cohort: |ages? )?(\\d{2})",
    "(?:\\+| years and (?:older|over)| and (?:older|over)|-\\d{2})"
  )
  m <- regmatches(text, regexpr(pattern, text, perl = TRUE))
  out <- rep(NA_integer_, length(text))
  hit <- grepl(pattern, text, perl = TRUE)
  out[hit] <- as.integer(sub(pattern, "\\1", m, perl = TRUE))
  # Ages outside 10-25 are not minimum ages of an adult survey (e.g. "65+").
  out[!is.na(out) & !out %between% c(10L, 25L)] <- NA_integer_
  out
}
duplicates[, age_min := extract_age_min(paste(references, comments))]
message("Duplicates with age_min read from text: ",
        duplicates[!is.na(age_min), .N], " of ", nrow(duplicates))

# 1b. Pool. `origin` records whether the record is in the panel or is a
#     same-year duplicate removed by 006.
pool_cols <- c("iso", "product", "nds", "year", "prv", "id", "age_min",
               "source_type", "source_channel", "n_eff_provisional",
               "references")
pool <- rbind(
  panel_obs[, ..pool_cols][, origin := "panel"],
  duplicates[, ..pool_cols][, origin := "duplicate_006"]
)
stopifnot(nrow(pool) == nrow(panel_obs) + nrow(duplicates),
          !anyDuplicated(pool$id))

# 1c. Logit value and sampling variance.
#     - prv = 0 (or 100) has no finite logit: the proportion is moved to
#       0.5 / n_eff from the boundary (SitRep decision). WHO modelled values
#       have no n_eff; none of them is 0, which is checked.
#     - Sampling variance of logit(p) by the delta method:
#       v = 1 / (n_eff * p * (1 - p)).
#     - WHO modelled estimates: v = se_logit^2 from the published WHO
#       interval (035-who-st-estimates.r; see header, point 4). Every WHO
#       record in the pool must have one.
who_intervals <- fread(path_who_intervals)[, .(id, se_logit_who = se_logit)]
pool <- merge(pool, who_intervals, by = "id", all.x = TRUE)
stopifnot(pool[source_type == "who_modelled" & (prv <= 0 | prv >= 100), .N] == 0L,
          pool[source_type != "who_modelled" & is.na(n_eff_provisional), .N] == 0L,
          pool[source_type == "who_modelled" & is.na(se_logit_who), .N] == 0L,
          all(who_intervals$id %in% pool$id))
pool[, p := prv / 100]
pool[, p_floor := fifelse(is.na(n_eff_provisional), 0, 0.5 / n_eff_provisional)]
pool[, p_adj := pmin(pmax(p, p_floor), 1 - p_floor)]
pool[, logit_p := qlogis(p_adj)]
pool[, v_sampling := fifelse(source_type == "who_modelled", se_logit_who^2,
                             1 / (n_eff_provisional * p_adj * (1 - p_adj)))]
pool[, is_zero := prv == 0]

# ------------------------------------------------------------------------------
# 2. Candidate pairs
# ------------------------------------------------------------------------------
# Self-join within country x product; keep each unordered pair once, ordered
# so that record "a" is the earlier one (ties: lower id). Then dt >= 0.
pairs <- pool[pool, on = .(iso, nds), allow.cartesian = TRUE, nomatch = NULL]
setnames(pairs,
         c(setdiff(names(pool), c("iso", "nds")),
           paste0("i.", setdiff(names(pool), c("iso", "nds")))),
         c(paste0(setdiff(names(pool), c("iso", "nds")), "_a"),
           paste0(setdiff(names(pool), c("iso", "nds")), "_b")))
pairs <- pairs[(year_a < year_b | (year_a == year_b & id_a < id_b)) &
                 year_b - year_a <= max_year_gap]
pairs[, product_b := NULL]
setnames(pairs, "product_a", "product")
pairs[, dt := year_b - year_a]
stopifnot(pairs[dt < 0 | dt > max_year_gap, .N] == 0L,
          !anyDuplicated(pairs[, .(id_a, id_b)]))

# 2a. Eligibility. A pair estimates between-source variance only if its two
#     records come from different sources. Rules, applied in order:
#     - who_revision: both are WHO modelled estimates (different report
#       editions revise each other; this is model revision, not survey
#       disagreement).
#     - same_series_adjacent_year: same source type, different years. In this
#       panel such pairs are almost always consecutive waves of one survey
#       series (ONS, SSB, NHIS, Eurobarometer ...), which measure annual
#       change plus sampling error, not between-source differences. Survey
#       series cannot be identified reliably from the free-text references,
#       so the source type is the operational definition of "same source"
#       for pairs from different years.
#     - same_estimate_republished: same year and values equal after rounding
#       (see section 0).
#     - suspected_data_error: a record listed in section 0 (checked first).
#     Everything else is used: different source types within one year, and
#     two different same-year records of the same type (two national surveys,
#     or two publications of one survey programme that disagree).
pairs[, same_type := source_type_a == source_type_b]
pairs[, exclusion := fcase(
  id_a %in% names(suspected_data_errors) |
    id_b %in% names(suspected_data_errors),                          "suspected_data_error",
  source_type_a == "who_modelled" & source_type_b == "who_modelled", "who_revision",
  same_type & dt > 0L,                                               "same_series_adjacent_year",
  dt == 0L & round(prv_a, republished_digits) ==
             round(prv_b, republished_digits),                       "same_estimate_republished",
  default =                                                          NA_character_
)]
pairs[, used := is.na(exclusion)]

# 2b. Pair class. Pairs with a WHO modelled estimate are kept apart: WHO
#     values are model-smoothed estimates, not survey results (see header).
pairs[, pair_class := fifelse(
  source_type_a == "who_modelled" | source_type_b == "who_modelled",
  "who_vs_survey", "survey_vs_survey")]
pairs[, source_combination := paste(pmin(source_type_a, source_type_b),
                                    pmax(source_type_a, source_type_b),
                                    sep = " ~ ")]

# 2c. Pair statistics. d is later minus earlier (for same-year pairs the sign
#     is arbitrary and the mean is 0 by construction of the model).
pairs[, d := logit_p_b - logit_p_a]
pairs[, v_pair := v_sampling_a + v_sampling_b]
pairs[, any_zero := is_zero_a | is_zero_b]
pairs[, same_age := !is.na(age_min_a) & !is.na(age_min_b) &
                    age_min_a == age_min_b]
pairs[, any_duplicate := origin_a == "duplicate_006" | origin_b == "duplicate_006"]
# Eurobarometer contrast: +1 if only record b is a Eurobarometer, -1 if only
# record a is, 0 otherwise. Used to estimate a systematic Eurobarometer
# offset (see variant net_of_eb_offset in section 4).
pairs[, eb_contrast := (source_type_b == "eurobarometer") -
                       (source_type_a == "eurobarometer")]

message("Candidate pairs within ", max_year_gap, " year: ", nrow(pairs),
        "; used: ", pairs[used == TRUE, .N])

# ------------------------------------------------------------------------------
# 3. Estimator
# ------------------------------------------------------------------------------
# Maximum likelihood for d ~ N(X gamma, v_pair + 2 * tau2), by profile
# likelihood: for a given tau2 the ML gamma is the weighted least-squares
# solution (weights 1 / variance), so only tau2 is searched, on [0, 100] over
# log(tau2 + 1e-8). This is stable when the estimate lies on the boundary
# tau2 = 0, which happens in some bootstrap samples.
# X holds the mean terms: dt (average one-year change, beta) and, in one
# variant, the Eurobarometer contrast. A column with no variation in the data
# (e.g. dt in a same-year-only set) is dropped and its coefficient is NA.
fit_tau2 <- function(d, v, X) {
  X <- as.matrix(X)
  keep <- apply(X, 2, function(col) any(col != 0))
  Xk <- X[, keep, drop = FALSE]
  gamma_given <- function(tau2) {
    if (ncol(Xk) == 0L) return(numeric(0))
    w <- 1 / (v + 2 * tau2)
    drop(solve(crossprod(Xk, w * Xk), crossprod(Xk, w * d)))
  }
  mean_given <- function(tau2) {
    if (ncol(Xk) == 0L) return(rep(0, length(d)))
    drop(Xk %*% gamma_given(tau2))
  }
  profile_nll <- function(log_tau2) {
    tau2 <- exp(log_tau2) - 1e-8
    -sum(dnorm(d, mean = mean_given(tau2), sd = sqrt(v + 2 * tau2), log = TRUE))
  }
  opt <- optimize(profile_nll, lower = log(1e-8), upper = log(100))
  tau2 <- max(exp(opt$minimum) - 1e-8, 0)
  gamma <- setNames(rep(NA_real_, ncol(X)), colnames(X))
  gamma[keep] <- gamma_given(tau2)
  list(tau2 = tau2, gamma = gamma, resid = d - mean_given(tau2))
}

# Robust check: method of moments on medians. For a normal variable,
# median(x^2) = 0.4549 * variance. Less sensitive to single discordant pairs.
robust_tau2 <- function(resid, v) {
  max((median(resid^2) / qchisq(0.5, 1) - median(v)) / 2, 0)
}

# Point estimate + country bootstrap for one set of pairs.
estimate_group <- function(pp, mean_terms) {
  if (nrow(pp) < 3L) return(NULL)
  est <- fit_tau2(pp$d, pp$v_pair, pp[, ..mean_terms])
  countries <- unique(pp$iso)
  by_country <- split(pp, by = "iso")
  boot <- vapply(seq_len(n_bootstrap), function(b) {
    draw <- rbindlist(by_country[sample(countries, replace = TRUE)])
    fit_tau2(draw$d, draw$v_pair, draw[, ..mean_terms])$tau2
  }, numeric(1))
  data.table(
    n_pairs       = nrow(pp),
    n_countries   = length(countries),
    n_same_year   = sum(pp$dt == 0L),
    beta_per_year = est$gamma[["dt"]],
    eb_offset     = if ("eb_contrast" %in% mean_terms)
                      est$gamma[["eb_contrast"]] else NA_real_,
    tau2          = est$tau2,
    tau2_lo95     = quantile(boot, 0.025, names = FALSE),
    tau2_hi95     = quantile(boot, 0.975, names = FALSE),
    tau2_robust   = robust_tau2(est$resid, pp$v_pair),
    mean_v_pair   = mean(pp$v_pair),
    rms_d         = sqrt(mean(pp$d^2))
  )
}

# ------------------------------------------------------------------------------
# 4. Estimates: main and sensitivity variants
# ------------------------------------------------------------------------------
# Variants (each applied to the used pairs):
#   main             all used pairs
#   same_year_only   dt = 0; no trend term needed
#   no_zero          pairs without a prv = 0 record (their logit depends on
#                    the floor)
#   same_age_min     both records with the same known minimum age (age
#                    differences are meant to be handled by the trend model)
#   panel_only       without the 006 duplicates
#   net_of_eb_offset all used pairs, with a systematic Eurobarometer offset
#                    in the mean (eb_offset: Eurobarometer minus other
#                    source, logit). tau2 is then the random part only; it
#                    applies if the trend model includes a Eurobarometer
#                    effect.
variants <- list(
  main           = quote(dt >= 0L),
  same_year_only = quote(dt == 0L),
  no_zero        = quote(any_zero == FALSE),
  same_age_min   = quote(same_age == TRUE),
  panel_only     = quote(any_duplicate == FALSE),
  net_of_eb_offset = quote(dt >= 0L)
)
used_pairs <- pairs[used == TRUE]
estimates <- rbindlist(lapply(names(variants), function(vn) {
  rbindlist(lapply(split(used_pairs[eval(variants[[vn]])],
                         by = c("product", "pair_class")), function(pp) {
    terms <- if (vn == "net_of_eb_offset") c("dt", "eb_contrast") else "dt"
    if (vn == "net_of_eb_offset" && all(pp$eb_contrast == 0)) return(NULL)
    res <- estimate_group(pp, terms)
    if (is.null(res)) return(NULL)
    cbind(data.table(product = pp$product[1], pair_class = pp$pair_class[1],
                     variant = vn), res)
  }))
}))
# 4b. Variant who2025_values (ST, WHO~survey pairs; see header, point 5).
#     Estimated after the other variants so that their bootstrap draws (one
#     random-number stream, seed above) are unchanged.
gho <- fread(path_who_gho)
gho_annual <- gho[year <= 2025L, {
  yy <- min(year):max(year)
  interp <- function(x) plogis(approx(year, qlogis(x / 100), xout = yy)$y) * 100
  .(year = yy, prv_gho = interp(prv), lo_gho = interp(prv_lo), hi_gho = interp(prv_hi))
}, by = iso]
gho_annual[, se_logit_gho := (qlogis(hi_gho / 100) - qlogis(lo_gho / 100)) / (2 * qnorm(0.975))]
st_who_pairs <- copy(used_pairs[product == "ST" & pair_class == "who_vs_survey"])
stopifnot(st_who_pairs[, all(xor(source_type_a == "who_modelled",
                                 source_type_b == "who_modelled"))])
for (side in c("a", "b")) {
  # Replace the WHO record of this side where a 2025-edition value exists.
  key <- st_who_pairs[, .(row = .I, iso, year = get(paste0("year_", side)),
                          is_who = get(paste0("source_type_", side)) == "who_modelled")]
  key <- merge(key, gho_annual, by = c("iso", "year"), all.x = TRUE, sort = FALSE)
  key <- key[order(row)]
  repl <- key$is_who & !is.na(key$prv_gho)
  st_who_pairs[repl, paste0("logit_p_", side) := qlogis(key$prv_gho[repl] / 100)]
  st_who_pairs[repl, paste0("v_sampling_", side) := key$se_logit_gho[repl]^2]
}
st_who_pairs[, `:=`(d = logit_p_b - logit_p_a, v_pair = v_sampling_a + v_sampling_b)]
estimates <- rbind(estimates, cbind(
  data.table(product = "ST", pair_class = "who_vs_survey", variant = "who2025_values"),
  estimate_group(st_who_pairs, "dt")), fill = TRUE)
# 4c. Training-set variants (NVP; decision 2026-12-18, reviewer comment 7).
#     The hold-out validation of 070 refits the model without the latest
#     year of every country with >= 3 NVP records. tau2 and the
#     Eurobarometer offset used in that refit must not be informed by the
#     held-out records, so they are re-estimated here without every pair
#     that has a record from a held-out country-year (panel record or 006
#     duplicate). Same hold-out rule as 070, section 3.
holdout_cy <- panel_obs[product == "NVP", .(n = .N, year_max = max(year)), by = iso][
  n >= 3L, .(iso, year = year_max)]
nvp_pairs <- used_pairs[product == "NVP" & pair_class == "survey_vs_survey"]
nvp_pairs[, in_holdout := paste(iso, year_a) %in% holdout_cy[, paste(iso, year)] |
                          paste(iso, year_b) %in% holdout_cy[, paste(iso, year)]]
message("NVP pairs with a held-out record (dropped in the training variants): ",
        nvp_pairs[in_holdout == TRUE, .N], " of ", nrow(nvp_pairs))
nvp_train <- nvp_pairs[in_holdout == FALSE]
estimates <- rbind(estimates,
  cbind(data.table(product = "NVP", pair_class = "survey_vs_survey", variant = "training"),
        estimate_group(nvp_train, "dt")),
  cbind(data.table(product = "NVP", pair_class = "survey_vs_survey",
                   variant = "net_of_eb_offset_training"),
        estimate_group(nvp_train, c("dt", "eb_contrast"))),
  fill = TRUE)
setorder(estimates, product, pair_class, variant)

# 4a. Interpretation helpers. tau on the logit scale and its size in
#     percentage points at a typical prevalence (5% for NVP, 20% for ST):
#     delta-method SD in pp = tau * p * (1 - p) * 100.
typical_p <- c(ST = 0.20, NVP = 0.05)
estimates[, tau := sqrt(tau2)]
estimates[, tau_pp_at_typical := tau * typical_p[product] *
                                   (1 - typical_p[product]) * 100]
estimates[, typical_prv_pct := typical_p[product] * 100]

print(estimates[, .(product, pair_class, variant, n_pairs, n_countries,
                    tau2 = round(tau2, 3), lo = round(tau2_lo95, 3),
                    hi = round(tau2_hi95, 3), robust = round(tau2_robust, 3),
                    beta = round(beta_per_year, 3),
                    eb = round(eb_offset, 3),
                    tau_pp = round(tau_pp_at_typical, 2))])

# ------------------------------------------------------------------------------
# 5. Value carried to the trend model
# ------------------------------------------------------------------------------
# The model needs one tau^2 per product. Rule:
#   - Use the product's own survey-vs-survey pairs (main variant) if they
#     cover at least `min_countries_for_own_estimate` countries. Pairs from
#     a few countries mostly reflect those countries' survey systems.
#   - Otherwise use the product's WHO-vs-survey pairs (main variant). Since
#     2026-12-03 the WHO model variance enters v (published intervals), so
#     this value is net of it.
# Result: NVP uses its survey pairs (26 countries); ST has survey pairs from
# 7 countries only and uses the WHO-vs-survey value.
# The Eurobarometer-adjusted tau^2 is stored alongside: it is the value to use
# if the trend model includes a Eurobarometer effect (decision for step 4).
min_countries_for_own_estimate <- 10L
pick <- function(prod) {
  main <- estimates[product == prod & variant == "main"]
  own <- main[pair_class == "survey_vs_survey"]
  use_own <- nrow(own) == 1L && own$n_countries >= min_countries_for_own_estimate
  chosen_class <- if (use_own) "survey_vs_survey" else "who_vs_survey"
  chosen <- main[pair_class == chosen_class]
  stopifnot(nrow(chosen) == 1L)
  # ST (WHO~survey pairs): the model value comes from the 2025-edition WHO
  # values (header, point 5); the original-edition value is kept alongside.
  original <- chosen$tau2
  who2025 <- estimates[product == prod & pair_class == chosen_class &
                         variant == "who2025_values"]
  if (!use_own && nrow(who2025) == 1L) {
    chosen <- copy(chosen)
    chosen[, c("tau2", "tau2_lo95", "tau2_hi95") :=
             who2025[, .(tau2, tau2_lo95, tau2_hi95)]]
  }
  net_eb <- estimates[product == prod & pair_class == chosen_class &
                        variant == "net_of_eb_offset"]
  # Training-set values for the hold-out refit of 070 (section 4c; NVP only).
  tr <- estimates[product == prod & pair_class == chosen_class & variant == "training"]
  tr_eb <- estimates[product == prod & pair_class == chosen_class &
                       variant == "net_of_eb_offset_training"]
  chosen[, .(
    product, pair_class, tau2, tau2_lo95, tau2_hi95, tau = sqrt(tau2),
    n_pairs, n_countries,
    tau2_net_of_eb_offset = if (nrow(net_eb)) net_eb$tau2 else NA_real_,
    eb_offset_logit       = if (nrow(net_eb)) net_eb$eb_offset else NA_real_,
    tau2_original_who_editions = if (!use_own) original else NA_real_,
    tau2_training               = if (nrow(tr)) tr$tau2 else NA_real_,
    tau2_net_of_eb_offset_training = if (nrow(tr_eb)) tr_eb$tau2 else NA_real_,
    eb_offset_logit_training    = if (nrow(tr_eb)) tr_eb$eb_offset else NA_real_,
    basis = if (use_own) "own survey_vs_survey pairs, main variant" else
      paste0("WHO_vs_survey pairs with WHO values of the 2025 edition (net of WHO ",
             "model variance): only ",
             if (nrow(own)) own$n_countries else 0L,
             " countries with survey_vs_survey pairs")
  )]
}
tau2_for_model <- rbindlist(lapply(c("ST", "NVP"), pick))
print(tau2_for_model)

# ------------------------------------------------------------------------------
# 6. Tables
# ------------------------------------------------------------------------------
# 6a. Pair counts by product, class, source combination and exclusion reason.
pair_counts <- pairs[, .(
  pairs     = .N,
  countries = uniqueN(iso),
  same_year = sum(dt == 0L)
), by = .(product, pair_class, source_combination,
          status = fifelse(used, "used", exclusion))]
setorder(pair_counts, product, status, pair_class, -pairs)

# 6b. Candidate pairs: one row per pair with both records and the decision.
candidate_pairs <- pairs[, .(
  iso, product, pair_class, status = fifelse(used, "used", exclusion),
  year_a, year_b, dt, prv_a, prv_b, source_type_a, source_type_b,
  source_channel_a, source_channel_b, origin_a, origin_b, age_min_a, age_min_b,
  d = round(d, 4), v_pair = signif(v_pair, 4), any_zero, id_a, id_b,
  reference_a = substr(references_a, 1, 150),
  reference_b = substr(references_b, 1, 150)
)]
setorder(candidate_pairs, product, iso, year_a, year_b)

# ------------------------------------------------------------------------------
# 7. Figure: logit differences of the used pairs
# ------------------------------------------------------------------------------
# One dot per used pair; x = difference on the logit scale (later minus
# earlier record, trend term removed), y = country. The grey band is the
# +/- 1.96 SD expected from the tau^2 chosen for the model in section 5
# (both records: sqrt(2 tau^2)); pairs far outside it are the discordant ones. Colour and
# shape both encode the pair class (identity never by colour alone).
plot_pairs <- merge(
  used_pairs,
  estimates[variant == "main", .(product, pair_class, beta_per_year, tau2)],
  by = c("product", "pair_class"))
plot_pairs[, d_detrended := d - fifelse(is.na(beta_per_year), 0,
                                        beta_per_year) * dt]
plot_pairs[, pair_class_label := factor(
  pair_class, levels = c("survey_vs_survey", "who_vs_survey"),
  labels = c("Survey vs survey", "WHO modelled vs survey"))]
plot_pairs[, product := factor(product, levels = c("ST", "NVP"))]
plot_pairs[, country_label := reorder(iso, d_detrended, FUN = median)]
bands <- tau2_for_model[, .(product = factor(product, levels = c("ST", "NVP")),
                            half_width = 1.96 * sqrt(2 * tau2))]

fig <- ggplot(plot_pairs, aes(x = d_detrended, y = country_label)) +
  geom_rect(data = bands, inherit.aes = FALSE,
            aes(xmin = -half_width, xmax = half_width, ymin = -Inf, ymax = Inf),
            fill = "grey92") +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_point(aes(colour = pair_class_label, shape = pair_class_label),
             size = 2.2, alpha = 0.85) +
  facet_wrap(~ product, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = c("Survey vs survey" = "#257de0",
                                 "WHO modelled vs survey" = "#f47230")) +
  scale_shape_manual(values = c("Survey vs survey" = 16,
                                "WHO modelled vs survey" = 17)) +
  labs(
    x = "Difference between the two sources (logit scale, trend removed)",
    y = NULL, colour = "Pair class", shape = "Pair class",
    title = "Disagreement between sources for the same country and year (±1 year)",
    subtitle = paste0("One point per pair. Grey band: ±1.96·√(2τ²) for the ",
                      "τ² carried to the trend model\n(ST: WHO modelled vs ",
                      "survey pairs; NVP: survey vs survey pairs).")
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 6.5))
ggsave(file.path(dir_figures, "040-pair_differences.png"), fig,
       width = 8, height = 9, dpi = 200, bg = "white")

# ------------------------------------------------------------------------------
# 8. Checks and output
# ------------------------------------------------------------------------------
stopifnot(
  # Every candidate pair has exactly one status.
  pairs[used == TRUE & !is.na(exclusion), .N] == 0L,
  # Used pairs: no WHO-WHO pair and no same-type pair across years.
  used_pairs[source_type_a == "who_modelled" & source_type_b == "who_modelled", .N] == 0L,
  used_pairs[same_type & dt > 0L, .N] == 0L,
  # Variances finite and positive where they enter the likelihood.
  used_pairs[!is.finite(d) | !is.finite(v_pair), .N] == 0L,
  all(estimates$tau2 >= 0),
  nrow(tau2_for_model) == 2L
)

fwrite(candidate_pairs, file.path(dir_tables, "040-candidate_pairs.csv"))
fwrite(pair_counts,     file.path(dir_tables, "040-pair_counts.csv"))
fwrite(estimates,       file.path(dir_tables, "040-tau2_estimates.csv"))
fwrite(tau2_for_model,  path_out_tau2)
message("Written: ", path_out_tau2, ", tab/040-*.csv (3 tables), ",
        "fig/040-pair_differences.png")
