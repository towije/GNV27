# ------------------------------------------------------------------------------
# Sensitivity analyses: comparison of the variants with the main model
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Step 5 of the SitRep 2027 plan. Compares the 2027 results of every
#   sensitivity variant (fitted by 100-sensitivity-fits.r) with the main ST
#   (060) and NVP (070) models:
#     - country level: 2027 posterior median and 95% interval, difference
#       from the main model, overall and in the group of countries the
#       variant targets (e.g. countries with a ban for no_legal);
#     - totals: users aged 15+ in 2027 in the 174 countries (draw by draw,
#       WPP 2024 population), and the population-weighted prevalence;
#     - key parameters and, for the NVP variants with a validation refit,
#       out-of-sample performance on the held-out latest observations.
#
#   Stability criteria (fixed before the variants were fitted). A variant
#   leaves the conclusions unchanged ("stable") when all three hold:
#     1. users 15+ in 2027 (posterior median) differ from the main model by
#        less than 10%;
#     2. the median over the 174 countries of |difference in the 2027
#        median| is below 0.5 pp (NVP) or 1 pp (ST);
#     3. in at least 95% of countries the main-model 2027 median lies inside
#        the variant's 95% interval.
#   Changes of 2026-12-18 (reviewer comments 4-7):
#     - ST: the main series are WHO 2025 (065); the variants of the ST model
#       are compared with the main fit of that model (060, st_model_*), and
#       the WHO series is shown as a comparison with the model ("who_2025");
#     - new NVP variants (eb_*, excl_def_uncertain, nonmono, prior_*,
#       start_*_nodata) and the prior predictive simulation;
#     - totals also for 2025 (comparison with the GNV25 estimate for 2025),
#       and the change of the total in millions next to the relative change:
#       the 10% criterion stays as pre-specified, but the magnitude is
#       reported, not only the classification.
#   The comparison of out-of-sample performance (log predictive density)
#   is valid only between fits with the same observation variance (same
#   tau2 and n_eff): main, no_legal, shape_free, persistent_dev,
#   ksd_income. For
#   no_eb_offset only coverage and errors are comparable.
#
# Inputs
#   data/derived/{st,nvp}_trajectories.csv, _trajectory_draws.rds   060, 070
#   data/derived/sensitivity/<product>_<variant>_trajectories.csv,
#     _trajectory_draws.rds, -parameters.csv, -holdout_summary.csv,
#     -diagnostics.csv                                              100
#   tab/060-parameters.csv, tab/070-parameters.csv,
#   tab/070-holdout_summary.csv                                     060, 070
#   tab/090-eb_offset_bootstrap.csv                                 090
#   data/derived/population_wpp.csv, country_covariates.csv         050
#   data/derived/panel_observations.csv                             030
#
# Outputs
#   tab/110-summary.csv               one row per product x variant: country
#                                     differences, totals, stability
#   tab/110-country_2027.csv          country x product x variant: 2027
#                                     median, 95% interval, main values
#   tab/110-users_2027.csv            users 15+ in 2027 by variant
#   tab/110-users_2025_2027.csv       users 15+ in 2025 and 2027 by variant,
#                                     change in % and in millions
#   tab/110-prior_predictive.csv      NVP implied by the priors alone
#   tab/110-key_parameters.csv        selected parameters by variant
#   tab/110-holdout_comparison.csv    NVP out-of-sample checks by variant
#   tab/110-diagnostics.csv           convergence of every variant fit
#   tab/110-largest_changes.csv       10 largest country changes per variant
#   fig/110-users_2027_by_variant.png users 15+ in 2027, main and variants
#   fig/110-nvp_country_2027_vs_main.png  country 2027 medians, variant vs
#                                     main (NVP)
#   fig/110-st_country_2027_vs_main.png   same for ST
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
dir_sens    <- "data/derived/sensitivity"
dir_tables  <- "tab"
dir_figures <- "fig"
year_target <- 2027L
years_users <- c(2025L, 2027L)   # totals reported for both years
reference_age <- 15L
col_product <- c(ST = "#257de0", NVP = "#f47230")   # as in 080
ink_secondary <- "#666666"

# Stability thresholds (see header).
thr_total_rel   <- 0.10
thr_country_pp  <- c(NVP = 0.5, ST = 1)
thr_inside_share <- 0.95

variants <- rbind(
  data.table(product = "ST", variant = c("neff_x0.5", "neff_x2", "tau2_original",
                                         "who_var_inflate", "who_thin5", "who_2025")),
  data.table(product = "NVP", variant = c("neff_x0.5", "neff_x2", "no_legal", "no_eb_offset",
                                          "eb_informative", "eb_off_tau2main", "eb_on_tau2wide",
                                          "excl_def_uncertain",
                                          "gompertz", "nonmono", "shape_free", "persistent_dev",
                                          "prior_k_lo", "prior_k_hi", "prior_r_lo", "prior_r_hi",
                                          "prior_mid_early", "prior_mid_late",
                                          "start_m2_nodata", "start_p2_nodata",
                                          "ksd_income", "chains8"))
)
variant_labels <- c(
  neff_x0.5 = "n_eff x 0.5", neff_x2 = "n_eff x 2",
  tau2_original = "tau2 0.0152 (original WHO editions)",
  no_legal = "no legal status", no_eb_offset = "no Eurobarometer offset (tau2 0.174)",
  gompertz = "Gompertz curve", shape_free = "freer growth rate / midpoint",
  persistent_dev = "persistent deviations (rho = 0.95)",
  ksd_income = "separate SD of country effects on K (high income / other)",
  chains8 = "8 chains, other seed (Monte Carlo check)",
  who_var_inflate = "WHO variance x number of WHO records of the country",
  who_thin5 = "WHO records every 5 years only",
  who_2025 = "WHO 2025 series (main ST series) vs model 060",
  eb_informative = "Eurobarometer offset: informative prior N(-0.48, 0.15)",
  eb_off_tau2main = "no Eurobarometer offset, tau2 0.093",
  eb_on_tau2wide = "Eurobarometer offset, tau2 0.174",
  excl_def_uncertain = "without 4 records of uncertain definition",
  nonmono = "rise-and-decline curve",
  prior_k_lo = "prior mean of K: -1 logit", prior_k_hi = "prior mean of K: +1 logit",
  prior_r_lo = "prior mean growth rate: x 0.61", prior_r_hi = "prior mean growth rate: x 1.65",
  prior_mid_early = "prior mean midpoint: x 0.61", prior_mid_late = "prior mean midpoint: x 1.65",
  start_m2_nodata = "start year -2 in countries without data",
  start_p2_nodata = "start year +2 in countries without data"
)

# ------------------------------------------------------------------------------
# 1. Load
# ------------------------------------------------------------------------------
cov <- fread("data/derived/country_covariates.csv",
             select = c("iso", "region_who", "legal_status", "income_wb"))
pop <- fread("data/derived/population_wpp.csv")[age_from == reference_age & year %in% years_users,
                                               .(iso, year, pop)]
obs <- fread("data/derived/panel_observations.csv")
stopifnot(nrow(cov) == 174L, nrow(pop) == 174L * length(years_users), setequal(cov$iso, pop$iso))

# Country groups targeted by single variants.
eb_only <- obs[product == "NVP", .(eb_only = all(source_type == "eurobarometer")), by = iso][
  eb_only == TRUE, iso]
nvp_points <- obs[product == "NVP", .N, by = iso]
focus_groups <- list(
  no_legal       = list(label = "countries with a ban", iso = cov[legal_status == "banned", iso]),
  no_eb_offset   = list(label = "Eurobarometer-only countries", iso = eb_only),
  shape_free     = list(label = "countries with 3+ NVP points", iso = nvp_points[N >= 3, iso]),
  persistent_dev = list(label = "countries with 3+ NVP points", iso = nvp_points[N >= 3, iso]),
  gompertz       = list(label = "countries with 3+ NVP points", iso = nvp_points[N >= 3, iso]),
  ksd_income     = list(label = "countries outside high income", iso = cov[income_wb != "High income", iso]),
  eb_informative = list(label = "Eurobarometer-only countries", iso = eb_only),
  eb_off_tau2main = list(label = "Eurobarometer-only countries", iso = eb_only),
  eb_on_tau2wide = list(label = "Eurobarometer-only countries", iso = eb_only),
  excl_def_uncertain = list(label = "countries with a flagged record",
                            iso = obs[product == "NVP" & definition_uncertain == TRUE, unique(iso)]),
  nonmono        = list(label = "countries with 3+ NVP points", iso = nvp_points[N >= 3, iso]),
  start_m2_nodata = list(label = "countries without NVP data", iso = setdiff(cov$iso, nvp_points$iso)),
  start_p2_nodata = list(label = "countries without NVP data", iso = setdiff(cov$iso, nvp_points$iso))
)
stopifnot(length(eb_only) == 11L)   # SitRep: 11 Eurobarometer-only countries

# File of a fit. ST: "main" is the main fit of the ST model (060,
# st_model_*); "who_2025" is the main ST series (065).
fit_file <- function(product, variant, suffix) {
  if (product == "ST" && variant == "main") return(sprintf("data/derived/st_model%s", suffix))
  if (product == "ST" && variant == "who_2025") return(sprintf("data/derived/st%s", suffix))
  if (variant == "main") return(sprintf("data/derived/%s%s", tolower(product), suffix))
  file.path(dir_sens, sprintf("%s_%s%s", tolower(product), variant, suffix))
}
read_traj <- function(product, variant) {
  f <- fit_file(product, variant, "_trajectories.csv")
  stopifnot(file.exists(f))
  fread(f)[year == year_target, .(iso, prv_median, prv_lo95, prv_hi95)]
}
read_draws_users <- function(product, variant) {
  as.data.table(readRDS(fit_file(product, variant, "_trajectory_draws.rds")))[year %in% years_users]
}

# ------------------------------------------------------------------------------
# 2. Country-level comparison in 2027
# ------------------------------------------------------------------------------
main_traj <- rbind(read_traj("ST", "main")[, product := "ST"],
                   read_traj("NVP", "main")[, product := "NVP"])
setnames(main_traj, c("prv_median", "prv_lo95", "prv_hi95"),
         c("main_median", "main_lo95", "main_hi95"))
country <- rbindlist(lapply(seq_len(nrow(variants)), function(i) {
  v <- variants[i]
  read_traj(v$product, v$variant)[, `:=`(product = v$product, variant = v$variant)]
}))
country <- merge(country, main_traj, by = c("product", "iso"))
stopifnot(country[, .N, by = .(product, variant)][, all(N == 174L)])
country[, `:=`(diff_pp = prv_median - main_median,
               main_inside_variant95 = main_median >= prv_lo95 & main_median <= prv_hi95,
               width_ratio = (prv_hi95 - prv_lo95) / (main_hi95 - main_lo95))]
setorder(country, product, variant, iso)
fwrite(country, file.path(dir_tables, "110-country_2027.csv"))

# ------------------------------------------------------------------------------
# 3. Users 15+ in 2027 (draw by draw)
# ------------------------------------------------------------------------------
# Totals for 2025 and 2027. NVP draws start at the start year; a country
# before its start year (only possible in 2025 in start_p2_nodata) counts 0.
users_total <- function(product, variant) {
  d <- merge(read_draws_users(product, variant), pop, by = c("iso", "year"))
  stopifnot(d[year == year_target, uniqueN(iso)] == 174L)
  tot <- d[, .(users = sum(p * pop)), by = .(year, draw)]
  tot[, .(product = product, variant = variant,
          users_m_median = median(users) / 1e6,
          users_m_lo95 = quantile(users, 0.025) / 1e6,
          users_m_hi95 = quantile(users, 0.975) / 1e6,
          prv_weighted = median(users) / pop[year == .BY$year, sum(pop)] * 100), by = year]
}
users_all <- rbind(users_total("ST", "main"), users_total("NVP", "main"),
                   rbindlist(lapply(seq_len(nrow(variants)), function(i)
                     users_total(variants$product[i], variants$variant[i]))))
users_all <- merge(users_all, users_all[variant == "main", .(product, year, main_users = users_m_median)],
                   by = c("product", "year"))
users_all[, `:=`(users_rel_change = users_m_median / main_users - 1,
                 users_abs_change_m = users_m_median - main_users)]
setorder(users_all, product, variant, year)
fwrite(users_all, file.path(dir_tables, "110-users_2025_2027.csv"))
users <- users_all[year == year_target]
fwrite(users, file.path(dir_tables, "110-users_2027.csv"))

# Prior predictive simulation (070 variant prior_predictive): what the priors
# alone imply for NVP prevalence and users in 2027.
f_pp <- fit_file("NVP", "prior_predictive", "_trajectories.csv")
if (file.exists(f_pp)) {
  pp_traj <- fread(f_pp)[year == year_target]
  pp_users <- users_total("NVP", "prior_predictive")
  prior_predictive <- rbind(
    pp_users[, .(quantity = sprintf("NVP users 15+ %d, millions", year),
                 median = users_m_median, lo95 = users_m_lo95, hi95 = users_m_hi95)],
    pp_traj[, .(quantity = "country NVP prevalence 2027 (%): median over countries of",
                median = median(prv_median), lo95 = median(prv_lo95), hi95 = median(prv_hi95))])
  fwrite(prior_predictive, file.path(dir_tables, "110-prior_predictive.csv"))
  print(prior_predictive)
}

# ------------------------------------------------------------------------------
# 4. Summary and stability
# ------------------------------------------------------------------------------
summary_tab <- country[, {
  w <- which.max(abs(diff_pp))
  .(median_abs_diff_pp = median(abs(diff_pp)),
    p90_abs_diff_pp = quantile(abs(diff_pp), 0.9),
    max_abs_diff_pp = abs(diff_pp[w]), max_diff_iso = iso[w],
    mean_diff_pp = mean(diff_pp),
    countries_abs_diff_gt1pp = sum(abs(diff_pp) > 1),
    share_main_inside_variant95 = mean(main_inside_variant95),
    median_width_ratio = median(width_ratio))
}, by = .(product, variant)]
# Focus group of the variant (if any).
summary_tab[, c("focus_group", "focus_n", "focus_median_diff_pp", "focus_median_abs_diff_pp") :=
  rbindlist(lapply(seq_len(.N), function(i) {
    fg <- focus_groups[[variant[i]]]
    if (is.null(fg) || product[i] != "NVP") return(data.table(NA_character_, NA_integer_, NA_real_, NA_real_))
    x <- country[product == "NVP" & variant == summary_tab$variant[i] & iso %in% fg$iso, diff_pp]
    data.table(fg$label, length(x), median(x), median(abs(x)))
  }))]
summary_tab <- merge(summary_tab,
                     users[variant != "main", .(product, variant, users_m_median, users_m_lo95,
                                                users_m_hi95, main_users, users_rel_change,
                                                users_abs_change_m)],
                     by = c("product", "variant"))
summary_tab <- merge(summary_tab,
                     users_all[year == 2025L & variant != "main",
                               .(product, variant, users_2025_m_median = users_m_median,
                                 main_users_2025 = main_users,
                                 users_2025_rel_change = users_rel_change,
                                 users_2025_abs_change_m = users_abs_change_m)],
                     by = c("product", "variant"))
summary_tab[, stable := abs(users_rel_change) < thr_total_rel &
                        median_abs_diff_pp < thr_country_pp[product] &
                        share_main_inside_variant95 >= thr_inside_share]
summary_tab[, variant_label := variant_labels[variant]]
setorder(summary_tab, product, variant)
fwrite(summary_tab, file.path(dir_tables, "110-summary.csv"))
print(summary_tab[, .(product, variant, med_abs = round(median_abs_diff_pp, 2),
                      p90 = round(p90_abs_diff_pp, 2), max = round(max_abs_diff_pp, 1),
                      max_iso = max_diff_iso, inside = round(share_main_inside_variant95, 3),
                      width = round(median_width_ratio, 2),
                      users = round(users_m_median, 1), rel = round(users_rel_change, 3),
                      focus = round(focus_median_diff_pp, 2), stable)])

largest <- country[order(-abs(diff_pp))][, head(.SD, 10), by = .(product, variant)][
  , .(product, variant, iso, main_median, main_lo95, main_hi95,
      prv_median, prv_lo95, prv_hi95, diff_pp)]
fwrite(largest, file.path(dir_tables, "110-largest_changes.csv"))

# ------------------------------------------------------------------------------
# 5. Key parameters, diagnostics and out-of-sample checks
# ------------------------------------------------------------------------------
read_params <- function(product, variant) {
  if (variant == "who_2025") return(NULL)
  f <- if (variant == "main") sprintf("tab/%s-parameters.csv", ifelse(product == "ST", "060", "070"))
       else file.path(dir_sens, sprintf("%s_%s-parameters.csv", tolower(product), variant))
  p <- fread(f)
  if (variant == "main" && product == "NVP") p <- p[curve == "logistic"]
  p[, .(product, variant, name, label, mean = Mean, q5 = `5%`, q95 = `95%`)]
}
key_names <- list(ST = c("mu_b", "s_c.2", "s_eta"),
                  NVP = c("mu_k", "beta.1", "beta.2", "beta.3", "beta.4", "delta",
                          "mu_lr", "mu_lm", "s_m", "s_r", "rho", "s_eta",
                          "mu_ll.1", "s_l.1", "d_pk.1"))
params <- rbindlist(lapply(c("ST", "NVP"), function(pr) {
  rbindlist(lapply(c("main", variants[product == pr, variant]), function(v)
    read_params(pr, v)))
}))
params <- params[(product == "ST" & name %in% key_names$ST) |
                   (product == "NVP" & name %in% key_names$NVP)]
fwrite(params, file.path(dir_tables, "110-key_parameters.csv"))

diag <- rbindlist(lapply(seq_len(nrow(variants)), function(i) {
  v <- variants[i]
  if (v$variant == "who_2025") return(NULL)
  f <- file.path(dir_sens, sprintf("%s_%s-diagnostics.csv", tolower(v$product), v$variant))
  cbind(product = v$product, variant = v$variant, fread(f))
}))
fwrite(diag, file.path(dir_tables, "110-diagnostics.csv"))
print(diag[, .(product, variant, fit, divergences, max_rhat_substantive,
               min_ess_bulk_substantive)])

# Variants refitted without the held-out records. elpd is comparable with
# the main model only with the same observation variance (tau2, n_eff).
holdout_variants <- c("no_legal", "no_eb_offset", "shape_free", "persistent_dev", "ksd_income",
                      "eb_informative", "eb_off_tau2main", "eb_on_tau2wide", "nonmono")
elpd_comparable <- c("main", "no_legal", "shape_free", "persistent_dev", "ksd_income",
                     "eb_informative", "eb_off_tau2main", "nonmono")
holdout <- rbind(
  fread("tab/070-holdout_summary.csv")[curve == "logistic"][, variant := "main"],
  rbindlist(lapply(holdout_variants, function(v)
    fread(file.path(dir_sens, sprintf("nvp_%s-holdout_summary.csv", v)))[, variant := v]))
)
holdout[, elpd_comparable_with_main := variant %in% elpd_comparable]
holdout[, elpd_diff_vs_main := fifelse(elpd_comparable_with_main,
                                       elpd - holdout[variant == "main", elpd], NA_real_)]
# Standard error of the elpd difference from the pointwise log predictive
# densities (SE = sd(pointwise difference) * sqrt(n)), as in the curve
# choice of 070. The held-out rows are in the same order in every fit.
lpd_main <- fread("tab/070-holdout_validation.csv")[curve == "logistic"]
holdout[, elpd_diff_se := sapply(variant, function(v) {
  if (!v %in% setdiff(elpd_comparable, "main")) return(NA_real_)
  lv <- fread(file.path(dir_sens, sprintf("nvp_%s-holdout_validation.csv", v)))
  stopifnot(identical(lv$iso, lpd_main$iso), identical(lv$year, lpd_main$year))
  sd(lv$lpd - lpd_main$lpd) * sqrt(nrow(lv))
})]
holdout[, elpd_diff_over_2se := elpd_diff_vs_main > 2 * elpd_diff_se]
fwrite(holdout, file.path(dir_tables, "110-holdout_comparison.csv"))
print(holdout)

# ------------------------------------------------------------------------------
# 6. Figures
# ------------------------------------------------------------------------------
theme_sitrep <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.25),
        axis.text = element_text(colour = ink_secondary),
        axis.title = element_text(colour = ink_secondary),
        strip.text = element_text(face = "bold", hjust = 0),
        plot.title.position = "plot", legend.position = "none")

# 6a. Users 15+ in 2027: main model and every variant (point = median,
#     line = 95% interval); the main model's interval is shaded.
u <- copy(users)
u[, label := fifelse(variant == "main", "main model", variant_labels[variant])]
u[, label := factor(label, levels = rev(unique(c("main model", variant_labels))))]
g <- ggplot(u, aes(users_m_median, label, colour = product)) +
  geom_rect(data = u[variant == "main"],
            aes(xmin = users_m_lo95, xmax = users_m_hi95, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "#e7e7e7", alpha = 0.6) +
  geom_linerange(aes(xmin = users_m_lo95, xmax = users_m_hi95), linewidth = 0.6) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = col_product) +
  facet_wrap(~ product, scales = "free") +
  labs(title = "Users aged 15+ in 2027, 174 countries: main model and sensitivity variants",
       subtitle = "Point: posterior median; line: 95% interval; grey band: 95% interval of the main model",
       x = "Users (millions)", y = NULL) +
  theme_sitrep
ggsave(file.path(dir_figures, "110-users_2027_by_variant.png"), g, width = 11, height = 7,
       dpi = 150, bg = "white")

# 6b. Country 2027 medians, variant against main (identity line).
plot_scatter <- function(pr, file, ncol) {
  d <- country[product == pr]
  d[, label := factor(variant_labels[variant], levels = variant_labels)]
  g <- ggplot(d, aes(main_median, prv_median)) +
    geom_abline(slope = 1, intercept = 0, colour = "#c2c2c2", linewidth = 0.4) +
    geom_point(colour = col_product[[pr]], size = 1.2, alpha = 0.8) +
    facet_wrap(~ label, ncol = ncol) +
    coord_equal() +
    labs(title = sprintf("%s prevalence in 2027 by country: sensitivity variant vs main model", pr),
         subtitle = "Posterior medians, %, population 15+; grey line: no change",
         x = "Main model (%)", y = "Variant (%)") +
    theme_sitrep
  ggsave(file.path(dir_figures, file), g, width = 2.6 * ncol + 1, height = 2.6 * ceiling(uniqueN(d$variant) / ncol) + 1,
         dpi = 150, bg = "white")
}
plot_scatter("NVP", "110-nvp_country_2027_vs_main.png", 4)
plot_scatter("ST", "110-st_country_2027_vs_main.png", 3)
