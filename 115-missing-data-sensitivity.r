# ------------------------------------------------------------------------------
# Missing-data mechanism: delta-adjustment sensitivity of the NVP totals
# Created by: Tomasz Jerzyński
# Date: 2026-12-18
#
# Purpose
#   The NVP model assumes that the 85 countries without NVP data are
#   exchangeable with the countries with data, given the covariates of K
#   (log GNI, baseline ST, legal status) and the WHO region: conditional
#   missing at random (MAR), as in GNV25. Data could instead be missing not
#   at random (MNAR), e.g. countries monitor vaping once it is common (no-
#   data countries lower than predicted), or bans discourage surveillance
#   despite informal markets (no-data countries with a ban higher).
#
#   Delta adjustment (pattern-mixture sensitivity analysis): the logit of
#   NVP prevalence of every country without NVP data is shifted by delta in
#   every posterior draw, and the totals are recomputed. Countries without
#   data contribute nothing to the likelihood, so shifting their draws after
#   fitting is exactly the model with an offset delta for these countries;
#   no refit is needed.
#
#   Outputs:
#     - 2027 users 15+ (174 countries) over a grid of delta, globally and by
#       WHO region, with the share of countries without data;
#     - a scenario with opposite shifts by legal status (no-data countries
#       with a ban +delta, other no-data countries -delta);
#     - tipping points: the delta that changes the 2027 median total by
#       +-10% (the stability threshold of the sensitivity analyses, 110);
#     - an empirical anchor for plausible delta: the logit error (predicted
#       minus observed) of the country-blocked cross-validation (105), by
#       number of NVP records and by income group. Countries held out
#       entirely are predicted as if they had no data; a systematic error
#       in the countries with few records (least monitored) indicates the
#       direction of a possible MNAR shift.
#
# Inputs
#   data/derived/nvp_trajectory_draws.rds        070 (main model)
#   data/derived/population_wpp.csv              050
#   data/derived/country_covariates.csv          050
#   data/derived/panel_observations.csv          030
#   tab/080-users_15plus.csv                     080 (check of the total)
#   tab/105-validation_records.csv               105
#
# Outputs
#   tab/115-delta_global.csv       2027 users 15+ by delta, 174 countries
#   tab/115-delta_region.csv       same by WHO region
#   tab/115-delta_legal.csv        opposite shifts by legal status
#   tab/115-tipping_points.csv     delta for a +-10% change of the total
#   tab/115-cv_logit_error.csv     empirical anchor (country-blocked CV)
#   fig/115-delta_adjustment.png   2027 total by delta
#
# Dependencies: R packages data.table, ggplot2. Runtime: under a minute.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
library(ggplot2)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Parameters
# ------------------------------------------------------------------------------
dir_tables  <- "tab"
dir_figures <- "fig"
year_target <- 2027L
reference_age <- 15L
# Grid of shifts on the logit scale (odds ratio exp(delta)): +-0.25 to +-1,
# plus +-log(2) (odds halved / doubled).
deltas <- sort(unique(round(c(seq(-1, 1, by = 0.25), -log(2), log(2)), 4)))
deltas_legal <- c(0.25, 0.5, round(log(2), 4), 1)
threshold_rel <- 0.10          # as stability criterion 1 in 110
# Floor for observed zeros when the CV error is put on the logit scale:
# 0.5 / n_eff of a survey (n_eff 2000), as in the observation model (070).
floor_prv <- 0.5 / 2000
col_nvp <- "#f47230"           # as in 080
ink_secondary <- "#666666"

# ------------------------------------------------------------------------------
# 1. Load
# ------------------------------------------------------------------------------
draws <- as.data.table(readRDS("data/derived/nvp_trajectory_draws.rds"))[year == year_target]
pop <- fread("data/derived/population_wpp.csv")[age_from == reference_age & year == year_target,
                                               .(iso, pop)]
cov <- fread("data/derived/country_covariates.csv", select = c("iso", "region_who", "legal_status"))
iso_data <- fread("data/derived/panel_observations.csv")[product == "NVP", unique(iso)]
stopifnot(nrow(cov) == 174L, nrow(pop) == 174L, uniqueN(draws$iso) == 174L,
          length(iso_data) == 89L, !anyNA(draws$p))

draws <- merge(draws, pop, by = "iso")
draws <- merge(draws, cov, by = "iso")
draws[, no_data := !iso %in% iso_data]
draws[, logit_p := qlogis(p)]
stopifnot(draws[, uniqueN(iso[no_data])] == 85L, all(is.finite(draws$logit_p)))

# ------------------------------------------------------------------------------
# 2. Totals under a shift
# ------------------------------------------------------------------------------
# shift: numeric vector, one value per row of d (0 for countries with data).
# Returns the per-draw total users (millions) and the users in countries
# without data, by group (NULL = all 174 countries).
draw_totals <- function(d, shift, by = NULL) {
  d <- copy(d)[, users := plogis(logit_p + shift) * pop / 1e6]
  d[, .(users_m = sum(users), users_no_data_m = sum(users[no_data])), by = c("draw", by)]
}
summarise_totals <- function(t, by = NULL) {
  t[, .(users_m_median = median(users_m),
        users_m_lo95 = quantile(users_m, 0.025), users_m_hi95 = quantile(users_m, 0.975),
        no_data_share_median = median(users_no_data_m / users_m),
        no_data_share_lo95 = quantile(users_no_data_m / users_m, 0.025),
        no_data_share_hi95 = quantile(users_no_data_m / users_m, 0.975)), by = by]
}

# Check: without a shift the total reproduces 080.
base <- summarise_totals(draw_totals(draws, 0))
u080 <- fread("tab/080-users_15plus.csv")[area == "All analysed countries" & product == "NVP" &
                                           year == year_target, users_m_median]
stopifnot(abs(base$users_m_median - u080) < 1e-6)

# 2a. Global, grid of delta.
delta_global <- rbindlist(lapply(deltas, function(k) {
  cbind(delta = k, summarise_totals(draw_totals(draws, k * draws$no_data)))
}))
delta_global[, `:=`(odds_ratio = exp(delta),
                    change_vs_main = users_m_median / base$users_m_median - 1)]
delta_global[, within_threshold := abs(change_vs_main) < threshold_rel]
setcolorder(delta_global, c("delta", "odds_ratio"))
fwrite(delta_global, file.path(dir_tables, "115-delta_global.csv"))
print(delta_global[, .(delta, odds_ratio = round(odds_ratio, 2), users_m_median, users_m_lo95,
                       users_m_hi95, no_data_share_median, change_vs_main)], digits = 3)

# 2b. By WHO region.
base_region <- summarise_totals(draw_totals(draws, 0, "region_who"), "region_who")
delta_region <- rbindlist(lapply(deltas, function(k) {
  cbind(delta = k, summarise_totals(draw_totals(draws, k * draws$no_data, "region_who"),
                                    "region_who"))
}))
delta_region <- merge(delta_region, base_region[, .(region_who, main_m = users_m_median)],
                      by = "region_who")
delta_region[, change_vs_main := users_m_median / main_m - 1]
setorder(delta_region, region_who, delta)
fwrite(delta_region, file.path(dir_tables, "115-delta_region.csv"))
print(dcast(delta_region[delta %in% c(-1, -0.5, 0.5, 1)], region_who ~ delta,
            value.var = "change_vs_main"), digits = 2)

# 2c. Opposite shifts by legal status: no-data countries with a ban +delta
#     (informal markets, little surveillance), other no-data countries
#     -delta (monitoring follows prevalence).
delta_legal <- rbindlist(lapply(deltas_legal, function(k) {
  shift <- draws$no_data * fifelse(draws$legal_status == "banned", k, -k)
  cbind(delta_banned = k, delta_other = -k, summarise_totals(draw_totals(draws, shift)))
}))
delta_legal[, change_vs_main := users_m_median / base$users_m_median - 1]
fwrite(delta_legal, file.path(dir_tables, "115-delta_legal.csv"))
print(delta_legal[, .(delta_banned, users_m_median, change_vs_main)], digits = 3)

# Countries and population without data by legal status (for the text).
print(draws[draw == min(draw) & no_data == TRUE,
            .(countries = .N, pop15_m = sum(pop) / 1e6), by = legal_status])

# ------------------------------------------------------------------------------
# 3. Tipping points: delta for a +-10% change of the 2027 median total
# ------------------------------------------------------------------------------
median_change <- function(k) {
  median(draw_totals(draws, k * draws$no_data)$users_m) / base$users_m_median - 1
}
tipping <- data.table(
  target_change = c(threshold_rel, -threshold_rel),
  delta = c(uniroot(function(k) median_change(k) - threshold_rel, c(0, 3), tol = 1e-4)$root,
            uniroot(function(k) median_change(k) + threshold_rel, c(-3, 0), tol = 1e-4)$root))
tipping[, odds_ratio := exp(delta)]
fwrite(tipping, file.path(dir_tables, "115-tipping_points.csv"))
print(tipping, digits = 3)

# ------------------------------------------------------------------------------
# 4. Empirical anchor: logit error of the country-blocked cross-validation
# ------------------------------------------------------------------------------
cv <- fread("tab/105-validation_records.csv")[scheme == "country_fold"]
stopifnot(nrow(cv) == 286L)
cv[, logit_error := qlogis(pmax(pred_median / 100, floor_prv)) - qlogis(pmax(prv / 100, floor_prv))]
cv[, records_group := fcase(n_obs == 1L, "1 record", n_obs == 2L, "2 records",
                            default = "3+ records")]
cv[, income_group := fifelse(income_wb == "High income", "high income", "other income groups")]
anchor_stats <- function(d) {
  # Country means first (countries with many records would otherwise
  # dominate), then the mean over countries with its standard error.
  cm <- d[, .(e = mean(logit_error)), by = iso]
  data.table(records = nrow(d), countries = nrow(cm),
             mean_logit_error = mean(cm$e), se = sd(cm$e) / sqrt(nrow(cm)),
             median_logit_error = median(cm$e))
}
cv_anchor <- rbind(
  cbind(group = "all", level = "all", anchor_stats(cv)),
  cv[, cbind(group = "NVP records", anchor_stats(.SD)), by = .(level = records_group)],
  cv[, cbind(group = "income", anchor_stats(.SD)), by = .(level = income_group)],
  use.names = TRUE)
setcolorder(cv_anchor, c("group", "level"))
fwrite(cv_anchor, file.path(dir_tables, "115-cv_logit_error.csv"))
print(cv_anchor, digits = 3)

# ------------------------------------------------------------------------------
# 5. Figure: 2027 total by delta
# ------------------------------------------------------------------------------
theme_sitrep <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.25),
        axis.text = element_text(colour = ink_secondary),
        axis.title = element_text(colour = ink_secondary),
        plot.title.position = "plot", legend.position = "none")
band <- base$users_m_median * (1 + c(-1, 1) * threshold_rel)
g <- ggplot(delta_global, aes(delta, users_m_median)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = band[1], ymax = band[2],
           fill = "#e7e7e7", alpha = 0.7) +
  geom_ribbon(aes(ymin = users_m_lo95, ymax = users_m_hi95), fill = col_nvp, alpha = 0.2) +
  geom_line(colour = col_nvp, linewidth = 0.7) +
  geom_point(colour = col_nvp, size = 1.8) +
  geom_vline(xintercept = 0, colour = ink_secondary, linewidth = 0.3, linetype = "dashed") +
  scale_x_continuous(breaks = seq(-1, 1, 0.25),
                     sec.axis = sec_axis(~ exp(.), name = "Odds ratio",
                                         breaks = c(0.4, 0.5, 0.6, 0.8, 1, 1.25, 1.6, 2, 2.5))) +
  labs(title = sprintf("NVP users aged 15+ in %d, 174 countries: shift of the 85 countries without NVP data",
                       year_target),
       subtitle = paste0("Shift delta added to logit prevalence of countries without data in every draw.\n",
                         "Line: posterior median; band: 95% interval; grey: main model +-10%."),
       x = "Shift delta (logit)", y = "Users (millions)") +
  theme_sitrep
ggsave(file.path(dir_figures, "115-delta_adjustment.png"), g, width = 7.5, height = 4.2,
       dpi = 150, bg = "white")
cat("Done.\n")
