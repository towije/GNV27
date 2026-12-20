# ------------------------------------------------------------------------------
# Country-specific scenarios for the most populous countries (CHN, IND, JPN)
# Created by: Tomasz Jerzyński
# Date: 2026-12-18
#
# Purpose
#   Reviewer comment 3: China and India hold about 38% of the population 15+
#   of the panel but contribute three NVP records; Japan has one record of
#   uncertain definition. A change of 0.1 pp in CHN + IND is about 2.35
#   million users. The model trajectories of these countries are compared
#   with simple alternative assumptions, and the effect on the 2025 and 2027
#   totals is reported. The scenarios replace one country's draws and leave
#   all other countries unchanged (no refit); refits without the country's
#   data are in 105 (drop_country, CHN, IND, JPN) and 070 variant
#   excl_def_uncertain (JPN record dropped).
#
#   Scenarios (each applied draw by draw):
#     CHN_flat_2024   prevalence after 2024 kept at the model value of 2024
#                     (no growth after the latest survey, CATS 2024)
#     CHN_cats_0.4    prevalence 2024-2027 equal to the CATS 2024 value, 0.4%
#     IND_flat_2019   prevalence after 2019 kept at the model value of 2019
#                     (national ban on NVP sales from September 2019)
#     IND_gats_0.02   prevalence from 2017 equal to GATS-2, 0.02% (the ban
#                     fully effective and no growth since the survey)
#     JPN_half        prevalence x 0.5 in every year (illustrative: half of
#                     the e-cigarette use in the single survey assumed to be
#                     nicotine-free; nicotine e-liquids are not authorised
#                     for sale in Japan)
#     JPN_flat_2017   prevalence after 2017 kept at the model value of 2017
#     JPN_dropped     JPN trajectory from the refit without its record (105,
#                     drop_country), i.e. predicted from covariates only
#
# Inputs
#   data/derived/nvp_trajectory_draws.rds         070
#   data/derived/validation/nvp_drop_JPN_ksd-single_trajectory_draws.rds  105
#   data/derived/population_wpp.csv               050
#
# Outputs
#   tab/185-country_scenarios.csv   by scenario: country prevalence 2025 and
#                                   2027, users of the country and total
#                                   users 15+ (174 countries), change vs main
#
# Dependencies: R package data.table.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_draws    <- "data/derived/nvp_trajectory_draws.rds"
path_drop_jpn <- "data/derived/validation/nvp_drop_JPN_ksd-single_trajectory_draws.rds"
path_pop      <- "data/derived/population_wpp.csv"
reference_age <- 15L
years_out     <- c(2025L, 2027L)

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
draws <- as.data.table(readRDS(path_draws))
pop <- fread(path_pop)[age_from == reference_age & year %in% years_out, .(iso, year, pop)]
stopifnot(uniqueN(draws$iso) == 174L, all(c("CHN", "IND", "JPN") %in% draws$iso))
have_drop_jpn <- file.exists(path_drop_jpn)
if (have_drop_jpn) {
  drop_jpn <- as.data.table(readRDS(path_drop_jpn))[iso == "JPN"]
  stopifnot(nrow(drop_jpn) == nrow(draws[iso == "JPN"]))
} else warning("No drop_JPN fit (run 105): scenario JPN_dropped skipped")

# ------------------------------------------------------------------------------
# 2. Scenarios
# ------------------------------------------------------------------------------
# hold(d, c, y0): prevalence of country c after year y0 = its draw in y0.
hold <- function(d, c, y0) {
  base <- d[iso == c & year == y0, .(draw, p0 = p)]
  d <- merge(d, base[, .(draw, p0, iso = c)], by = c("iso", "draw"), all.x = TRUE)
  d[iso == c & year > y0, p := p0][, p0 := NULL][]
}
set_value <- function(d, c, y0, value) copy(d)[iso == c & year >= y0, p := value][]
scenarios <- list(
  main          = function(d) d,
  CHN_flat_2024 = function(d) hold(d, "CHN", 2024L),
  CHN_cats_0.4  = function(d) set_value(d, "CHN", 2024L, 0.004),
  IND_flat_2019 = function(d) hold(d, "IND", 2019L),
  IND_gats_0.02 = function(d) set_value(d, "IND", 2017L, 0.0002),
  JPN_half      = function(d) copy(d)[iso == "JPN", p := p * 0.5][],
  JPN_flat_2017 = function(d) hold(d, "JPN", 2017L),
  JPN_dropped   = function(d) rbind(d[iso != "JPN"], drop_jpn[, .(iso, year, draw, p)])
)
if (!have_drop_jpn) scenarios$JPN_dropped <- NULL
d_out <- draws[year %in% years_out]
# hold() needs the base year, so scenarios run on the years needed only.
d_need <- draws[year %in% c(2017L, 2019L, 2024L, years_out)]

res <- rbindlist(lapply(names(scenarios), function(sn) {
  d <- scenarios[[sn]](copy(d_need))[year %in% years_out]
  d <- merge(d, pop, by = c("iso", "year"))
  country <- sub("_.*", "", sn)
  tot <- d[, .(total = sum(p * pop),
               country_users = if (country %in% c("CHN", "IND", "JPN"))
                 sum((iso == country) * p * pop) else NA_real_,
               country_prv = if (country %in% c("CHN", "IND", "JPN"))
                 sum((iso == country) * p) else NA_real_),
           by = .(year, draw)]
  tot[, .(scenario = sn,
          country_prv_median = median(country_prv) * 100,
          country_users_m = median(country_users) / 1e6,
          total_m_median = median(total) / 1e6,
          total_m_lo95 = quantile(total, 0.025) / 1e6,
          total_m_hi95 = quantile(total, 0.975) / 1e6), by = year]
}))
res <- merge(res, res[scenario == "main", .(year, main_total_m = total_m_median)], by = "year")
res[, `:=`(change_m = total_m_median - main_total_m,
           change_rel = total_m_median / main_total_m - 1)]
# Main-model values of the three countries, for reference.
main_countries <- merge(d_out[iso %in% c("CHN", "IND", "JPN")], pop, by = c("iso", "year"))[
  , .(scenario = paste0("main: ", iso), country_prv_median = median(p) * 100,
      country_users_m = median(p * pop) / 1e6), by = .(iso, year)][, iso := NULL]
res <- rbind(res, main_countries, fill = TRUE)
setorder(res, year, scenario)
fwrite(res, "tab/185-country_scenarios.csv")
print(res[, .(year, scenario, prv = round(country_prv_median, 3),
              users_c = round(country_users_m, 2), total = round(total_m_median, 1),
              change_m = round(change_m, 1), rel = round(change_rel, 3))])
message("Written: tab/185-country_scenarios.csv")
