# ------------------------------------------------------------------------------
# ST trajectories compared with the WHO 2025-edition estimates and projections
# Created by: Tomasz Jerzyński
# Date: 2026-12-08
#
# Purpose
#   Compare the reconstructed ST prevalence (060) with the WHO series it is
#   largely built on: WHO global report on trends in prevalence of tobacco
#   use, 2025 edition, as published in WHO GHO (M_Est_smk_curr; current
#   tobacco smoking, crude, both sexes, 15+). The WHO series has estimates to
#   2024 and WHO projections for 2025 and 2030.
#     - country level, 165 countries with a WHO series: difference of our
#       posterior median and the WHO point value (pp), whether the WHO value
#       lies within our 95% interval, and whether our median lies within the
#       WHO 95% interval; years 2015, 2020, 2022, 2024 (WHO estimates; used
#       as model input after the harmonisation in 060) and 2025, 2027 (WHO
#       projections; not model input);
#     - WHO 2026-2029 are not published: 2027 is interpolated linearly on the
#       logit scale between the WHO values for 2025 and 2030 (same rule as for
#       interpolated years in 060), bounds likewise;
#     - change 2024 -> 2027 (pp) in our trajectory and in the WHO projection;
#     - totals of people who smoke, 15+, over the 165 countries: ours summed
#       draw by draw (as in 080), WHO as point value x population (WPP 2024).
#   Our ST model is not independent of WHO: after the harmonisation in 060,
#   1,098 of its 1,293 observations are WHO 2025-edition values. The
#   comparison therefore shows how far the model departs from WHO, mainly
#   in the projected years, not an external validation of WHO.
#
# Inputs
#   data/derived/st_model_trajectories.csv      060  medians and intervals
#   data/derived/st_model_trajectory_draws.rds  060  (iso, year, draw, p)
#   data/derived/st_who_gho.csv           035  WHO GHO series with bounds
#   data/derived/population_wpp.csv       050  population 15+
#
# Outputs
#   tab/150-st_vs_who_country.csv   country x year comparison
#   tab/150-st_vs_who_summary.csv   summary by year
#   tab/150-st_vs_who_change.csv    change 2024 -> 2027, ours vs WHO, summary
#   tab/150-st_vs_who_totals.csv    people who smoke, 15+, 165 countries
#   tab/150-st_vs_who_largest.csv   largest country differences in 2027
#
# Dependencies: R package data.table.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_traj  <- "data/derived/st_model_trajectories.csv"   # 060, a sensitivity analysis since 2026-12-18
path_draws <- "data/derived/st_model_trajectory_draws.rds"
path_who   <- "data/derived/st_who_gho.csv"
path_pop   <- "data/derived/population_wpp.csv"
dir_tab    <- "tab"

years_compare <- c(2015L, 2020L, 2022L, 2024L, 2025L, 2027L)
years_projected_who <- c(2025L, 2027L) # WHO projections, not model input
threshold_pp <- 2 # "large" difference, pp
n_largest <- 15L

logit <- function(p) log(p / (1 - p))
inv_logit <- function(x) 1 / (1 + exp(-x))

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
traj  <- fread(path_traj)
draws <- readRDS(path_draws)
who   <- fread(path_who)
pop   <- fread(path_pop)[age_from == 15L, .(iso, year, pop15 = pop)]

stopifnot(uniqueN(traj$iso) == 174L,
          !anyDuplicated(who, by = c("iso", "year")),
          uniqueN(who$iso) == 165L,
          all(who$iso %in% traj$iso),
          all(c(2025L, 2030L) %in% who$year))

# ------------------------------------------------------------------------------
# 2. WHO values for the comparison years (2027 interpolated, logit scale)
# ------------------------------------------------------------------------------
# Interpolation between 2025 and 2030 for the point value and both bounds.
who_wide <- dcast(who[year %in% c(2025L, 2030L)], iso ~ year,
                  value.var = c("prv", "prv_lo", "prv_hi"))
w <- (2027 - 2025) / (2030 - 2025)
interp <- function(a, b) 100 * inv_logit((1 - w) * logit(a / 100) + w * logit(b / 100))
who_2027 <- who_wide[, .(iso, year = 2027L,
                         prv    = interp(prv_2025, prv_2030),
                         prv_lo = interp(prv_lo_2025, prv_lo_2030),
                         prv_hi = interp(prv_hi_2025, prv_hi_2030))]
who_cmp <- rbind(who[year %in% setdiff(years_compare, 2027L), .(iso, year, prv, prv_lo, prv_hi)],
                 who_2027)
stopifnot(who_cmp[, .N, by = year][, all(N == 165L)], !anyNA(who_cmp))

# ------------------------------------------------------------------------------
# 3. Country-level comparison
# ------------------------------------------------------------------------------
cmp <- merge(traj[year %in% years_compare, .(iso, year, region_who, prv_median, prv_lo95, prv_hi95)],
             setnames(who_cmp, c("prv", "prv_lo", "prv_hi"), c("who", "who_lo", "who_hi")),
             by = c("iso", "year"))
stopifnot(nrow(cmp) == 165L * length(years_compare))
cmp[, `:=`(diff_pp = prv_median - who,
           who_in_ours = who >= prv_lo95 & who <= prv_hi95,
           ours_in_who = prv_median >= who_lo & prv_median <= who_hi,
           who_projection = year %in% years_projected_who)]
fwrite(cmp, file.path(dir_tab, "150-st_vs_who_country.csv"))

summary_year <- cmp[, .(countries = .N,
                        who_projection = who_projection[1],
                        mean_diff_pp = mean(diff_pp),
                        median_diff_pp = median(diff_pp),
                        median_abs_diff_pp = median(abs(diff_pp)),
                        p90_abs_diff_pp = quantile(abs(diff_pp), 0.9),
                        max_abs_diff_pp = max(abs(diff_pp)),
                        n_abs_diff_gt_threshold = sum(abs(diff_pp) > threshold_pp),
                        share_who_in_our95 = mean(who_in_ours),
                        share_ours_in_who95 = mean(ours_in_who),
                        median_width_ours_pp = median(prv_hi95 - prv_lo95),
                        median_width_who_pp = median(who_hi - who_lo)),
                    by = year]
fwrite(summary_year, file.path(dir_tab, "150-st_vs_who_summary.csv"))

# Largest differences in 2027, with the latest WHO estimate (2024).
largest <- merge(cmp[year == 2027L], who[year == 2024L, .(iso, who_2024 = prv)], by = "iso")
largest <- largest[order(-abs(diff_pp))][seq_len(n_largest),
                   .(iso, region_who, who_2024, who_2027 = who, ours_2027 = prv_median,
                     ours_lo95 = prv_lo95, ours_hi95 = prv_hi95, diff_pp, who_in_ours)]
fwrite(largest, file.path(dir_tab, "150-st_vs_who_largest.csv"))

# ------------------------------------------------------------------------------
# 4. Change 2024 -> 2027: our trajectory vs the WHO projection
# ------------------------------------------------------------------------------
chg <- dcast(cmp[year %in% c(2024L, 2027L)], iso ~ year, value.var = c("prv_median", "who"))
chg[, `:=`(ours_change = prv_median_2027 - prv_median_2024, who_change = who_2027 - who_2024)]
change_summary <- chg[, .(countries = .N,
                          ours_median_change_pp = median(ours_change),
                          who_median_change_pp = median(who_change),
                          ours_declining = sum(ours_change < 0),
                          who_declining = sum(who_change < 0),
                          median_abs_change_gap_pp = median(abs(ours_change - who_change)),
                          spearman_change = cor(ours_change, who_change, method = "spearman"))]
fwrite(change_summary, file.path(dir_tab, "150-st_vs_who_change.csv"))

# ------------------------------------------------------------------------------
# 5. People who smoke, 15+, over the 165 countries with a WHO series
# ------------------------------------------------------------------------------
iso_who <- unique(who$iso)
d <- merge(draws[iso %in% iso_who & year %in% years_compare], pop, by = c("iso", "year"))
stopifnot(d[, uniqueN(iso), by = year][, all(V1 == 165L)])
ours_tot <- d[, .(users = sum(p * pop15) / 1e6), by = .(year, draw)][
  , .(ours_m = median(users), ours_lo95_m = quantile(users, 0.025),
      ours_hi95_m = quantile(users, 0.975)), by = year]
who_tot <- merge(cmp[, .(iso, year, who)], pop, by = c("iso", "year"))[
  , .(who_m = sum(who / 100 * pop15) / 1e6, pop15_m = sum(pop15) / 1e6), by = year]
totals <- merge(ours_tot, who_tot, by = "year")
totals[, `:=`(diff_m = ours_m - who_m, diff_pct = 100 * (ours_m / who_m - 1),
              who_in_ours = who_m >= ours_lo95_m & who_m <= ours_hi95_m)]
fwrite(totals, file.path(dir_tab, "150-st_vs_who_totals.csv"))

print(summary_year)
print(change_summary)
print(totals)
print(largest)
