# ------------------------------------------------------------------------------
# World NVP users compared with earlier published estimates
# Created by: Tomasz Jerzyński
# Date: 2026-12-08
#
# Purpose
#   Compare the world number of NVP users (140; 15+, posterior median and
#   95% interval) with two published estimates:
#     - GNV25: Jerzyński T, Mzhavanadze G, Stimson GV. Estimation of the
#       global number of nicotine vapers in 2025. Global Epidemiology
#       2026;11:100257. doi:10.1016/j.gloepi.2026.100257. Adults 17+,
#       198 countries; point estimates without intervals (Fig. 1 of the
#       article: 2018 58 M, 2020 68 M, 2021 82 M, 2023 114 M, 2025 129 M).
#       Method: deterministic stratified group-mean imputation (World Bank
#       income group x UN subregion x sales regulation) for countries without
#       surveys, projection to 2025 with inflation-adjusted NVP market-size
#       growth ratios, and population weighting.
#     - WHO 2025: WHO global report on trends in prevalence of tobacco use
#       2000-2024 and projections 2025-2030 (2025), section on e-cigarettes:
#       "at least 86 million adults" aged 15+ (1.9%), summarising surveys from
#       2014-2024 (not a single reference year; countries without surveys
#       not imputed).
#   GNV25 counts adults 17+, this analysis 15+. To show the size of that
#   difference, our totals are also given on the 17+ base, scaled by the
#   world population ratio 17+ / 15+ (WPP 2024). The scaling assumes the same
#   NVP prevalence at ages 15-16 as in the whole 15+ population, so it is
#   only an approximation of the age-base effect.
#   80% and 95% intervals are reported, with flags for whether the published
#   value lies inside them.
#
# Inputs
#   tab/140-nvp_users_world.csv                          140
#   data/external/wpp2024_single_age_world_2000_2030.csv 140 (cache)
#
# Outputs
#   tab/160-nvp_vs_previous_estimates.csv
#
# Dependencies: R package data.table.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and published values
# ------------------------------------------------------------------------------
path_world <- "tab/140-nvp_users_world.csv"
path_wpp_world <- "data/external/wpp2024_single_age_world_2000_2030.csv"
path_out <- "tab/160-nvp_vs_previous_estimates.csv"

published <- data.table(
  source = c(rep("GNV25 (Jerzynski et al. 2026), 17+", 5), "WHO 2025 report, 15+ (surveys 2014-2024)"),
  year = c(2018L, 2020L, 2021L, 2023L, 2025L, 2024L),
  published_m = c(58, 68, 82, 114, 129, 86)
)

# ------------------------------------------------------------------------------
# 1. Our world totals and the 17+/15+ population ratio
# ------------------------------------------------------------------------------
world <- fread(path_world)[, .(year, ours_m = users_m_median, ours_lo95_m = users_m_lo95,
                               ours_hi95_m = users_m_hi95, ours_lo80_m = users_m_lo80,
                               ours_hi80_m = users_m_hi80)]
wpp <- fread(path_wpp_world)
stopifnot(all(wpp$LocID == 900L), !anyDuplicated(wpp, by = c("Time", "AgeGrpStart")))
ratio <- wpp[, .(ratio_17_15 = sum(PopTotal[AgeGrpStart >= 17]) / sum(PopTotal[AgeGrpStart >= 15])),
             by = .(year = Time)]

# ------------------------------------------------------------------------------
# 2. Comparison
# ------------------------------------------------------------------------------
cmp <- merge(merge(published, world, by = "year"), ratio, by = "year")
stopifnot(nrow(cmp) == nrow(published))
cmp[, `:=`(ours_17plus_m = ours_m * ratio_17_15,
           diff_pct = 100 * (ours_m / published_m - 1),
           published_in_ours95 = published_m >= ours_lo95_m & published_m <= ours_hi95_m,
           published_in_ours80 = published_m >= ours_lo80_m & published_m <= ours_hi80_m)]
cmp[, diff_pct_17plus := 100 * (ours_17plus_m / published_m - 1)]
setcolorder(cmp, c("source", "year"))
fwrite(cmp[order(source, year)], path_out)
print(cmp[order(source, year)])
