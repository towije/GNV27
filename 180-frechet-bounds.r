# ------------------------------------------------------------------------------
# Combined prevalence of smoking and/or vaping: Frechet bounds
# Created by: Tomasz Jerzyński
# Date: 2026-12-18
#
# Purpose
#   Reviewer comment 9. The share of people who smoke or vape (or both) is
#   not identified without data on dual use, but it is bounded by the
#   marginal prevalences (Frechet bounds). For one population with smoking
#   prevalence S and vaping prevalence V:
#     lower = max(S, V)           (all of the less common group also use the
#                                  other product)
#     upper = min(1, S + V)       (no dual use)
#   The bounds are computed for each country and then weighted by the
#   population 15+. The aggregate bounds are tighter than the bounds from the
#   global marginal prevalences (max(S_world, V_world), S_world + V_world),
#   because dual use can only happen within a country. Both versions are
#   reported.
#
#   Uncertainty. The ST series (065: WHO 2025, 060 for 9 countries) and the
#   NVP model (070) are estimated separately, so their joint distribution is
#   unknown. Draws are paired by index; the two sets of draws are generated
#   independently, so this treats S and V as independent a posteriori. We
#   report the posterior median and 95% interval of every bound, and the
#   posterior probability that the upper bound in the end year is below the
#   lower bound in the base year (the combined prevalence fell whatever the
#   extent of dual use). The result is conditional on the two models and
#   says nothing about causes or about other nicotine products.
#
# Inputs
#   data/derived/st_trajectory_draws.rds   065 (iso, year, draw, p)
#   data/derived/nvp_trajectory_draws.rds  070 (iso, year, draw, p; from the
#                                          start year; 0 before it)
#   data/derived/population_wpp.csv        050 (population 15+)
#
# Outputs
#   tab/180-frechet_bounds.csv        by year: marginal prevalences and the
#                                     bounds (country-level and global
#                                     marginals), median and 95% interval,
#                                     % and millions
#   tab/180-frechet_comparison.csv    base vs end year: P(upper end < lower
#                                     base), difference of the bounds
#
# Dependencies: R package data.table.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_st_draws  <- "data/derived/st_trajectory_draws.rds"
path_nvp_draws <- "data/derived/nvp_trajectory_draws.rds"
path_pop       <- "data/derived/population_wpp.csv"
reference_age  <- 15L
years          <- 2010:2027
comparisons    <- data.table(base = c(2015L, 2015L, 2020L), end = c(2027L, 2025L, 2027L))

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
st  <- as.data.table(readRDS(path_st_draws))[year %in% years]
nvp <- as.data.table(readRDS(path_nvp_draws))[year %in% years]
pop <- fread(path_pop)[age_from == reference_age & year %in% years, .(iso, year, pop)]
stopifnot(uniqueN(st$iso) == 174L, uniqueN(st$draw) == uniqueN(nvp$draw),
          setequal(unique(st$draw), unique(nvp$draw)),
          all(nvp$iso %in% st$iso),
          !anyDuplicated(pop, by = c("iso", "year")),
          all(unique(st$iso) %in% pop$iso))
setnames(st, "p", "S")
setnames(nvp, "p", "V")

# NVP before the start year: 0 (no draws exist).
d <- merge(st, nvp, by = c("iso", "year", "draw"), all.x = TRUE)
d[is.na(V), V := 0]
d <- merge(d, pop, by = c("iso", "year"))
stopifnot(nrow(d) == nrow(st), !anyNA(d))

# ------------------------------------------------------------------------------
# 2. Bounds by draw
# ------------------------------------------------------------------------------
d[, `:=`(lower_c = pmax(S, V), upper_c = pmin(1, S + V))]
agg <- d[, .(pop = sum(pop),
             S = sum(S * pop), V = sum(V * pop),
             lower_country = sum(lower_c * pop), upper_country = sum(upper_c * pop)),
         by = .(year, draw)]
agg[, `:=`(lower_global = pmax(S, V), upper_global = pmin(pop, S + V))]
stopifnot(agg[, all(lower_country >= lower_global * (1 - 1e-9) & upper_country <= upper_global * (1 + 1e-9))])

quantities <- c("S", "V", "lower_country", "upper_country", "lower_global", "upper_global")
long <- melt(agg, id.vars = c("year", "draw", "pop"), measure.vars = quantities,
             variable.name = "quantity", value.name = "users")
bounds <- long[, .(prv_median = median(users / pop) * 100,
                   prv_lo95 = quantile(users / pop, 0.025) * 100,
                   prv_hi95 = quantile(users / pop, 0.975) * 100,
                   users_m_median = median(users) / 1e6,
                   users_m_lo95 = quantile(users, 0.025) / 1e6,
                   users_m_hi95 = quantile(users, 0.975) / 1e6),
               by = .(year, quantity)]
bounds[, quantity := factor(quantity, levels = quantities,
  labels = c("smoking (S)", "vaping (V)",
             "combined, lower bound (country-level)", "combined, upper bound (country-level)",
             "combined, lower bound (global marginals)", "combined, upper bound (global marginals)"))]
setorder(bounds, year, quantity)

# ------------------------------------------------------------------------------
# 3. Base year vs end year
# ------------------------------------------------------------------------------
w <- dcast(agg, draw ~ year, value.var = c("lower_country", "upper_country", "pop"))
cmp <- rbindlist(lapply(seq_len(nrow(comparisons)), function(i) {
  b <- comparisons$base[i]; e <- comparisons$end[i]
  lo_b <- w[[paste0("lower_country_", b)]] / w[[paste0("pop_", b)]]
  up_e <- w[[paste0("upper_country_", e)]] / w[[paste0("pop_", e)]]
  lo_b_n <- w[[paste0("lower_country_", b)]]
  up_e_n <- w[[paste0("upper_country_", e)]]
  data.table(base_year = b, end_year = e,
             lower_base_pct = median(lo_b) * 100, upper_end_pct = median(up_e) * 100,
             diff_pp_median = median(up_e - lo_b) * 100,
             diff_pp_lo95 = quantile(up_e - lo_b, 0.025) * 100,
             diff_pp_hi95 = quantile(up_e - lo_b, 0.975) * 100,
             prob_upper_end_below_lower_base = mean(up_e < lo_b),
             # the same comparison in numbers of people (population grows)
             users_diff_m_median = median(up_e_n - lo_b_n) / 1e6,
             prob_users_upper_end_below_lower_base = mean(up_e_n < lo_b_n))
}))

# ------------------------------------------------------------------------------
# 4. Output
# ------------------------------------------------------------------------------
fwrite(bounds, "tab/180-frechet_bounds.csv")
fwrite(cmp, "tab/180-frechet_comparison.csv")
print(bounds[year %in% c(2015L, 2025L, 2027L),
             .(year, quantity, prv = round(prv_median, 2), lo = round(prv_lo95, 2),
               hi = round(prv_hi95, 2), users_m = round(users_m_median))])
print(cmp)
message("Written: tab/180-frechet_bounds.csv, tab/180-frechet_comparison.csv")
