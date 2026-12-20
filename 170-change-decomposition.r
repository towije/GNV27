# ------------------------------------------------------------------------------
# Change in the number of ST and NVP users 2015 -> 2027: population growth
# versus change in prevalence
# Created by: Tomasz Jerzyński
# Date: 2026-12-08
#
# Purpose
#   The number of users changes because the population aged 15+ grows and
#   because prevalence changes. Comparing the fall in the number of people
#   who smoke with the rise in the number of NVP users mixes the two. This
#   script splits the change between a base and an end year, for each
#   product, over the 174 analysed countries:
#     users(end) - users(base) = population effect + prevalence effect
#     population effect = prv(base) x pop(end) - users(base)
#                         (users at the end if population-weighted prevalence
#                         had stayed at its base-year level)
#     prevalence effect = users(end) - prv(base) x pop(end)
#   prv is the population-weighted prevalence of the 174 countries (users /
#   population 15+). The split is computed draw by draw (as in 080), so each
#   component has a posterior median and 95% interval. The two products come
#   from independent fits; they are summarised separately, never combined.
#   The counterfactual "constant prevalence" is an accounting reference, not
#   a causal scenario. Shifts in the population between countries with
#   different prevalence count as part of the prevalence effect.
#
# Inputs
#   data/derived/st_trajectory_draws.rds   065  (iso, year, draw, p; WHO 2025, 060 for 9 countries)
#   data/derived/nvp_trajectory_draws.rds  070  (iso, year, draw, p)
#   data/derived/population_wpp.csv        050  population 15+
#
# Outputs
#   tab/170-change_decomposition.csv   product x period: users at base and
#                                      end, net change, population effect,
#                                      prevalence effect (millions), and
#                                      population-weighted prevalence (%),
#                                      each with median and 95% interval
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
path_out       <- "tab/170-change_decomposition.csv"

periods <- list(c(2015L, 2027L), c(2015L, 2025L))
years_needed <- sort(unique(unlist(periods)))

# ------------------------------------------------------------------------------
# 1. Totals per draw and year
# ------------------------------------------------------------------------------
pop <- fread(path_pop)[age_from == 15L & year %in% years_needed, .(iso, year, pop15 = pop)]

totals_by_draw <- function(path, product) {
  d <- readRDS(path)[year %in% years_needed]
  # NVP draws start at the country's start year; by 2014 all 174 countries
  # have started, so every country has a draw in the years used here.
  stopifnot(d[, uniqueN(iso), by = year][, all(V1 == 174L)])
  d <- merge(d, pop, by = c("iso", "year"))
  stopifnot(d[, uniqueN(iso), by = year][, all(V1 == 174L)], !anyNA(d$pop15))
  d[, .(users = sum(p * pop15) / 1e6, pop15 = sum(pop15) / 1e6), by = .(year, draw)][
    , product := product]
}
tot <- rbind(totals_by_draw(path_st_draws, "ST"), totals_by_draw(path_nvp_draws, "NVP"))
# Population is the same in every draw; check it.
stopifnot(tot[, uniqueN(round(pop15, 6)), by = .(product, year)][, all(V1 == 1L)])

# ------------------------------------------------------------------------------
# 2. Decomposition per draw, then posterior summaries
# ------------------------------------------------------------------------------
q <- function(x) list(median = median(x), lo95 = quantile(x, 0.025, names = FALSE),
                      hi95 = quantile(x, 0.975, names = FALSE))

out <- rbindlist(lapply(periods, function(pr) {
  b <- tot[year == pr[1], .(product, draw, users_base = users, pop_base = pop15)]
  e <- tot[year == pr[2], .(product, draw, users_end = users, pop_end = pop15)]
  x <- merge(b, e, by = c("product", "draw"))
  x[, `:=`(prv_base = 100 * users_base / pop_base, prv_end = 100 * users_end / pop_end)]
  x[, counterfactual := prv_base / 100 * pop_end]
  x[, `:=`(net_change = users_end - users_base,
           population_effect = counterfactual - users_base,
           prevalence_effect = users_end - counterfactual,
           prv_change_pp = prv_end - prv_base)]
  stopifnot(x[, all(abs(net_change - population_effect - prevalence_effect) < 1e-9)])
  vars <- c("users_base", "users_end", "net_change", "population_effect",
            "prevalence_effect", "prv_base", "prv_end", "prv_change_pp")
  s <- x[, unlist(lapply(.SD, q), recursive = FALSE), by = product, .SDcols = vars]
  s[, `:=`(year_base = pr[1], year_end = pr[2],
           pop_base_m = x$pop_base[1], pop_end_m = x$pop_end[1])]
  s
}))
setcolorder(out, c("product", "year_base", "year_end", "pop_base_m", "pop_end_m"))
fwrite(out, path_out)
print(out[, .(product, year_base, year_end, users_base.median, users_end.median,
              net_change.median, population_effect.median,
              prevalence_effect.median, prevalence_effect.lo95, prevalence_effect.hi95,
              prv_base.median, prv_end.median, prv_change_pp.median)])
