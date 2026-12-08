# ------------------------------------------------------------------------------
# Global number of NVP users aged 15+, by year, from the first NVP start year
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Annual number of NVP users aged 15+ summed over the 174 analysed
#   countries, from the earliest NVP start year in the panel (2004, CHN) to
#   2027. 080 reports the same quantity from 2010 only; this script covers
#   the whole period since NVP appeared.
#     - users = NVP prevalence (posterior draw, reference scale 15+) x
#       population 15+ (UN WPP 2024), summed over countries draw by draw, so
#       the intervals keep the between-country correlation from shared model
#       parameters (same method as 080);
#     - a country contributes from its NVP start year; before it, NVP
#       prevalence is 0 by definition (the 070 draws start at the start year);
#     - "global" means the 174 analysed countries, not the whole world: no
#       values are imputed for countries outside the panel. Their share of
#       the world population (WPP 0+ for the panel / WDI SP.POP.TOTL for WLD)
#       is reported as context. The two sources differ slightly, so the
#       share is approximate.
#
# Inputs
#   data/derived/nvp_trajectory_draws.rds    070  (iso, year, draw, p)
#   data/derived/population_wpp.csv          050  (iso, year, age_from, pop)
#   data/derived/country_covariates.csv      050  (iso, start_year)
#   data/external/wdi_indicators.csv         050  (WLD pop_total_wdi)
#
# Outputs
#   tab/130-nvp_users_global.csv   year, countries contributing, users 15+
#                                  (millions: median, 80% and 95% intervals),
#                                  population-weighted prevalence, population
#                                  15+ of the panel, panel share of the world
#                                  population, data/extrapolation flag
#   fig/130-nvp_users_global.png   users 15+ over time, median with 80% and
#                                  95% bands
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
path_nvp_draws <- "data/derived/nvp_trajectory_draws.rds"
path_pop <- "data/derived/population_wpp.csv"
path_cov <- "data/derived/country_covariates.csv"
path_wdi <- "data/external/wdi_indicators.csv"
path_table <- "tab/130-nvp_users_global.csv"
path_figure <- "fig/130-nvp_users_global.png"

reference_age <- 15L # trajectories are on the 15+ scale
year_target <- 2027L
year_data_end <- 2025L # last year with survey data (as in 080/120)
col_nvp <- "#f47230" # NVP colour used in 080 and 120
ink_secondary <- "#666666"

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
nvp_draws <- as.data.table(readRDS(path_nvp_draws))
pop <- fread(path_pop)[, pop := as.numeric(pop)] # sums exceed integer range
cov <- fread(path_cov, select = c("iso", "start_year"))
wdi_world <- fread(path_wdi)[iso3c == "WLD", .(year, pop_world = pop_total_wdi)]

year_first <- min(cov$start_year) # first appearance of NVP in the panel
years <- year_first:year_target
n_draws <- uniqueN(nvp_draws$draw)

stopifnot(
     uniqueN(cov$iso) == 174L,
     !anyDuplicated(cov$iso),
     setequal(unique(nvp_draws$iso), cov$iso),
     !anyDuplicated(nvp_draws, by = c("iso", "year", "draw")),
     !anyNA(nvp_draws$p),
     all(nvp_draws$p >= 0 & nvp_draws$p <= 1)
)

# Draws must start exactly at each country's start year and run to 2027
# with all draws present, so that summing them gives 0 before the start
# year and a complete total afterwards.
span <- nvp_draws[, .(first = min(year), last = max(year), n = .N), by = iso]
span <- merge(span, cov, by = "iso")
stopifnot(
     span[, all(first == start_year)],
     span[, all(last == year_target)],
     span[, all(n == (year_target - start_year + 1L) * n_draws)]
)

# Population 15+ for every analysed country and year of the period.
pop15 <- pop[
     age_from == reference_age & iso %in% cov$iso & year %in% years,
     .(iso, year, pop)
]
stopifnot(
     pop15[, .N, by = iso][, .N == 174L && all(N == length(years))],
     !anyNA(pop15$pop)
)

# ------------------------------------------------------------------------------
# 2. Users 15+ by year, draw by draw
# ------------------------------------------------------------------------------
# Inner join on (iso, year): every draw row has a population (checked above),
# so no rows are lost; years before a country's start year have no draws and
# contribute 0 users.
d <- merge(nvp_draws, pop15, by = c("iso", "year"))
stopifnot(nrow(d) == nrow(nvp_draws))
d[, users := p * pop]
totals <- d[,
     .(users = sum(users), countries = uniqueN(iso)),
     by = .(year, draw)
]
stopifnot(
     totals[, .N, by = year][, all(N == n_draws)],
     setequal(totals$year, years)
)

users <- totals[,
     .(
          countries = countries[1],
          users_m_median = median(users) / 1e6,
          users_m_lo95 = quantile(users, 0.025) / 1e6,
          users_m_hi95 = quantile(users, 0.975) / 1e6,
          users_m_lo80 = quantile(users, 0.10) / 1e6,
          users_m_hi80 = quantile(users, 0.90) / 1e6
     ),
     by = year
]

# ------------------------------------------------------------------------------
# 3. Denominators and context
# ------------------------------------------------------------------------------
# Population-weighted prevalence uses the 15+ population of all 174
# countries (countries before their start year count with prevalence 0),
# so it is comparable with the 080 table.
pop_panel <- pop15[, .(pop_15plus = sum(pop)), by = year]
# Panel share of the world population: WPP 0+ of the panel against the WDI
# world total (available up to the last WDI year only).
pop_panel_all <- pop[
     age_from == 0L & iso %in% cov$iso & year %in% years,
     .(pop_all = sum(pop)),
     by = year
]
users <- merge(users, pop_panel, by = "year")
users <- merge(users, pop_panel_all, by = "year")
users <- merge(users, wdi_world, by = "year", all.x = TRUE)
users[, `:=`(
     prv_weighted = users_m_median * 1e6 / pop_15plus * 100,
     prv_weighted_lo95 = users_m_lo95 * 1e6 / pop_15plus * 100,
     prv_weighted_hi95 = users_m_hi95 * 1e6 / pop_15plus * 100,
     pop_15plus_m = pop_15plus / 1e6,
     panel_share_world_pop = pop_all / pop_world * 100,
     period = fifelse(year <= year_data_end, "data", "extrapolation")
)]
users[, c("pop_15plus", "pop_all", "pop_world") := NULL]
setorder(users, year)
stopifnot(nrow(users) == length(years), !anyNA(users$users_m_median))

# Consistency with 080 (same draws and population, from 2010).
tab080 <- fread("tab/080-users_15plus.csv")[
     product == "NVP" & area == "All analysed countries",
     .(year, users_080 = users_m_median)
]
check080 <- merge(users[, .(year, users_m_median)], tab080, by = "year")
stopifnot(
     nrow(check080) > 0,
     check080[, max(abs(users_m_median - users_080))] < 1e-6
)

fwrite(users, path_table)
print(
     users[, .(
          year,
          countries,
          users_m_median,
          users_m_lo95,
          users_m_hi95,
          prv_weighted,
          panel_share_world_pop,
          period
     )],
     digits = 3
)

# ------------------------------------------------------------------------------
# 4. Figure
# ------------------------------------------------------------------------------
# One series, so no legend: the title names it. 80% and 95% bands in the NVP
# colour; dashed line at the end of the survey data; direct labels on the
# first year, the last data year and 2027.
label_years <- c(year_first, year_data_end, year_target)
labels <- users[year %in% label_years]
labels[,
     txt := sprintf(
          "%s: %s M",
          year,
          ifelse(
               users_m_median < 10,
               sprintf("%.1f", users_m_median),
               sprintf("%.0f", users_m_median)
          )
     )
]

g <- ggplot(users, aes(year)) +
     geom_ribbon(
          aes(ymin = users_m_lo95, ymax = users_m_hi95),
          fill = col_nvp,
          alpha = 0.18
     ) +
     geom_ribbon(
          aes(ymin = users_m_lo80, ymax = users_m_hi80),
          fill = col_nvp,
          alpha = 0.28
     ) +
     geom_line(aes(y = users_m_median), colour = col_nvp, linewidth = 0.8) +
     geom_point(
          data = labels,
          aes(y = users_m_median),
          colour = col_nvp,
          size = 2.2,
          shape = 21,
          fill = col_nvp,
          stroke = 0.8
     ) +
     geom_text(
          data = labels,
          aes(y = users_m_median, label = txt),
          vjust = -1.1,
          hjust = c(0, 1, 1),
          size = 3,
          colour = "#191919"
     ) +
     geom_vline(
          xintercept = year_data_end + 0.5,
          colour = "#c2c2c2",
          linewidth = 0.3,
          linetype = "dashed"
     ) +
     annotate(
          "text",
          x = year_target + 0.4,
          y = 0,
          label = "extrapolation",
          hjust = 1,
          vjust = 0,
          size = 2.7,
          colour = ink_secondary
     ) +
     scale_x_continuous(
          breaks = seq(year_first, year_target, by = 2),
          expand = expansion(mult = c(0.02, 0.02))
     ) +
     scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
     expand_limits(y = 0) +
     labs(
          title = "NVP users aged 15+ in the 174 analysed countries, 2004-2027",
          subtitle = paste(
               "Posterior median; bands: 80% and 95% intervals. Each country counts",
               "from its NVP start year.\nPrevalence: model 070 (reference scale);",
               "population: UN WPP 2024."
          ),
          x = "Year",
          y = "Users (millions)"
     ) +
     theme_minimal(base_size = 10) +
     theme(
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(
               colour = "#e7e7e7",
               linewidth = 0.25
          ),
          axis.text = element_text(colour = ink_secondary),
          axis.title = element_text(colour = ink_secondary),
          plot.subtitle = element_text(colour = ink_secondary),
          plot.title.position = "plot"
     )
ggsave(path_figure, g, width = 8, height = 4.6, dpi = 300, bg = "white")
