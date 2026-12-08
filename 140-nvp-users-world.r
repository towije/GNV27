# ------------------------------------------------------------------------------
# World number of NVP users aged 15+, scaled up for population coverage
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   130 sums NVP users over the 174 analysed countries. Those countries hold
#   about 98% of the world population; this script scales the 130 totals to
#   the whole world:
#     users_world(year) = users_panel(year) x pop15_world(year) / pop15_panel(year)
#   Both populations are aged 15+ and come from the same source (UN WPP 2024,
#   aggregate "World", LocID 900), for every year 2004-2027.
#
#   Assumption: NVP prevalence (15+) in the countries outside the panel equals
#   the population-weighted prevalence of the panel in the same year. The
#   scaling factor is a fixed number per year, so it multiplies every
#   posterior draw by the same constant and the quantiles of 130 scale
#   exactly; no new draws are needed.
#   Note: in 2004-2006 the panel total is China only (the other countries had
#   no NVP yet), so the scaled values for those years assume that the rest
#   of the world had China's population-weighted share of users spread over
#   all countries. The scaling is therefore most questionable before 2014,
#   when not all panel countries had started.
#
# Inputs
#   tab/130-nvp_users_global.csv                  130  users in the panel
#   data/derived/population_wpp.csv               050  panel population 15+
#   data/derived/country_covariates.csv           050  the 174 panel countries
#   UN WPP 2024 single-age files (download, cached as
#   data/external/wpp2024_single_age_world_2000_2030.csv, rows of LocID 900)
#
# Outputs
#   tab/140-nvp_users_world.csv   year, coverage, scaling factor, users 15+
#                                 world (millions: median, 80%, 95%), panel
#                                 totals for comparison
#   fig/140-nvp_users_world.png   world users over time, with the panel
#                                 total (130) as a reference line
#
# Dependencies: R packages data.table, ggplot2 (fread of .gz needs R.utils).
#   Internet access on the first run.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
library(ggplot2)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_users_panel <- "tab/130-nvp_users_global.csv"
path_pop <- "data/derived/population_wpp.csv"
path_cov <- "data/derived/country_covariates.csv"
path_wpp_world <- "data/external/wpp2024_single_age_world_2000_2030.csv"
path_table <- "tab/140-nvp_users_world.csv"
path_figure <- "fig/140-nvp_users_world.png"

# Same WPP files as in 050; only the World aggregate rows are kept.
wpp_base_url <- paste0(
  "https://population.un.org/wpp/assets/Excel%20Files/",
  "1_Indicator%20(Standard)/CSV_FILES/"
)
wpp_files <- c(
  "WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz",
  "WPP2024_PopulationBySingleAgeSex_Medium_2024-2100.csv.gz"
)
wpp_world_locid <- 900L
wpp_years <- 2000:2030
refresh_downloads <- FALSE

reference_age <- 15L
year_data_end <- 2025L
col_nvp <- "#f47230"
ink_secondary <- "#666666"

# ------------------------------------------------------------------------------
# 1. World population by single age (download once, cache)
# ------------------------------------------------------------------------------
if (refresh_downloads || !file.exists(path_wpp_world)) {
  wpp_parts <- lapply(wpp_files, function(f) {
    tmp <- file.path(tempdir(), f)
    download.file(paste0(wpp_base_url, f), tmp, mode = "wb", quiet = TRUE)
    x <- fread(tmp)
    x[LocID == wpp_world_locid & Time %in% wpp_years]
  })
  wpp_world <- rbindlist(wpp_parts)
  fwrite(wpp_world, path_wpp_world)
  writeLines(
    c(
      paste("url:", paste0(wpp_base_url, wpp_files, collapse = " ; ")),
      paste(
        "rows: LocID ==",
        wpp_world_locid,
        "(World), years",
        min(wpp_years),
        "-",
        max(wpp_years)
      ),
      paste("downloaded_at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
    ),
    paste0(path_wpp_world, ".source.txt")
  )
}
wpp_world <- fread(path_wpp_world)
# One row per year and single age (0..100+); 1 July, thousands.
stopifnot(
  all(wpp_world$Location == "World"),
  !anyDuplicated(wpp_world, by = c("Time", "AgeGrpStart")),
  wpp_world[, .N, by = Time][, all(N == 101L)],
  setequal(unique(wpp_world$Time), wpp_years)
)
pop_world <- wpp_world[
  AgeGrpStart >= reference_age,
  .(pop15_world = sum(PopTotal) * 1000),
  by = .(year = Time)
]

# ------------------------------------------------------------------------------
# 2. Panel population 15+ and coverage
# ------------------------------------------------------------------------------
users_panel <- fread(path_users_panel)
cov <- fread(path_cov, select = "iso")
pop_panel <- fread(path_pop)[
  age_from == reference_age & iso %in% cov$iso,
  .(pop15_panel = sum(as.numeric(pop))),
  by = year
]
stopifnot(uniqueN(cov$iso) == 174L)

coverage <- merge(pop_panel[year %in% users_panel$year], pop_world, by = "year")
coverage[, `:=`(
  coverage_pct = pop15_panel / pop15_world * 100,
  scale_factor = pop15_world / pop15_panel
)]
stopifnot(
  nrow(coverage) == nrow(users_panel),
  coverage[, all(coverage_pct > 90 & coverage_pct <= 100)]
)
# Cross-check with 130: same panel population 15+.
stopifnot(
  merge(coverage, users_panel, by = "year")[,
    max(abs(pop15_panel / 1e6 - pop_15plus_m))
  ] <
    1e-6
)

# ------------------------------------------------------------------------------
# 3. Scaled users
# ------------------------------------------------------------------------------
# The factor is constant within a year, so quantiles scale exactly.
cols_users <- c(
  "users_m_median",
  "users_m_lo95",
  "users_m_hi95",
  "users_m_lo80",
  "users_m_hi80"
)
world <- merge(
  users_panel[, c("year", "countries", "period", cols_users), with = FALSE],
  coverage,
  by = "year"
)
setnames(world, cols_users, paste0("panel_", cols_users))
for (v in cols_users) {
  world[, (v) := get(paste0("panel_", v)) * scale_factor]
}
world[, `:=`(
  prv_weighted = users_m_median * 1e6 / pop15_world * 100,
  pop15_world_m = pop15_world / 1e6,
  pop15_panel_m = pop15_panel / 1e6,
  pop15_world = NULL,
  pop15_panel = NULL
)]
setcolorder(
  world,
  c(
    "year",
    "countries",
    "period",
    "coverage_pct",
    "scale_factor",
    cols_users,
    "prv_weighted",
    "pop15_world_m",
    "pop15_panel_m"
  )
)
setorder(world, year)
# The weighted prevalence must not change: that is the scaling assumption.
stopifnot(
  merge(world, users_panel, by = "year")[,
    max(abs(prv_weighted.x - prv_weighted.y))
  ] <
    1e-9
)

fwrite(world, path_table)
print(
  world[, .(
    year,
    countries,
    coverage_pct,
    scale_factor,
    users_m_median,
    users_m_lo95,
    users_m_hi95,
    panel_users_m_median
  )],
  digits = 4
)

# ------------------------------------------------------------------------------
# 4. Figure
# ------------------------------------------------------------------------------
# World estimate (median, 80% and 95% bands) in the NVP colour; the panel
# total from 130 as a thin grey reference line, directly labelled, so the
# size of the scaling is visible. One y axis (both in millions of users).
year_first <- min(world$year)
year_target <- max(world$year)
label_years <- c(year_first, year_data_end, year_target)
labels <- world[year %in% label_years]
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

g <- ggplot(world, aes(year)) +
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
  geom_line(
    aes(y = panel_users_m_median),
    colour = ink_secondary,
    linewidth = 0.4,
    linetype = "22"
  ) +
  geom_line(aes(y = users_m_median), colour = col_nvp, linewidth = 0.8) +
  geom_point(
    data = labels,
    aes(y = users_m_median),
    colour = col_nvp,
    size = 2.2
  ) +
  geom_text(
    data = labels,
    aes(y = users_m_median, label = txt),
    vjust = -1.1,
    hjust = c(0, 1, 1),
    size = 3,
    colour = "#191919"
  ) +
  annotate(
    "text",
    x = 2020,
    y = world[year == 2020, panel_users_m_median],
    label = "174 analysed countries (130)",
    hjust = 0,
    vjust = 1.8,
    size = 2.8,
    colour = ink_secondary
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
    title = "NVP users aged 15+ worldwide, 2004-2027",
    subtitle = paste0(
      "Totals of the 174 analysed countries scaled by population coverage ",
      "(WPP 2024, 15+: ",
      sprintf("%.1f", min(world$coverage_pct)),
      "-",
      sprintf("%.1f", max(world$coverage_pct)),
      "%).\n",
      "Posterior median; bands: 80% and 95% intervals. Assumes the panel's ",
      "prevalence in the countries not analysed."
    ),
    x = "Year",
    y = "Users (millions)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#e7e7e7", linewidth = 0.25),
    axis.text = element_text(colour = ink_secondary),
    axis.title = element_text(colour = ink_secondary),
    plot.subtitle = element_text(colour = ink_secondary),
    plot.title.position = "plot"
  )
ggsave(path_figure, g, width = 8, height = 4.6, dpi = 300, bg = "white")
