# ------------------------------------------------------------------------------
# Reconstructed ST and NVP trajectories to 2027: tables, user counts, figures
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Combine the posterior draws of the ST (060) and NVP (070) trend models
#   into the reporting outputs of step 4:
#     - prevalence in 2027 by country, with 95% intervals and data support;
#     - number of users aged 15+ (WPP 2024 population x prevalence), summed
#       over the analysed countries, globally and by WHO region, with
#       intervals propagated from the posterior draws;
#     - plausibility checks of the extrapolation (SitRep requirement: no
#       extreme, implausible extrapolated values);
#     - country trajectory figures with the observations overlaid.
#   NVP prevalence before a country's start year is 0 by definition. Country
#   tables and figures cover the target period (from the NVP start year).
#   ST user totals sum all countries in every year (ST does not depend on the
#   NVP start year; restricting it would make totals jump as countries
#   enter).
#
#   Observations in the figures are the values the models used: surveys as
#   reported (not corrected for the Eurobarometer offset or minimum age),
#   WHO estimates after the harmonisation to the 2025 edition in 060
#   (including the added 2007, 2010 and 2015 values). The trajectory is on
#   the reference scale (15+, non-Eurobarometer surveys for NVP).
#
# Inputs
#   data/derived/st_trajectories.csv, st_trajectory_draws.rds    065 (WHO 2025; 060 for 9 countries)
#   data/derived/nvp_trajectories.csv, nvp_trajectory_draws.rds  070
#   data/derived/panel_observations.csv                          030
#   data/derived/population_wpp.csv                              050
#   data/derived/country_covariates.csv                          050
#   tab/060-who_harmonisation.csv     WHO ST values used by the model  060
#
# Outputs
#   tab/080-prevalence_2027.csv        country: ST and NVP 2027 (median, 95%
#                                      interval), latest observation, tier
#   tab/080-users_15plus.csv           users 15+ (millions), by year, product,
#                                      area (all countries, WHO regions)
#   tab/080-plausibility_flags.csv     countries flagged by the checks
#   tab/080-plausibility_summary.csv   number of countries per check
#   fig/080-st_trajectories_pN.png     ST trajectories, 30 countries per page
#   fig/080-nvp_trajectories_pN.png    NVP trajectories, 30 countries per page
#   fig/080-users_15plus.png           users 15+ over time, all countries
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
path_st_traj   <- "data/derived/st_trajectories.csv"
path_st_draws  <- "data/derived/st_trajectory_draws.rds"
path_nvp_traj  <- "data/derived/nvp_trajectories.csv"
path_nvp_draws <- "data/derived/nvp_trajectory_draws.rds"
path_obs       <- "data/derived/panel_observations.csv"
path_pop       <- "data/derived/population_wpp.csv"
path_cov       <- "data/derived/country_covariates.csv"
path_who_used  <- "tab/060-who_harmonisation.csv"
dir_tables     <- "tab"
dir_figures    <- "fig"

year_target <- 2027L
reference_age <- 15L               # trajectories are on the 15+ scale
countries_per_page <- 30L
col_product <- c(ST = "#257de0", NVP = "#f47230")   # validated categorical pair
ink_secondary <- "#666666"

# Plausibility thresholds (documented in the SitRep text).
flag_nvp_ratio      <- 2      # 2027 median > 2 x latest observed value
flag_nvp_min_last   <- 1      # ... only when the latest value is >= 1%
flag_nvp_upper      <- 25     # 95% upper bound in 2027 above 25%
flag_st_change_pp   <- 5      # |2027 median - latest observation| > 5 pp
flag_width_pp       <- 15     # 95% interval wider than 15 pp in 2027

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
st_traj  <- fread(path_st_traj)
nvp_traj <- fread(path_nvp_traj)
st_draws <- as.data.table(readRDS(path_st_draws))
nvp_draws <- as.data.table(readRDS(path_nvp_draws))
obs <- fread(path_obs)
cov <- fread(path_cov, select = c("iso", "start_year", "region_who"))
pop <- fread(path_pop)[age_from == reference_age, .(iso, year, pop)]

stopifnot(uniqueN(st_traj$iso) == 174L, uniqueN(nvp_traj$iso) == 174L,
          !anyDuplicated(st_traj, by = c("iso", "year")),
          !anyDuplicated(nvp_traj, by = c("iso", "year")),
          all(cov$iso %in% pop$iso),
          pop[year %in% 2004:2027, .N, by = iso][, all(N == 24L)])

# Country tables and figures: ST from the NVP start year (target period).
# The full ST draws (2000-2027, all countries) are kept for the user totals.
st_traj <- st_traj[year >= start_year]

# ------------------------------------------------------------------------------
# 2. Prevalence in 2027 by country
# ------------------------------------------------------------------------------
latest_obs <- obs[, .SD[year == max(year)][1], by = .(iso, product),
                  .SDcols = c("year", "prv", "source_type")]
setnames(latest_obs, c("year", "prv", "source_type"),
         c("last_obs_year", "last_obs_prv", "last_obs_source"))
prev_2027 <- rbind(
  st_traj[year == year_target, .(iso, product = "ST", prv_median, prv_lo95, prv_hi95,
                                 n_obs = n_obs_st, data_tier = NA_character_)],
  nvp_traj[year == year_target, .(iso, product = "NVP", prv_median, prv_lo95, prv_hi95,
                                  n_obs = n_obs_nvp, data_tier)]
)
prev_2027 <- merge(prev_2027, latest_obs, by = c("iso", "product"), all.x = TRUE)
prev_2027 <- merge(prev_2027, cov[, .(iso, region_who)], by = "iso")
setorder(prev_2027, product, iso)
fwrite(prev_2027, file.path(dir_tables, "080-prevalence_2027.csv"))

# ------------------------------------------------------------------------------
# 3. Users aged 15+ (millions), summed over the analysed countries
# ------------------------------------------------------------------------------
# Draw by draw: users = prevalence x population 15+, then summed over the
# countries of the area; quantiles of the sums give the intervals (this keeps
# the correlation between countries that comes from shared parameters).
# NVP draws exist only from the start year; earlier years contribute 0.
users_draws <- function(draws, product) {
  d <- merge(draws, pop, by = c("iso", "year"))
  d <- merge(d, cov[, .(iso, region_who)], by = "iso")
  d[, users := p * pop]
  rbind(d[, .(area = "All analysed countries", users = sum(users)), by = .(year, draw)],
        d[, .(users = sum(users)), by = .(area = region_who, year, draw)])[, product := product][]
}
years_users <- 2010:year_target
u <- rbind(users_draws(st_draws[year %in% years_users], "ST"),
           users_draws(nvp_draws[year %in% years_users], "NVP"))
users <- u[, .(users_m_median = median(users) / 1e6,
               users_m_lo95 = quantile(users, 0.025) / 1e6,
               users_m_hi95 = quantile(users, 0.975) / 1e6), by = .(product, area, year)]
# Population 15+ of the countries summed (denominator), for the
# population-weighted prevalence.
pop_area <- merge(pop[year %in% years_users], cov[, .(iso, region_who)], by = "iso")
pop_area <- rbind(pop_area[, .(area = "All analysed countries", pop = sum(pop)), by = year],
                  pop_area[, .(pop = sum(pop)), by = .(area = region_who, year)])
users <- merge(users, pop_area, by = c("area", "year"))
users[, `:=`(prv_weighted = users_m_median * 1e6 / pop * 100,
             prv_weighted_lo95 = users_m_lo95 * 1e6 / pop * 100,
             prv_weighted_hi95 = users_m_hi95 * 1e6 / pop * 100,
             pop_15plus_m = pop / 1e6, pop = NULL)]
setorder(users, product, area, year)
fwrite(users, file.path(dir_tables, "080-users_15plus.csv"))
print(users[area == "All analysed countries" & year %in% c(2015, 2020, 2024, 2027)])

# ------------------------------------------------------------------------------
# 4. Plausibility checks of the extrapolation
# ------------------------------------------------------------------------------
p27 <- copy(prev_2027)
p27[, width95 := prv_hi95 - prv_lo95]
flags <- rbind(
  p27[product == "NVP" & last_obs_prv >= flag_nvp_min_last &
        prv_median > flag_nvp_ratio * last_obs_prv,
      .(iso, product, check = sprintf("NVP 2027 median > %gx latest observation", flag_nvp_ratio))],
  p27[product == "NVP" & prv_hi95 > flag_nvp_upper,
      .(iso, product, check = sprintf("NVP 2027 upper 95%% bound > %g%%", flag_nvp_upper))],
  p27[product == "ST" & abs(prv_median - last_obs_prv) > flag_st_change_pp,
      .(iso, product, check = sprintf("ST |2027 median - latest observation| > %g pp", flag_st_change_pp))],
  p27[width95 > flag_width_pp,
      .(iso, product, check = sprintf("95%% interval in 2027 wider than %g pp", flag_width_pp))]
)
flags <- merge(flags, p27[, .(iso, product, prv_median, prv_lo95, prv_hi95, n_obs,
                              data_tier, last_obs_year, last_obs_prv, last_obs_source)],
               by = c("iso", "product"))
fwrite(flags, file.path(dir_tables, "080-plausibility_flags.csv"))
flag_summary <- flags[, .(countries = uniqueN(iso), iso = paste(sort(iso), collapse = ", ")),
                      by = .(product, check)]
fwrite(flag_summary, file.path(dir_tables, "080-plausibility_summary.csv"))
print(flag_summary)
# Range of 2027 medians against the range of all observations.
print(p27[, .(min_median = min(prv_median), max_median = max(prv_median),
              max_hi95 = max(prv_hi95)), by = product])
print(obs[, .(max_observed = max(prv)), by = product])

# ------------------------------------------------------------------------------
# 5. Figures
# ------------------------------------------------------------------------------
theme_sitrep <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.25),
        axis.text = element_text(colour = ink_secondary),
        axis.title = element_text(colour = ink_secondary),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "top", plot.title.position = "plot")

# Observations as used by the models: replace the WHO ST records by the
# harmonised values from 060 and add the WHO values added there.
who_used <- fread(path_who_used)
stopifnot(all(obs[product == "ST" & source_type == "who_modelled" & year >= 2000, id] %in% who_used$id))
obs_plot <- rbind(
  obs[!(product == "ST" & source_type == "who_modelled"), .(iso, product, year, prv, source_type)],
  who_used[, .(iso, product = "ST", year, prv = prv_used, source_type = "who_modelled")]
)
obs_plot[, source_group := fcase(source_type == "who_modelled", "WHO modelled estimate",
                                 source_type == "eurobarometer", "Eurobarometer",
                                 default = "Other survey")]
shape_values <- c("WHO modelled estimate" = 15, "Other survey" = 16, "Eurobarometer" = 1)

plot_pages <- function(traj, product_name, subtitle) {
  isos <- sort(unique(traj$iso))
  pages <- split(isos, ceiling(seq_along(isos) / countries_per_page))
  for (k in seq_along(pages)) {
    tr <- traj[iso %in% pages[[k]]]
    ob <- obs_plot[product == product_name & iso %in% pages[[k]] & year >= 2004]
    g <- ggplot(tr, aes(year)) +
      geom_ribbon(aes(ymin = prv_lo95, ymax = prv_hi95), fill = col_product[[product_name]], alpha = 0.18) +
      geom_ribbon(aes(ymin = prv_lo80, ymax = prv_hi80), fill = col_product[[product_name]], alpha = 0.28) +
      geom_line(aes(y = prv_median), colour = col_product[[product_name]], linewidth = 0.6) +
      geom_vline(xintercept = 2025.5, colour = "#c2c2c2", linewidth = 0.3, linetype = "dashed") +
      geom_point(data = ob, aes(y = prv, shape = source_group), size = 1.3, colour = "#191919") +
      scale_shape_manual(values = shape_values, name = "Observation:") +
      facet_wrap(~ iso, ncol = 6, scales = "free_y") +
      scale_x_continuous(breaks = c(2010, 2018, 2027)) +
      expand_limits(y = 0) +
      labs(title = sprintf("%s prevalence, current use, population 15+ (page %d of %d)",
                           product_name, k, length(pages)),
           subtitle = subtitle, x = "Year", y = "Prevalence (%)") +
      theme_sitrep
    ggsave(file.path(dir_figures, sprintf("080-%s_trajectories_p%d.png", tolower(product_name), k)),
           g, width = 11, height = 9.5, dpi = 150, bg = "white")
  }
}
plot_pages(st_traj, "ST",
           "Line: posterior median; bands: 80% and 95% intervals; dashed line: end of data (2025). From NVP start year.")
plot_pages(nvp_traj, "NVP",
           paste("Line: posterior median; bands: 80% and 95% intervals; dashed line: end of data (2025).",
                 "Scale of non-Eurobarometer surveys; Eurobarometer points as reported."))

g_users <- ggplot(users[area == "All analysed countries"],
                  aes(year, users_m_median, colour = product, fill = product)) +
  geom_ribbon(aes(ymin = users_m_lo95, ymax = users_m_hi95), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = col_product, name = NULL) +
  scale_fill_manual(values = col_product, name = NULL) +
  facet_wrap(~ product, scales = "free_y") +
  expand_limits(y = 0) +
  labs(title = "Users aged 15+ in the 174 analysed countries",
       subtitle = "Posterior median and 95% interval; population: UN WPP 2024",
       x = "Year", y = "Users (millions)") +
  theme_sitrep + theme(legend.position = "none")
ggsave(file.path(dir_figures, "080-users_15plus.png"), g_users, width = 8, height = 3.6,
       dpi = 150, bg = "white")
