# ------------------------------------------------------------------------------
# Reconstructed ST and NVP trajectories to 2027: combined country figures
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Same country trajectory figures as in 080, but with ST and NVP on one
#   panel per country (one shared y axis per panel), so that the two
#   products can be compared directly. Conventions follow 080:
#     - target period only (from the country's NVP start year), for both
#       products;
#     - line: posterior median; bands: 80% and 95% intervals;
#     - observations as used by the models: surveys as reported, WHO ST
#       estimates after the harmonisation to the 2025 edition (060);
#     - NVP trajectory on the reference scale (15+, non-Eurobarometer
#       surveys); Eurobarometer points as reported.
#   Reporting rule (SitRep decision 2026-12-18): the main figures show the
#   countries with at least one NVP record. The countries without NVP data,
#   whose NVP trajectory rests entirely on information borrowed from other
#   countries (covariates, region, shared curve), are drawn on separate
#   supplementary pages; they still enter the regional and global totals.
#   The y axis is linear and free per country; where ST is much higher than
#   NVP the NVP curve sits near the bottom of the panel (no secondary axis,
#   so the two products stay on the same, comparable scale). A log-scale
#   version shows NVP better where it is far below ST.
#
# Inputs
#   data/derived/st_trajectories.csv     065 (WHO 2025; 060 for 9 countries)
#   data/derived/nvp_trajectories.csv    070
#   data/derived/panel_observations.csv  030
#   tab/060-who_harmonisation.csv        WHO ST values used by the model  060
#
# Outputs
#   fig/120-st_nvp_trajectories_pN.png      ST and NVP, linear y, 30 countries/page,
#                                           countries with NVP data
#   fig/120-st_nvp_trajectories_log_pN.png  same, log y (floor 0.1%)
#   fig/120-supp_st_nvp_trajectories_pN.png, _log_pN.png
#                                           same, countries without NVP data
#                                           (supplement)
#
# Usage: Rscript 120-trajectories-combined.r [linear] [log]   (default: both)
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
path_st_traj  <- "data/derived/st_trajectories.csv"
path_nvp_traj <- "data/derived/nvp_trajectories.csv"
path_obs      <- "data/derived/panel_observations.csv"
path_who_used <- "tab/060-who_harmonisation.csv"
dir_figures   <- "fig"

countries_per_page <- 30L
year_data_end <- 2025L
col_product <- c(ST = "#f47230", NVP = "#257de0")   # same pair as in 080
ink_secondary <- "#666666"

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
cols_traj <- c("iso", "year", "prv_median", "prv_lo95", "prv_hi95",
               "prv_lo80", "prv_hi80", "start_year")
st_traj  <- fread(path_st_traj, select = cols_traj)
nvp_traj <- fread(path_nvp_traj, select = cols_traj)
obs <- fread(path_obs)
who_used <- fread(path_who_used)

stopifnot(uniqueN(st_traj$iso) == 174L, uniqueN(nvp_traj$iso) == 174L,
          setequal(st_traj$iso, nvp_traj$iso),
          !anyDuplicated(st_traj, by = c("iso", "year")),
          !anyDuplicated(nvp_traj, by = c("iso", "year")))

# Target period (from the NVP start year), as in 080.
traj <- rbind(st_traj[year >= start_year][, product := "ST"],
              nvp_traj[year >= start_year][, product := "NVP"])
traj[, product := factor(product, levels = names(col_product))]
start_year <- unique(traj[, .(iso, start_year)])
stopifnot(!anyDuplicated(start_year$iso))

# ------------------------------------------------------------------------------
# 2. Observations as used by the models
# ------------------------------------------------------------------------------
# Replace the WHO ST records by the harmonised values from 060 and add the
# WHO values added there (same as 080).
stopifnot(all(obs[product == "ST" & source_type == "who_modelled" & year >= 2000, id] %in% who_used$id))
obs_plot <- rbind(
  obs[!(product == "ST" & source_type == "who_modelled"), .(iso, product, year, prv, source_type)],
  who_used[, .(iso, product = "ST", year, prv = prv_used, source_type = "who_modelled")]
)
obs_plot <- merge(obs_plot, start_year, by = "iso")[year >= start_year]
obs_plot[, source_group := fcase(source_type == "who_modelled", "WHO modelled estimate",
                                 source_type == "eurobarometer", "Eurobarometer",
                                 default = "Other survey")]
obs_plot[, product := factor(product, levels = names(col_product))]
shape_values <- c("WHO modelled estimate" = 15, "Other survey" = 16, "Eurobarometer" = 1)

# Countries with at least one NVP record (main figures) and without
# (supplement).
iso_nvp_data <- sort(unique(obs[product == "NVP", iso]))
iso_no_data <- setdiff(sort(unique(traj$iso)), iso_nvp_data)
stopifnot(length(iso_nvp_data) == 89L, length(iso_no_data) == 85L)

# ------------------------------------------------------------------------------
# 3. Figures
# ------------------------------------------------------------------------------
theme_sitrep <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.25),
        axis.text = element_text(colour = ink_secondary),
        axis.title = element_text(colour = ink_secondary),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "top", plot.title.position = "plot")

# Log scale: values below log_floor (NVP before uptake, lower bounds, the few
# zero observations) are drawn at the floor; the axis starts there.
log_floor <- 0.1
log_breaks <- c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50)
cols_prv <- c("prv_median", "prv_lo95", "prv_hi95", "prv_lo80", "prv_hi80")

plot_pages <- function(y_scale = c("linear", "log"), set = c("main", "supp")) {
  y_scale <- match.arg(y_scale)
  set <- match.arg(set)
  set_iso <- if (set == "main") iso_nvp_data else iso_no_data
  tr_all <- traj[iso %in% set_iso]
  ob_all <- obs_plot[iso %in% set_iso]
  subtitle <- paste("Line: posterior median; bands: 80% and 95% intervals; dashed line: end of data (2025).",
                    "From NVP start year. NVP on the scale of non-Eurobarometer surveys;",
                    "Eurobarometer points as reported.")
  title_set <- if (set == "main") "countries with NVP data" else
    "countries without NVP data (NVP from covariates and other countries only)"
  if (set == "supp") subtitle <- paste0(subtitle,
    "\nNVP trajectories are hypothetical: no NVP observation; in most African countries the covariates lie outside the range of the countries that inform the model.")
  if (y_scale == "log") {
    tr_all[, (cols_prv) := lapply(.SD, pmax, log_floor), .SDcols = cols_prv]
    ob_all[, prv := pmax(prv, log_floor)]
    subtitle <- paste0(subtitle, sprintf("\nLog scale; values below %g%% (incl. zero observations) drawn at %g%%.",
                                         log_floor, log_floor))
    y_layer <- scale_y_log10(breaks = log_breaks, labels = format(log_breaks, drop0trailing = TRUE, trim = TRUE))
    file_pattern <- "120-st_nvp_trajectories_log_p%d.png"
  } else {
    y_layer <- expand_limits(y = 0)
    file_pattern <- "120-st_nvp_trajectories_p%d.png"
  }
  if (set == "supp") file_pattern <- sub("^120-", "120-supp_", file_pattern)
  # Remove pages of an earlier run of this set, so no stale page remains.
  old <- list.files(dir_figures, full.names = TRUE,
                    pattern = sprintf("^%s$", sub("%d", "[0-9]+", gsub("\\.", "\\\\.", file_pattern), fixed = TRUE)))
  file.remove(old)
  isos <- sort(unique(tr_all$iso))
  pages <- split(isos, ceiling(seq_along(isos) / countries_per_page))
  for (k in seq_along(pages)) {
    tr <- tr_all[iso %in% pages[[k]]]
    ob <- ob_all[iso %in% pages[[k]]]
    g <- ggplot(tr, aes(year, group = product)) +
      geom_ribbon(aes(ymin = prv_lo95, ymax = prv_hi95, fill = product), alpha = 0.16) +
      geom_ribbon(aes(ymin = prv_lo80, ymax = prv_hi80, fill = product), alpha = 0.26) +
      geom_line(aes(y = prv_median, colour = product), linewidth = 0.6) +
      geom_vline(xintercept = year_data_end + 0.5, colour = "#c2c2c2",
                 linewidth = 0.3, linetype = "dashed") +
      geom_point(data = ob, aes(y = prv, shape = source_group, colour = product),
                 size = 1.3, stroke = 0.5) +
      scale_colour_manual(values = col_product, name = "Product:", drop = FALSE) +
      scale_fill_manual(values = col_product, guide = "none", drop = FALSE) +
      scale_shape_manual(values = shape_values, name = "Observation:") +
      guides(colour = guide_legend(order = 1, override.aes = list(shape = NA, linewidth = 1)),
             shape = guide_legend(order = 2, override.aes = list(colour = "#191919"))) +
      facet_wrap(~ iso, ncol = 6, scales = "free_y") +
      scale_x_continuous(breaks = c(2010, 2018, 2027)) +
      y_layer +
      labs(title = sprintf("ST and NVP prevalence, current use, population 15+, %s (page %d of %d)",
                           title_set, k, length(pages)),
           subtitle = subtitle, x = "Year", y = "Prevalence (%)") +
      theme_sitrep
    ggsave(file.path(dir_figures, sprintf(file_pattern, k)),
           g, width = 11, height = 9.5, dpi = 150, bg = "white")
  }
  cat(sprintf("Written %d pages (%s scale, %s) to %s\n", length(pages), y_scale, set, dir_figures))
}

# Scales to draw: command-line arguments ("linear", "log"); default both.
y_scales <- commandArgs(trailingOnly = TRUE)
if (length(y_scales) == 0L) y_scales <- c("linear", "log")
for (y_scale in y_scales) for (set in c("main", "supp")) plot_pages(y_scale, set)
