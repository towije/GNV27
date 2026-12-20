# ------------------------------------------------------------------------------
# Main ST series: WHO 2025-edition estimates, supplemented by the ST model
# Created by: Tomasz Jerzyński
# Date: 2026-12-18
#
# Purpose
#   Decision 2026-12-18 (reviewer comment 5): the main smoking (ST) series are
#   the WHO 2025-edition modelled estimates (GHO), not the reconstruction of
#   060. About 85% of the observations of 060 are WHO estimates, so 060 adds
#   little information to WHO, and its narrower intervals treat the annual
#   WHO estimates of a country as independent, which they are not (one WHO
#   model run). 060 is kept as a sensitivity analysis.
#
#   Method
#     - Countries with a GHO series (165): GHO years 2000, 2005, 2007, 2010,
#       2015, 2020, 2022-2025 (estimates) and 2030 (projection). Other years
#       are interpolated linearly on the logit scale, values and 95% bounds
#       alike (as in 060 and 150); 2026-2027 lie between the 2025 estimate
#       and the 2030 projection.
#     - Draws: logit p[c,t] = logit(WHO value) + z[c] * se[c,t], with
#       se = (logit hi - logit lo) / (2 x 1.96) and one standard-normal z per
#       country and draw. The error is fully correlated over the years of a
#       country (WHO revises the level of a whole series rather than single
#       years) and independent between countries (WHO publishes no
#       covariances). With full correlation the uncertainty of a change over
#       time within a country is understated; the level is not.
#     - Countries without a GHO series (9: BRB, DOM, ERI, NAM, TTO, TWN, VCT,
#       VEN, YEM): draws of the ST model (060, main fit).
#
# Inputs
#   data/derived/st_who_gho.csv                035-who-st-estimates.r
#   data/derived/st_model_trajectories.csv     060-trend-model-st.r (main)
#   data/derived/st_model_trajectory_draws.rds 060-trend-model-st.r (main)
#
# Outputs
#   data/derived/st_trajectories.csv       country x year 2000-2027: median,
#                                          80% and 95% intervals (%), with
#                                          the columns of the 060 output and
#                                          `st_source`
#   data/derived/st_trajectory_draws.rds   1000 draws per country-year
#                                          (iso, year, draw, p)
#   tab/065-st_sources.csv                 source of the series by country
#
# Dependencies: R package data.table.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_gho         <- "data/derived/st_who_gho.csv"
path_model_traj  <- "data/derived/st_model_trajectories.csv"
path_model_draws <- "data/derived/st_model_trajectory_draws.rds"
path_out_traj    <- "data/derived/st_trajectories.csv"
path_out_draws   <- "data/derived/st_trajectory_draws.rds"
path_out_sources <- "tab/065-st_sources.csv"
years <- 2000:2027
seed  <- 20261218L

# ------------------------------------------------------------------------------
# 1. Load and check
# ------------------------------------------------------------------------------
gho <- fread(path_gho)[, .(iso, year, prv, prv_lo, prv_hi)]
model_traj <- fread(path_model_traj)
model_draws <- as.data.table(readRDS(path_model_draws))
n_draws <- uniqueN(model_draws$draw)

stopifnot(!anyDuplicated(gho, by = c("iso", "year")),
          gho[, all(prv_lo > 0 & prv_lo <= prv & prv <= prv_hi & prv_hi < 100)],
          gho[, .(ok = min(year) <= 2000L & max(year) >= 2030L), by = iso][, all(ok)],
          uniqueN(model_traj$iso) == 174L, n_draws == 1000L,
          setequal(range(model_traj$year), range(years)))
iso_all <- sort(unique(model_traj$iso))
iso_who <- intersect(iso_all, gho$iso)
iso_model <- setdiff(iso_all, iso_who)
message("ST series: WHO 2025 for ", length(iso_who), " countries, model 060 for ",
        length(iso_model), " (", paste(iso_model, collapse = ", "), ")")
stopifnot(length(iso_who) == 165L, length(iso_model) == 9L)

# ------------------------------------------------------------------------------
# 2. Annual WHO series and logit-scale SE
# ------------------------------------------------------------------------------
who_annual <- gho[iso %in% iso_who, {
  interp <- function(x) approx(year, qlogis(x / 100), xout = years)$y
  .(year = years, logit_mid = interp(prv), logit_lo = interp(prv_lo),
    logit_hi = interp(prv_hi), gho_year = years %in% year)
}, by = iso]
who_annual[, se_logit := (logit_hi - logit_lo) / (2 * qnorm(0.975))]
stopifnot(!anyNA(who_annual), who_annual[, all(se_logit > 0)])

# ------------------------------------------------------------------------------
# 3. Draws
# ------------------------------------------------------------------------------
set.seed(seed)
z <- CJ(iso = iso_who, draw = seq_len(n_draws))
z[, z := rnorm(.N)]
who_draws <- merge(who_annual[, .(iso, year, logit_mid, se_logit)], z,
                   by = "iso", allow.cartesian = TRUE)
who_draws[, p := plogis(logit_mid + z * se_logit)]
draws <- rbind(who_draws[, .(iso, year, draw, p)],
               model_draws[iso %in% iso_model, .(iso, year, draw, p)])
setorder(draws, iso, year, draw)
stopifnot(nrow(draws) == length(iso_all) * length(years) * n_draws, !anyNA(draws$p))

# ------------------------------------------------------------------------------
# 4. Summary in the format of the 060 output
# ------------------------------------------------------------------------------
traj <- draws[, .(prv_median = median(p) * 100,
                  prv_lo95 = quantile(p, 0.025) * 100, prv_hi95 = quantile(p, 0.975) * 100,
                  prv_lo80 = quantile(p, 0.10) * 100, prv_hi80 = quantile(p, 0.90) * 100),
              by = .(iso, year)]
# WHO countries: the median is the published (or interpolated) value itself.
traj <- merge(traj, who_annual[, .(iso, year, who_prv = plogis(logit_mid) * 100)],
              by = c("iso", "year"), all.x = TRUE)
traj[!is.na(who_prv), prv_median := who_prv][, who_prv := NULL]
meta_cols <- setdiff(names(model_traj),
                     c("prv_median", "prv_lo95", "prv_hi95", "prv_lo80", "prv_hi80"))
traj <- merge(traj, model_traj[, ..meta_cols], by = c("iso", "year"))
traj[, st_source := fifelse(iso %in% iso_who, "WHO 2025 (GHO)", "ST model (060)")]
# For WHO countries, years after 2025 are WHO projections.
traj[iso %in% iso_who, extrapolated := year > 2025L]
setorder(traj, iso, year)
stopifnot(nrow(traj) == length(iso_all) * length(years), !anyNA(traj$prv_median))

sources <- traj[year == 2027L, .(iso, st_source, prv_2027 = prv_median,
                                 lo95 = prv_lo95, hi95 = prv_hi95)]
sources <- merge(sources, model_traj[year == 2027L, .(iso, model_2027 = prv_median,
                                                      model_lo95 = prv_lo95,
                                                      model_hi95 = prv_hi95)], by = "iso")

fwrite(traj, path_out_traj)
saveRDS(draws, path_out_draws, compress = "xz")
fwrite(sources, path_out_sources)
cat("\nWidth of the 95% interval in 2027 (pp), WHO vs model 060, WHO countries:\n")
print(sources[st_source == "WHO 2025 (GHO)",
              .(median_width_who = median(hi95 - lo95),
                median_width_model = median(model_hi95 - model_lo95))])
message("Written: ", path_out_traj, ", ", path_out_draws, ", ", path_out_sources)
