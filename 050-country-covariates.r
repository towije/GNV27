# ------------------------------------------------------------------------------
# Country covariates for the trend model
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Build one row of country-level covariates for each of the 174 panel
#   countries (SitRep document, step 3 "Kowarianty krajowe"), plus the
#   population denominators needed to turn prevalence into user counts up to
#   2027. Covariates enter the trend model (step 4) as predictors of the mean
#   NVP saturation level K. K is a time-invariant country trait, so every
#   time-varying indicator is summarised over a fixed window (2015-2024).
#
#   Core covariates (main model):
#     - GNI per capita, Atlas method (log, geometric mean over the window),
#     - smoking-tobacco (ST) prevalence in the NVP start year (WHO modelled
#       estimate, current tobacco smoking, crude, both sexes, 15+),
#     - region (World Bank and WHO), as a grouping level for K,
#     - NVP legal status (already in the panel; time-invariant by decision).
#   Sensitivity covariates (one at a time in place of / next to GNI):
#     - GNI per capita, PPP; urban population share; internet users share;
#       youth share (15-24 among 15+); NVP imports per adult (COMTRADE).
#
# Data sources (downloaded once and cached in data/external/; delete a cached
# file or set refresh_downloads <- TRUE to download again; every download
# writes a <file>.source.txt sidecar with the URL and the download time)
#   World Bank WDI API (R package WDI): indicators and country metadata.
#   IMF World Economic Outlook DataMapper API: GDP per capita, current USD
#     (NGDPDPC); used only to fill GNI gaps (TWN is not in WDI).
#   WHO Global Health Observatory API: WHO regions. The WHO modelled ST
#     series (M_Est_smk_curr) is downloaded by 035-who-st-estimates.r.
#   UN World Population Prospects 2024, population by single age, 1 July,
#     estimates 1950-2023 + medium variant 2024-2100. Only the rows for panel
#     countries and years 2000-2030 are kept (the full files are ~130 MB).
#
# Inputs
#   data/derived/panel_countries.csv      030-analysis-panel.r
#   data/derived/panel_observations.csv   030-analysis-panel.r
#   data/derived/st_who_gho.csv           035-who-st-estimates.r (WHO
#                                         modelled ST series, 2025 edition)
#
# Outputs
#   data/derived/country_covariates.csv   one row per panel country (174):
#                                         covariates, their source and fill
#                                         method
#   data/derived/population_wpp.csv       population aged age_from+ by country
#                                         and year 2000-2030 (persons), for
#                                         every age_min in the panel and 0+
#   tab/050-coverage.csv                  countries with a value, by
#                                         covariate and fill method
#   tab/050-gap_fills.csv                 every filled or assumed value
#   tab/050-covariate_correlations.csv    Spearman correlations (all
#                                         countries; countries with >=2 NVP
#                                         points)
#   tab/050-population_check.csv          WPP vs WDI total population, 2022
#   tab/050-download_log.csv              URL and time of every cached file
#   fig/050-covariates_vs_nvp.png         latest NVP prevalence vs covariates
#
# Dependencies: R packages data.table, ggplot2, WDI, jsonlite, R.utils
#   (fread of .gz). Internet access on the first run.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
library(ggplot2)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_panel_countries <- "data/derived/panel_countries.csv"
path_panel_obs       <- "data/derived/panel_observations.csv"
path_st_who_gho      <- "data/derived/st_who_gho.csv"

dir_external <- "data/external"
dir_derived  <- "data/derived"
dir_tables   <- "tab"
dir_figures  <- "fig"
for (d in c(dir_external, dir_derived, dir_tables, dir_figures)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# Cached raw downloads (preserved as downloaded; WPP as a row subset).
path_wdi_raw     <- file.path(dir_external, "wdi_indicators.csv")
path_wdi_meta    <- file.path(dir_external, "wdi_country_metadata.csv")
path_imf_raw     <- file.path(dir_external, "imf_weo_ngdpdpc.csv")
path_gho_regions <- file.path(dir_external, "who_gho_country_regions.csv")
path_wpp_raw     <- file.path(dir_external, "wpp2024_single_age_panel_2000_2030.csv")

path_out_covariates <- file.path(dir_derived, "country_covariates.csv")
path_out_population <- file.path(dir_derived, "population_wpp.csv")

# TRUE forces a new download of every external source (results may then
# change, because WDI and WHO revise past values).
refresh_downloads <- FALSE

# Window over which time-varying covariates are summarised into one country
# value. It covers the years in which most NVP observations were made
# (2015 onwards) and ends at the last year with nearly complete WDI data.
covariate_window <- 2015:2024

# WDI indicators. Atlas GNI is the main income covariate (decision of
# 2026-12-03); PPP is a sensitivity variant (more gaps). NY.GDP.PCAP.CD is
# downloaded only to check the GNI/GDP ratio used when filling gaps from IMF
# GDP. SP.POP.TOTL is used only to cross-check WPP.
wdi_indicators <- c(
  gni_atlas   = "NY.GNP.PCAP.CD",
  gni_ppp     = "NY.GNP.PCAP.PP.CD",
  gdp_pc_usd  = "NY.GDP.PCAP.CD",
  urban_pct   = "SP.URB.TOTL.IN.ZS",
  internet_pct = "IT.NET.USER.ZS",
  pop_total_wdi = "SP.POP.TOTL"
)
wdi_years <- 2000:2025

# WPP 2024 CSV files (population by single age and sex, 1 July, thousands).
wpp_base_url <- paste0("https://population.un.org/wpp/assets/Excel%20Files/",
                       "1_Indicator%20(Standard)/CSV_FILES/")
wpp_files <- c("WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz",
               "WPP2024_PopulationBySingleAgeSex_Medium_2024-2100.csv.gz")
wpp_years <- 2000:2030

imf_url         <- "https://www.imf.org/external/datamapper/api/v1/NGDPDPC"
gho_regions_url <- "https://ghoapi.azureedge.net/api/DIMENSION/COUNTRY/DimensionValues"

# Countries absent from WDI metadata get region and income group by
# assumption. Taiwan is not in the WDI API; the World Bank classification
# table lists "Taiwan, China" as high income in East Asia & Pacific. Taiwan
# is not a WHO member, so it has no WHO region; the Western Pacific region is
# assumed (geographic neighbours CHN, JPN, KOR are in WPR).
manual_country_meta <- data.table(
  iso        = "TWN",
  region_wb  = "East Asia & Pacific",
  income_wb  = "High income",
  region_who = "WPR"
)

# Colours for the legal status (dataviz reference palette, categorical slots
# 1-3, in fixed order). Shapes give a second, non-colour encoding.
legal_colours <- c(allowed = "#257de0", banned = "#f47230",
                   no_law_or_no_info = "#00b894")
legal_shapes  <- c(allowed = 16, banned = 17, no_law_or_no_info = 15)
legal_labels  <- c(allowed = "Allowed", banned = "Banned",
                   no_law_or_no_info = "No specific law / no information")

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

# Write a sidecar file recording where and when a cached file was downloaded.
write_source_note <- function(path, url) {
  writeLines(c(paste("url:", url),
               paste("downloaded_at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))),
             paste0(path, ".source.txt"))
}

# Logit and inverse logit for prevalence in percent.
logit_pct     <- function(p) qlogis(p / 100)
inv_logit_pct <- function(x) 100 * plogis(x)

# Geometric mean of positive values (NA if none). GNI enters the model on
# the log scale, so the window summary is the mean of logs.
geo_mean <- function(x) {
  x <- x[!is.na(x) & x > 0]
  if (length(x) == 0) NA_real_ else exp(mean(log(x)))
}
mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

# ------------------------------------------------------------------------------
# 1. Panel countries
# ------------------------------------------------------------------------------
# The covariate table must have exactly one row per panel country.
panel_countries <- fread(path_panel_countries)
panel_obs       <- fread(path_panel_obs)
stopifnot(nrow(panel_countries) == 174L,
          uniqueN(panel_countries$iso) == nrow(panel_countries),
          !anyNA(panel_countries$start_year))
panel_iso <- sort(panel_countries$iso)

# Age thresholds for population denominators: every age_min in the panel,
# plus 0 (total population), 15 and 18.
age_from_values <- sort(unique(c(0L, 15L, 18L, panel_obs$age_min)))
cat("Age thresholds for population denominators:", age_from_values, "\n")

# ------------------------------------------------------------------------------
# 2. Downloads (cached)
# ------------------------------------------------------------------------------

# 2a. WDI indicators and country metadata (region, income group). The WDI
# package queries the World Bank API; "all" returns countries and aggregates,
# aggregates are dropped later by the join on panel ISO codes.
if (refresh_downloads || !file.exists(path_wdi_raw)) {
  wdi_raw <- as.data.table(WDI::WDI(country = "all", indicator = wdi_indicators,
                                    start = min(wdi_years), end = max(wdi_years),
                                    extra = TRUE))
  fwrite(wdi_raw, path_wdi_raw)
  write_source_note(path_wdi_raw,
                    paste("World Bank WDI API via R package WDI:",
                          paste(wdi_indicators, collapse = ", ")))
}
wdi_raw <- fread(path_wdi_raw)

if (refresh_downloads || !file.exists(path_wdi_meta)) {
  wdi_meta_raw <- unique(wdi_raw[, .(iso3c, country, region, income, lending)])
  fwrite(wdi_meta_raw, path_wdi_meta)
  write_source_note(path_wdi_meta, "World Bank WDI API via R package WDI (extra = TRUE)")
}
wdi_meta_raw <- fread(path_wdi_meta)

# 2b. IMF WEO GDP per capita, current USD. The DataMapper API returns all
# countries at once as nested JSON (indicator -> country -> year -> value).
if (refresh_downloads || !file.exists(path_imf_raw)) {
  imf_json <- jsonlite::fromJSON(imf_url)
  imf_list <- imf_json$values$NGDPDPC
  imf_raw <- rbindlist(lapply(names(imf_list), function(iso) {
    v <- unlist(imf_list[[iso]])
    data.table(iso = iso, year = as.integer(names(v)), gdp_pc_imf = as.numeric(v))
  }))
  fwrite(imf_raw, path_imf_raw)
  write_source_note(path_imf_raw, imf_url)
}
imf_raw <- fread(path_imf_raw)

# 2c. WHO regions (WHO GHO).

if (refresh_downloads || !file.exists(path_gho_regions)) {
  gho_regions_raw <- as.data.table(jsonlite::fromJSON(gho_regions_url)$value)
  fwrite(gho_regions_raw, path_gho_regions)
  write_source_note(path_gho_regions, gho_regions_url)
}
gho_regions_raw <- fread(path_gho_regions)

# 2d. UN WPP 2024 single-age population. The full files are downloaded to a
# temporary directory; only rows for panel countries and 2000-2030 are kept,
# with all original columns unchanged.
if (refresh_downloads || !file.exists(path_wpp_raw)) {
  wpp_parts <- lapply(wpp_files, function(f) {
    tmp <- file.path(tempdir(), f)
    download.file(paste0(wpp_base_url, f), tmp, mode = "wb", quiet = TRUE)
    x <- fread(tmp)
    unlink(tmp)
    x[LocTypeName == "Country/Area" & ISO3_code %in% panel_iso & Time %in% wpp_years]
  })
  wpp_raw <- rbindlist(wpp_parts)
  fwrite(wpp_raw, path_wpp_raw)
  write_source_note(path_wpp_raw, paste0(wpp_base_url, wpp_files, collapse = " ; "))
}
wpp_raw <- fread(path_wpp_raw)

# Download log: one row per cached file, read from the sidecar notes.
download_log <- rbindlist(lapply(
  c(path_wdi_raw, path_wdi_meta, path_imf_raw, path_gho_regions,
    path_wpp_raw),
  function(p) {
    note <- readLines(paste0(p, ".source.txt"))
    data.table(file = p,
               url = sub("^url: ", "", note[1]),
               downloaded_at = sub("^downloaded_at: ", "", note[2]),
               rows = nrow(fread(p)))
  }))
fwrite(download_log, file.path(dir_tables, "050-download_log.csv"))

# ------------------------------------------------------------------------------
# 3. Population (UN WPP 2024)
# ------------------------------------------------------------------------------
# Every panel country must be in WPP with every year and 101 single ages
# (0-99 and 100+).
wpp <- wpp_raw[, .(iso = ISO3_code, year = Time, age = AgeGrpStart,
                   pop = PopTotal * 1000)]          # thousands -> persons
stopifnot(setequal(unique(wpp$iso), panel_iso),
          wpp[, .N, by = .(iso, year)][, all(N == 101L)],
          wpp[, uniqueN(year), by = iso][, all(V1 == length(wpp_years))],
          !anyNA(wpp$pop))

# Population aged age_from and over, for every threshold.
population_wpp <- rbindlist(lapply(age_from_values, function(a) {
  wpp[age >= a, .(age_from = a, pop = sum(pop)), by = .(iso, year)]
}))
setorder(population_wpp, iso, year, age_from)
population_wpp[, source := fifelse(year <= 2023, "WPP2024 estimate",
                                   "WPP2024 medium-variant projection")]
fwrite(population_wpp, path_out_population)

# Youth share: population 15-24 as a share of population 15+, averaged over
# the covariate window. NVP use is concentrated in younger adults.
youth_share <- wpp[year %in% covariate_window,
                   .(share = sum(pop[age >= 15 & age <= 24]) / sum(pop[age >= 15])),
                   by = .(iso, year)][, .(youth_share_pct = 100 * mean(share)), by = iso]

# Cross-check: WPP total population vs WDI SP.POP.TOTL (WDI is itself based
# on WPP but is revised separately). Large differences flag a code mismatch.
population_check <- merge(
  population_wpp[year == 2022 & age_from == 0, .(iso, pop_wpp = pop)],
  wdi_raw[year == 2022, .(iso = iso3c, pop_wdi = pop_total_wdi)],
  by = "iso", all.x = TRUE)
population_check[, ratio_wpp_to_wdi := pop_wpp / pop_wdi]
population_check[, flag_diff_over_5pct := abs(ratio_wpp_to_wdi - 1) > 0.05]
setorder(population_check, -flag_diff_over_5pct, iso)
fwrite(population_check, file.path(dir_tables, "050-population_check.csv"))
cat("WPP vs WDI population 2022: median ratio",
    round(median(population_check$ratio_wpp_to_wdi, na.rm = TRUE), 3),
    "| countries with >5% difference:",
    population_check[flag_diff_over_5pct == TRUE, paste(iso, collapse = " ")],
    "| not in WDI:", population_check[is.na(pop_wdi), paste(iso, collapse = " ")], "\n")

# ------------------------------------------------------------------------------
# 4. Region and income group
# ------------------------------------------------------------------------------
# World Bank region and income group from WDI metadata; WHO region from GHO.
# Countries missing from either source take the manual assumptions above.
country_meta <- data.table(iso = panel_iso)
country_meta <- merge(country_meta,
                      wdi_meta_raw[, .(iso = iso3c, region_wb = region, income_wb = income)],
                      by = "iso", all.x = TRUE)
country_meta <- merge(country_meta,
                      gho_regions_raw[, .(iso = Code, region_who = ParentCode)],
                      by = "iso", all.x = TRUE)
# Empty strings from the CSV round-trip count as missing.
for (v in c("region_wb", "income_wb", "region_who")) {
  set(country_meta, which(country_meta[[v]] == ""), v, NA_character_)
}

gap_fills <- list()   # collects every filled or assumed value (section 9)
for (v in c("region_wb", "income_wb", "region_who")) {
  src <- paste0(v, "_source")
  country_meta[, (src) := fifelse(is.na(get(v)), NA_character_,
                                  if (v == "region_who") "WHO GHO" else "WDI metadata")]
  need <- country_meta[is.na(get(v)), iso]
  fill <- manual_country_meta[iso %in% need, c("iso", v), with = FALSE]
  if (nrow(fill) > 0) {
    country_meta[fill, on = "iso", c(v, src) := list(get(paste0("i.", v)), "manual assumption")]
    gap_fills[[length(gap_fills) + 1]] <- data.table(
      iso = fill$iso, covariate = v, value = as.character(fill[[v]]),
      method = "manual assumption (see manual_country_meta)")
  }
}
# Region and income group are needed for every country (grouping level and
# last-resort GNI fill).
stopifnot(!anyNA(country_meta[, .(region_wb, income_wb, region_who)]))

# ------------------------------------------------------------------------------
# 5. GNI per capita, Atlas method (main income covariate)
# ------------------------------------------------------------------------------
# Window summary = geometric mean of the available years. Countries without
# any WDI value in the window are filled in two steps:
#   (a) IMF GDP per capita (current USD) in the window, multiplied by the
#       country's own GNI/GDP ratio from years where both exist (ratio = 1 if
#       never observed together). IMF GDP uses market exchange rates and
#       Atlas GNI uses 3-year averaged rates; over a 10-year window the
#       difference is small relative to between-country differences.
#   (b) Otherwise the geometric mean of the country's WB income group.
wdi_panel <- wdi_raw[iso3c %in% panel_iso, .(iso = iso3c, year, gni_atlas, gni_ppp,
                                             urban_pct, internet_pct)]

gni <- wdi_panel[year %in% covariate_window,
                 .(gni_atlas = geo_mean(gni_atlas),
                   gni_atlas_years = sum(!is.na(gni_atlas)),
                   gni_ppp = geo_mean(gni_ppp),
                   gni_ppp_years = sum(!is.na(gni_ppp))),
                 by = iso]
gni <- merge(data.table(iso = panel_iso), gni, by = "iso", all.x = TRUE)
gni[is.na(gni_atlas_years), `:=`(gni_atlas_years = 0L, gni_ppp_years = 0L)]
gni[, gni_atlas_source := fifelse(!is.na(gni_atlas), "WDI", NA_character_)]

# (a) IMF fill.
gni_gdp_ratio <- merge(wdi_panel[, .(iso, year, gni_atlas)],
                       imf_raw[, .(iso, year, gdp_pc_imf)], by = c("iso", "year"))[
  !is.na(gni_atlas) & !is.na(gdp_pc_imf) & gdp_pc_imf > 0,
  .(ratio = exp(mean(log(gni_atlas / gdp_pc_imf))), ratio_years = .N), by = iso]
imf_window <- imf_raw[iso %in% panel_iso & year %in% covariate_window,
                      .(gdp_pc_imf = geo_mean(gdp_pc_imf),
                        imf_years = sum(!is.na(gdp_pc_imf))), by = iso]
imf_fill <- merge(imf_window[!is.na(gdp_pc_imf)], gni_gdp_ratio, by = "iso", all.x = TRUE)
imf_fill[is.na(ratio), `:=`(ratio = 1, ratio_years = 0L)]
imf_fill[, gni_imf := gdp_pc_imf * ratio]

need_imf <- gni[is.na(gni_atlas), iso]
fill_a <- imf_fill[iso %in% need_imf]
if (nrow(fill_a) > 0) {
  gni[fill_a, on = "iso", `:=`(gni_atlas = i.gni_imf,
                               gni_atlas_source = "IMF WEO GDP per capita x GNI/GDP ratio")]
  gap_fills[[length(gap_fills) + 1]] <- fill_a[, .(
    iso, covariate = "gni_atlas", value = sprintf("%.0f", gni_imf),
    method = sprintf("IMF GDP pc (%d years in window) x GNI/GDP ratio %.3f (%s)",
                     imf_years, ratio,
                     fifelse(ratio_years > 0, paste(ratio_years, "overlapping years"),
                             "no overlap, ratio set to 1")))]
}

# (b) Income-group fill.
gni <- merge(gni, country_meta[, .(iso, income_wb)], by = "iso")
group_means <- gni[gni_atlas_source == "WDI", .(gni_group = geo_mean(gni_atlas)), by = income_wb]
need_group <- gni[is.na(gni_atlas), iso]
if (length(need_group) > 0) {
  gni[group_means, on = "income_wb", gni_group := i.gni_group]
  gni[iso %in% need_group, `:=`(gni_atlas = gni_group,
                                gni_atlas_source = "WB income-group geometric mean")]
  gap_fills[[length(gap_fills) + 1]] <- gni[iso %in% need_group, .(
    iso, covariate = "gni_atlas", value = sprintf("%.0f", gni_atlas),
    method = paste("geometric mean of", income_wb, "countries"))]
  gni[, gni_group := NULL]
}
stopifnot(!anyNA(gni$gni_atlas))
gni[, log_gni_atlas := log(gni_atlas)]

# Check on the IMF fill: for countries that have both sources, compare the
# IMF-based value with WDI (median absolute log difference).
imf_check <- merge(gni[gni_atlas_source == "WDI", .(iso, gni_atlas)],
                   imf_fill[, .(iso, gni_imf)], by = "iso")
cat("IMF-based vs WDI Atlas GNI (countries with both):",
    nrow(imf_check), "countries, median |log difference| =",
    round(median(abs(log(imf_check$gni_imf / imf_check$gni_atlas))), 3), "\n")

# ------------------------------------------------------------------------------
# 6. Other WDI covariates (sensitivity; not filled)
# ------------------------------------------------------------------------------
# Urban and internet shares: arithmetic mean over the window. They are
# sensitivity covariates only, so gaps stay missing and are reported.
other_wdi <- wdi_panel[year %in% covariate_window,
                       .(urban_pct = mean_or_na(urban_pct),
                         internet_pct = mean_or_na(internet_pct)), by = iso]

# ------------------------------------------------------------------------------
# 7. ST prevalence in the NVP start year (WHO modelled, GHO)
# ------------------------------------------------------------------------------
# M_Est_smk_curr: WHO modelled current tobacco smoking, crude prevalence,
# population 15+, with uncertainty bounds; years 2000, 2005, 2007, 2010,
# 2015, 2020, 2022-2025, 2030 (2030 is a projection). Both sexes only.
# Prepared by 035-who-st-estimates.r (panel countries only).
st_who <- fread(path_st_who_gho)
stopifnot(st_who[, .N, by = .(iso, year)][, all(N == 1L)])

# Interpolation to the start year on the logit scale (linear between the two
# nearest WHO years). Start years are 2004-2014, all inside 2000-2030, so no
# extrapolation is needed. Bounds are interpolated the same way; they are
# approximate (the WHO bounds are not exactly logit-symmetric).
interpolate_logit <- function(x_years, y_pct, target) {
  ok <- !is.na(y_pct) & y_pct > 0
  if (sum(ok) < 2 || target < min(x_years[ok]) || target > max(x_years[ok])) {
    return(NA_real_)
  }
  inv_logit_pct(approx(x_years[ok], logit_pct(y_pct[ok]), xout = target)$y)
}
st_start <- merge(panel_countries[, .(iso, start_year)], st_who, by = "iso")[
  , .(st_prv_start    = interpolate_logit(year, prv, start_year[1]),
      st_prv_start_lo = interpolate_logit(year, prv_lo, start_year[1]),
      st_prv_start_hi = interpolate_logit(year, prv_hi, start_year[1])),
  by = iso]
st_start[, st_start_source := fifelse(!is.na(st_prv_start),
                                      "WHO GHO M_Est_smk_curr, logit interpolation",
                                      NA_character_)]

# Fallback for countries without WHO estimates: the earliest ST record in
# the panel, with the gap to the start year recorded. Bounds stay missing.
st_start <- merge(data.table(iso = panel_iso), st_start, by = "iso", all.x = TRUE)
need_st <- st_start[is.na(st_prv_start), iso]
if (length(need_st) > 0) {
  first_st <- panel_obs[product == "ST" & iso %in% need_st][
    order(iso, year, -prv)][, .SD[1], by = iso][, .(iso, year, prv)]
  first_st <- merge(first_st, panel_countries[, .(iso, start_year)], by = "iso")
  st_start[first_st, on = "iso", `:=`(
    st_prv_start = i.prv,
    st_start_source = sprintf("panel: earliest ST record (%d; %+d years from start year)",
                              i.year, i.year - i.start_year))]
  gap_fills[[length(gap_fills) + 1]] <- first_st[, .(
    iso, covariate = "st_prv_start", value = sprintf("%.1f", prv),
    method = sprintf("not in WHO GHO; earliest panel ST record (%d, start year %d)",
                     year, start_year))]
}
# Last resort for countries with neither WHO estimates nor any panel ST record
# (TTO): mean logit of the WHO-based values of countries in the same WB
# region and income group (region only if the cell is empty). This value
# carries no country information and is flagged in the gap-fill table.
need_st <- st_start[is.na(st_prv_start), iso]
if (length(need_st) > 0) {
  st_meta <- merge(st_start, country_meta[, .(iso, region_wb, income_wb)], by = "iso")
  cell_means <- st_meta[grepl("^WHO", st_start_source),
                        .(cell_logit = mean(logit_pct(st_prv_start)), cell_n = .N),
                        by = .(region_wb, income_wb)]
  region_means <- st_meta[grepl("^WHO", st_start_source),
                          .(region_logit = mean(logit_pct(st_prv_start)), region_n = .N),
                          by = region_wb]
  fill_c <- merge(merge(st_meta[iso %in% need_st, .(iso, region_wb, income_wb)],
                        cell_means, by = c("region_wb", "income_wb"), all.x = TRUE),
                  region_means, by = "region_wb")
  fill_c[, `:=`(
    value  = inv_logit_pct(fifelse(!is.na(cell_logit), cell_logit, region_logit)),
    method = fifelse(!is.na(cell_logit),
                     sprintf("no WHO or panel ST data; mean logit of %d WHO-based countries in %s, %s",
                             cell_n, region_wb, income_wb),
                     sprintf("no WHO or panel ST data; mean logit of %d WHO-based countries in %s",
                             region_n, region_wb)))]
  st_start[fill_c, on = "iso", `:=`(st_prv_start = i.value,
                                    st_start_source = "regional mean (no country ST data)")]
  gap_fills[[length(gap_fills) + 1]] <- fill_c[, .(
    iso, covariate = "st_prv_start", value = sprintf("%.1f", value), method)]
}
cat("ST at start year: WHO GHO", st_start[grepl("^WHO", st_start_source), .N],
    "| regional mean", st_start[grepl("^regional", st_start_source), .N],
    "| panel fallback", st_start[grepl("^panel", st_start_source), .N],
    "| missing", st_start[is.na(st_prv_start), .N],
    st_start[is.na(st_prv_start), paste(iso, collapse = " ")], "\n")

# ------------------------------------------------------------------------------
# 8. COMTRADE NVP imports per adult (sensitivity)
# ------------------------------------------------------------------------------
# Mean real import value (2022 USD) over the years the country reported,
# divided by the mean population 15+ in the same years. Countries that do not
# report stay missing: missing means "unknown", not "no market".
comtrade <- panel_countries[in_comtrade == TRUE,
                            .(iso, comtrade_mean_usd_real22, comtrade_years,
                              comtrade_any_anomaly)]
comtrade_years_long <- comtrade[, .(year = as.integer(strsplit(comtrade_years, ",")[[1]])),
                                by = iso]
comtrade_pop <- merge(comtrade_years_long,
                      population_wpp[age_from == 15, .(iso, year, pop)],
                      by = c("iso", "year"))[, .(pop15_mean = mean(pop)), by = iso]
comtrade <- merge(comtrade, comtrade_pop, by = "iso")
comtrade[, comtrade_usd_per_adult := comtrade_mean_usd_real22 / pop15_mean]
stopifnot(nrow(comtrade) == panel_countries[in_comtrade == TRUE, .N])

# ------------------------------------------------------------------------------
# 9. Assemble the covariate table
# ------------------------------------------------------------------------------
covariates <- Reduce(function(a, b) merge(a, b, by = "iso", all.x = TRUE), list(
  panel_countries[, .(iso, start_year, ST_n, NVP_n, NVP_latest_year, NVP_latest_prv,
                      legal_status, legal_value)],
  country_meta,
  gni[, .(iso, gni_atlas, log_gni_atlas, gni_atlas_years, gni_atlas_source,
          gni_ppp, gni_ppp_years)],
  other_wdi,
  youth_share,
  st_start,
  comtrade[, .(iso, comtrade_usd_per_adult, comtrade_any_anomaly)]
))
covariates[, logit_st_prv_start := logit_pct(st_prv_start)]
covariates[, log_comtrade_usd_per_adult := log(comtrade_usd_per_adult)]
covariates[, covariate_window := paste(range(covariate_window), collapse = "-")]
setorder(covariates, iso)

# Validation: one row per panel country; core covariates complete.
stopifnot(nrow(covariates) == length(panel_iso),
          uniqueN(covariates$iso) == nrow(covariates),
          !anyNA(covariates[, .(log_gni_atlas, st_prv_start, region_wb,
                                region_who, legal_status)]))
fwrite(covariates, path_out_covariates)

gap_fills <- rbindlist(gap_fills)
setorder(gap_fills, covariate, iso)
fwrite(gap_fills, file.path(dir_tables, "050-gap_fills.csv"))

# Coverage: number of countries with a value per covariate, by source, and
# the list of countries without a value.
coverage_vars <- list(
  gni_atlas = "gni_atlas_source", st_prv_start = "st_start_source",
  region_wb = "region_wb_source", income_wb = "income_wb_source",
  region_who = "region_who_source", gni_ppp = NA, urban_pct = NA,
  internet_pct = NA, youth_share_pct = NA, comtrade_usd_per_adult = NA)
coverage <- rbindlist(lapply(names(coverage_vars), function(v) {
  src_col <- coverage_vars[[v]]
  src <- if (is.na(src_col)) fifelse(is.na(covariates[[v]]), NA_character_, "source, no fill")
         else covariates[[src_col]]
  # Collapse the per-country panel fallback descriptions into one label.
  src <- sub("^panel: earliest ST record.*", "panel: earliest ST record", src)
  data.table(covariate = v, source = src, iso = covariates$iso)[
    , .(n_countries = .N,
        n_with_nvp_ge2 = sum(iso %in% covariates[NVP_n >= 2, iso]),
        countries = if (.N <= 30) paste(iso, collapse = " ") else ""),
    by = .(covariate, source = fifelse(is.na(source), "MISSING", source))]
}))
fwrite(coverage, file.path(dir_tables, "050-coverage.csv"))
print(coverage[, .(covariate, source, n_countries, countries)])

# ------------------------------------------------------------------------------
# 10. Collinearity among candidate covariates
# ------------------------------------------------------------------------------
# Spearman correlations, pairwise complete, for all panel countries and for
# the countries that inform K (>= 2 NVP points). Strong correlation with log
# GNI means the variable should replace GNI in a sensitivity run, not join it.
cor_vars <- c(log_gni_atlas = "log GNI pc (Atlas)",
              logit_st_prv_start = "logit ST at start year",
              urban_pct = "Urban population (%)",
              internet_pct = "Internet users (%)",
              youth_share_pct = "Youth share 15-24 of 15+ (%)",
              log_comtrade_usd_per_adult = "log NVP imports per adult",
              legal_allowed = "Legal status: allowed")
covariates[, legal_allowed := as.integer(legal_status == "allowed")]
correlation_table <- function(dt, subset_label) {
  m <- cor(dt[, names(cor_vars), with = FALSE], method = "spearman",
           use = "pairwise.complete.obs")
  out <- as.data.table(as.table(m))
  setnames(out, c("var_1", "var_2", "spearman_rho"))
  out <- out[as.integer(factor(var_1, names(cor_vars))) <
             as.integer(factor(var_2, names(cor_vars)))]
  out[, n_pairs := mapply(function(a, b) sum(complete.cases(dt[[a]], dt[[b]])),
                          as.character(var_1), as.character(var_2))]
  out[, subset := subset_label]
  out[]
}
correlations <- rbind(correlation_table(covariates, "all panel countries"),
                      correlation_table(covariates[NVP_n >= 2], "countries with >=2 NVP points"))
correlations[, spearman_rho := round(spearman_rho, 2)]
fwrite(correlations, file.path(dir_tables, "050-covariate_correlations.csv"))
print(dcast(correlations, var_1 + var_2 ~ subset, value.var = "spearman_rho"))
covariates[, legal_allowed := NULL]

# ------------------------------------------------------------------------------
# 11. Figure: latest NVP prevalence vs candidate covariates
# ------------------------------------------------------------------------------
# Descriptive only (one point per country with NVP data, latest value). The
# y axis is logarithmic; the 3 zero values are drawn at 0.05% and marked.
zero_floor <- 0.05
plot_vars <- c(gni_atlas = "GNI per capita, Atlas (USD, log scale)",
               st_prv_start = "ST prevalence in NVP start year (%)",
               urban_pct = "Urban population (%)",
               internet_pct = "Internet users (%)",
               youth_share_pct = "Population 15-24 among 15+ (%)",
               comtrade_usd_per_adult = "NVP imports per adult (2022 USD, log scale)")
plot_dt <- melt(covariates[NVP_n >= 1, c("iso", "NVP_latest_prv", "legal_status",
                                          names(plot_vars)), with = FALSE],
                id.vars = c("iso", "NVP_latest_prv", "legal_status"),
                variable.name = "covariate", value.name = "x")[!is.na(x)]
# Log-scaled covariates are plotted as log10 values with labelled breaks
# handled by the facet label (free x scales cannot mix log and linear).
plot_dt[covariate %in% c("gni_atlas", "comtrade_usd_per_adult"), x := log10(x)]
plot_dt[covariate %in% c("gni_atlas", "comtrade_usd_per_adult"),
        covariate := paste0(covariate, "_log10")]
facet_labels <- c(plot_vars, setNames(
  sub(", log scale\\)", ", log10)", plot_vars[c("gni_atlas", "comtrade_usd_per_adult")]),
  c("gni_atlas_log10", "comtrade_usd_per_adult_log10")))
plot_dt[, facet := factor(facet_labels[as.character(covariate)],
                          levels = facet_labels[c("gni_atlas_log10", "st_prv_start",
                                                  "urban_pct", "internet_pct",
                                                  "youth_share_pct",
                                                  "comtrade_usd_per_adult_log10")])]
plot_dt[, nvp_plot := pmax(NVP_latest_prv, zero_floor)]
plot_dt[, legal_status := factor(legal_status, levels = names(legal_labels))]

fig <- ggplot(plot_dt, aes(x = x, y = nvp_plot)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "grey55", linewidth = 0.6) +
  geom_point(aes(colour = legal_status, shape = legal_status), size = 2.2, alpha = 0.85) +
  facet_wrap(~ facet, scales = "free_x", ncol = 3) +
  scale_y_log10(breaks = c(0.05, 0.1, 0.3, 1, 3, 10, 20),
                labels = c("0 (0.05)", "0.1", "0.3", "1", "3", "10", "20")) +
  scale_colour_manual(values = legal_colours, labels = legal_labels, name = "NVP sale") +
  scale_shape_manual(values = legal_shapes, labels = legal_labels, name = "NVP sale") +
  labs(x = NULL, y = "Latest NVP prevalence (%, log scale)",
       title = "Latest NVP prevalence and candidate country covariates",
       subtitle = sprintf(paste0("%d countries with at least one NVP point; ",
                                 "covariates averaged over %s; grey line: OLS fit on log prevalence"),
                          covariates[NVP_n >= 1, .N],
                          paste(range(covariate_window), collapse = "-"))) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", size = 9))
ggsave(file.path(dir_figures, "050-covariates_vs_nvp.png"), fig,
       width = 11, height = 7.5, dpi = 150, bg = "white")

cat("Done:", nrow(covariates), "countries;", nrow(gap_fills), "filled or assumed values.\n")
