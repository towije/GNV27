# ------------------------------------------------------------------------------
# Analysis panel: prevalence records + NVP start year + NVP sale law + COMTRADE
# Created by: Tomasz Jerzyński
# Date: 2026-12-02
#
# Purpose
#   Build the analysis panel used by all later modelling steps, classify the
#   source of every prevalence record, and write the profiling tables that
#   reproduce the numbers reported in
#   "SitRep 2027 – podejście do rekonstrukcji trendów ST i NVP do 2027.md".
#
# Inputs (read-only; source files are never overwritten)
#   data/TS+NVP_prv-filled.csv        prevalence records; output of
#                                     015-prv-min-age-fill.r
#   data/start_dt.csv                 NVP start year per country; the `prv`
#                                     column was removed by 020-Untitled-1.r.
#                                     IRL is missing and is given the GBR
#                                     start year in section 2
#   data/NVP-salelaw.csv              legal status of NVP sales
#   data/vaping_nicotine_240412_M.csv COMTRADE imports, HS 2404.12, 2022-2025
#   !arch.zip                         TS+NVP_prv_dup_removed.csv (same-year
#                                     duplicates dropped by 006-prv-dup-src.r)
#                                     and TS+NVP_prv.csv (their comments)
#
# Outputs
#   data/derived/panel_observations.csv  one row per prevalence record in the
#                                        analysis (excluded units: section 6),
#                                        with source classification and
#                                        country attributes
#   data/derived/panel_countries.csv     one row per in-scope country
#   data/derived/duplicate_records.csv   same-year duplicates dropped by 006,
#                                        classified like the panel (input of
#                                        040-between-source-variance.r)
#   tab/030-*.csv                        profiling tables (see section 9)
#   tab/030-doc_reproduction_check.csv   document figures vs. computed figures
#
# Dependencies: R packages data.table only.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------
path_prevalence <- "data/TS+NVP_prv-filled.csv"
path_start_year <- "data/start_dt.csv"
path_sale_law   <- "data/NVP-salelaw.csv"
path_comtrade   <- "data/vaping_nicotine_240412_M.csv"

dir_derived <- "data/derived"
dir_tables  <- "tab"
dir.create(dir_derived, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_tables,  showWarnings = FALSE, recursive = TRUE)

path_panel_obs       <- file.path(dir_derived, "panel_observations.csv")
path_panel_countries <- file.path(dir_derived, "panel_countries.csv")
path_duplicates      <- file.path(dir_derived, "duplicate_records.csv")

# Archive with the intermediate files of 006-prv-dup-src.r. Read in place;
# the archive is not modified.
path_archive        <- "!arch.zip"
file_dup_removed    <- "TS+NVP_prv_dup_removed.csv"  # records dropped by 006
file_raw_prevalence <- "TS+NVP_prv.csv"              # 006 input (comments)

# Product codes used in the prevalence file.
product_labels <- c("1" = "ST", "2" = "NVP")

# ------------------------------------------------------------------------------
# 1. Prevalence records
# ------------------------------------------------------------------------------
prevalence <- fread(path_prevalence, na.strings = c("", "NA"))
n_prevalence_input <- nrow(prevalence)
message("Prevalence records read: ", n_prevalence_input)

# Empty references/comments are read as NA; use "" so that text matching below
# never returns NA.
prevalence[is.na(references), references := ""]
prevalence[is.na(comments),   comments   := ""]

# 1a. Records added from sources found after the file was compiled. The source
#     file is left unchanged; rows are added here and flagged by an id above
#     900000.
#     - CHN 2024 NVP (decision 2026-12-18): China Adult Tobacco Survey 2024,
#       report of China CDC (May 2025; WHO/China2024.pdf, p. 7 "电子烟"):
#       current e-cigarette use 0.4% of people aged 15+ (men 0.7%, women
#       0.1%; ever use 3.5%). National household survey, face-to-face
#       interviews, 199,684 respondents, 31 provinces, weighted. The ST value
#       of the same survey (23.2%) is already in the file (id 19254).
records_added <- data.table(
  nds = 2L, iso = "CHN", year = 2024L, id = 900001L, prv = 0.4, wgt = 5L,
  references = paste(
    "Chinese Center for Disease Control and Prevention. (2025). 2024 China Adult",
    "Tobacco Survey: main results and findings [2024 中国成人烟草调查 主要结果和发现].",
    "Beijing: China CDC."),
  comments = paste(
    "Current e-cigarette use, people aged 15 and over: 0.4% (men 0.7%, women 0.1%);",
    "ever use 3.5%. National household survey, face-to-face, 199,684 respondents,",
    "weighted."),
  age_min = 15L, age_status = "found", age_source = "comments",
  age_evidence = "comments: aged 15 and over")
stopifnot(setequal(names(records_added), names(prevalence)),
          !records_added$id %in% prevalence$id,
          prevalence[iso == "CHN" & nds == 2L & year == 2024L, .N] == 0L)
prevalence <- rbind(prevalence, records_added, use.names = TRUE)
n_records_added <- nrow(records_added)
message("Records added in 030: ", n_records_added)

# 1b. Values corrected from the original source (decision 2026-12-18,
#     reviewer comment 3). The source file is left unchanged.
#     - IND 2017 NVP (id 29263): WHO 2025 Table A2.4 rounds GATS-2 India
#       2016-17 current e-cigarette use to 0.0%; the GATS-2 India report gives
#       0.02%. The original value replaces the rounded zero (before: 0, floored
#       at 0.5 / n_eff = 0.025% in 070).
#     - CAN 2023 NVP (id 33541): data-entry error in the source file; the
#       correct CSUS 2023 value is 6.2% (decision 2026-12-19; before: 9.8%).
#       Note: id 33539 (CAN NVP 2023, 6.2%, 18+) was removed by 006 as a
#       same-year duplicate of this record, so 33541 is the only CAN 2023
#       record in the panel and is kept (decision 2026-12-19).
records_corrected <- data.table(id = c(29263L, 33541L), iso = c("IND", "CAN"),
                                nds = 2L, year = c(2017L, 2023L),
                                prv_old = c(0, 9.8), prv_new = c(0.02, 6.2),
                                source_new = c("GATS-2 India 2016-17 report (MoHFW / TISS, 2018)",
                                               "CSUS 2023 (Health Canada)"))
stopifnot(nrow(merge(prevalence, records_corrected,
                     by.x = c("id", "iso", "nds", "year", "prv"),
                     by.y = c("id", "iso", "nds", "year", "prv_old"))) == nrow(records_corrected))
prevalence[records_corrected, on = "id", `:=`(
  prv = i.prv_new,
  comments = trimws(paste(comments, sprintf("Value %s%% from %s (corrected in 030; before: %s%%).",
                                            i.prv_new, i.source_new, i.prv_old))))]
message("Records corrected in 030: ", nrow(records_corrected))

# Validation: product codes, value range, keys and required fields.
# (iso, nds, year) must be unique, otherwise the panel would hold two values
# for the same country-product-year and later models would double count.
stopifnot(
  prevalence[!nds %in% 1:2, .N] == 0L,
  prevalence[is.na(prv) | prv < 0 | prv > 100, .N] == 0L,
  prevalence[is.na(iso) | is.na(year), .N] == 0L,
  prevalence[is.na(age_min), .N] == 0L,           # filled by 015
  !anyDuplicated(prevalence[, .(iso, nds, year)]),
  !anyDuplicated(prevalence$id)
)
prevalence[, product := factor(product_labels[as.character(nds)],
                               levels = product_labels)]

# ------------------------------------------------------------------------------
# 2. NVP start year (defines the analysis scope)
# ------------------------------------------------------------------------------
start_year <- fread(path_start_year)
setnames(start_year, "year", "start_year")
stopifnot(
  identical(names(start_year), c("iso", "start_year")),
  !anyDuplicated(start_year$iso),
  start_year[is.na(start_year), .N] == 0L,
  start_year[start_year < 2000 | start_year > 2026, .N] == 0L
)
n_start_year_file <- nrow(start_year)
message("Countries with an NVP start year in the file: ", n_start_year_file)

# Ireland has prevalence data but no start year in the file. Decision
# (2026-12-02): IRL takes the start year of the United Kingdom, its closest
# market. The source file is left unchanged; the row is added here and
# flagged in `start_year_source`.
stopifnot(!"IRL" %in% start_year$iso, start_year[iso == "GBR", .N] == 1L)
start_year[, start_year_source := "start_dt.csv"]
start_year <- rbind(start_year, data.table(
  iso = "IRL", start_year = start_year[iso == "GBR", start_year],
  start_year_source = "assumed_equal_to_GBR"
))
setorder(start_year, iso)

# ------------------------------------------------------------------------------
# 3. NVP sale law
# ------------------------------------------------------------------------------
sale_law_raw <- fread(path_sale_law, na.strings = c("", "NA"))
n_sale_law_rows <- nrow(sale_law_raw)

# 3a. Duplicates. NPL appears twice in identical rows; drop exact duplicates
#     only. Any remaining duplicated iso would be a real conflict and stops.
sale_law <- unique(sale_law_raw)
n_sale_law_exact_dups <- n_sale_law_rows - nrow(sale_law)
stopifnot(
  n_sale_law_exact_dups == 1L,
  !anyDuplicated(sale_law$iso)
)

# 3b. Recoding. The codebook says value is 0/1/2, but 30 rows have an empty
#     value and a text label instead ("no specific law", "no information",
#     "no information / unknown"). These are what category 2 is meant to
#     hold, so they are recoded to 2 (decision in the SitRep document).
#     `text` is kept as a description. The "no law" vs "no information"
#     distinction is not used in the analysis because it is unknown for the
#     29 rows that already had value = 2.
sale_law[, value_source := fifelse(is.na(value), "recoded_from_text", "value")]
stopifnot(sale_law[is.na(value) & is.na(text), .N] == 0L)
sale_law[is.na(value), value := 2]
stopifnot(sale_law[!value %in% c(0, 1, 2), .N] == 0L)

sale_law[, legal_status := factor(
  value, levels = c(1, 0, 2),
  labels = c("allowed", "banned", "no_law_or_no_info")
)]
setnames(sale_law, c("value", "text"), c("legal_value", "legal_text"))

# ------------------------------------------------------------------------------
# 4. COMTRADE imports of NVP (HS 2404.12)
# ------------------------------------------------------------------------------
# HS 2404.12 exists only from HS2022, so the series covers 2022-2025. Following
# the SitRep decision it is used as a country-level market-size indicator,
# not as a time series from the NVP start year. Per-capita scaling needs
# population and is added with the WDI covariates in a later script.
comtrade <- fread(path_comtrade)
stopifnot(
  all(comtrade$flow_code == "M"),
  all(comtrade$proxy == 240412L),
  !anyDuplicated(comtrade[, .(reporter_iso, year)]),
  comtrade[is.na(value_usd_real_2022), .N] == 0L,
  all(comtrade$year %between% c(2022L, 2025L))
)

# Country summary: years reported and the mean annual import value in
# constant 2022 USD. The mean over available years is used because coverage
# differs by country (1 to 4 years); n_years is kept so later steps can weight
# or filter on it.
comtrade_country <- comtrade[, .(
  comtrade_n_years          = .N,
  comtrade_years            = paste(sort(year), collapse = ","),
  comtrade_mean_usd_real22  = mean(value_usd_real_2022),
  comtrade_last_year        = max(year),
  comtrade_last_usd_real22  = value_usd_real_2022[which.max(year)],
  comtrade_any_anomaly      = any(n_any_anomaly_rows > 0)
), by = .(iso = reporter_iso)]

# ------------------------------------------------------------------------------
# 5. Source classification
# ------------------------------------------------------------------------------
# The prevalence file has no structured source field; the type is derived from
# `references` and `comments`. The classification separates *where a value was
# published* (source_channel) from *what produced it* (source_type). NVP
# records "<survey> cited in WHO (2025)" come from the e-cigarette table of the
# WHO trends report, which lists survey results, not modelled estimates; they
# are classified by the underlying survey.
#
# The rules are wrapped in a function so that exactly the same rules classify
# the same-year duplicates removed by 006-prv-dup-src.r (section 5e), which
# 040-between-source-variance.r uses. The function adds the columns
# source_channel, source_type, uncertainty_class and n_eff_provisional to `dt`
# in place; `dt` must have iso, nds, year, references and comments.
classify_sources <- function(dt) {
  src_text <- dt[, paste(references, comments, sep = " || ")]
  has <- function(pattern, ignore_case = FALSE) {
    grepl(pattern, src_text, ignore.case = ignore_case, perl = TRUE)
  }

  # 5a. Publication channel.
  #   who_trends_estimate  WHO global report on trends: modelled estimates
  #   who_trends_survey    survey result listed in the WHO trends report (2025)
  #   who_gtcr_profile     WHO report on the global tobacco epidemic, country
  #                        profile citing the latest adult survey
  #   world_bank_wdi       World Bank WDI (re-publishes WHO modelled estimates)
  #   direct               survey report, statistical table, paper or website
  is_who_trends <- has("global report on trends", TRUE)
  is_cited_who  <- has("cited in WHO", TRUE)
  dt[, source_channel := fcase(
    is_who_trends & is_cited_who,                       "who_trends_survey",
    is_who_trends,                                      "who_trends_estimate",
    has("report on the global tobacco epidemic", TRUE), "who_gtcr_profile",
    has("World Development Indicators"),                "world_bank_wdi",
    default =                                           "direct"
  )]

  # 5b. Source type (what produced the number). Rules are applied in order and
  #     the first match wins, so specific survey programmes come before the
  #     generic national-survey patterns.
  #
  #     Secondary sources: reports, news and websites that give a value without
  #     identifying the survey behind it. Listed one by one so that a new record
  #     is never classified as secondary by accident.
  secondary_patterns <- paste(
    "National Tobacco Control Strategy Pakistan",   # PAK: strategy document
    "Iceland Review|icelandreview",                 # ISL: news article
    "theguardian\\.com",                            # JOR: news article
    "Global Action to End Smoking",                 # BHS: advocacy profile
    "Toward tighter controls",                      # IDN: WHO policy report
    "ustobaccoatlas",                               # USA: atlas, no survey named
    "latest survey completed by",                   # LUX: GTCR, survey not named
    "Al Rifai M",                                   # USA: conference abstract,
                                                    # survey not named (006 dup)
    sep = "|"
  )
  #     National and other identified surveys. Every pattern names a survey,
  #     a statistical office or a study of a named survey.
  national_patterns <- paste(
    "[Ss]urvey|Encuesta|Estudio Nacional|Pesquisa|Inqu[eé]rito|Enqu[eê]te",
    "VIGITEL|Vigitel|ENCODAT|Census|Heart Study|Tobacco Consumption in",
    "Smoking uptake|[Ss]moking habits|Office for National Statistics|ONS:",
    "Health Statistics|folkh[aä]lsoenk[aä]ten|T[oó]baksk[oö]nnun|Rosstat",
    "Survei Kesehatan|Health Promotion Administration|CRRC",
    "Action on Smoking and Health|ash\\.org\\.uk|Health Behaviour|NZHS",
    "Ministry of Health\\. 2021|Household Budget",
    # official statistics and survey reports given only as URLs
    "ssb\\.no|julkari\\.fi|sst\\.dk|tai\\.ee|szu\\.gov\\.cz|obsan\\.admin\\.ch",
    "nosmk\\.khepi|iss\\.it|sciensano|gov\\.ie|drugsandalcohol\\.ie",
    "health-infobase\\.canada|cdc\\.gov/nchs|lung\\.org",
    "health_behavior_among_estonian_adult",          # EST 2016 survey report
    # peer-reviewed papers on named national samples
    "pmc\\.ncbi|pubmed\\.ncbi|Ab Rahman|Farsalinos|Kilibarda|Tabuchi|Odani",
    "Oakly|Chen, Y\\.L|Feng, G|Reid J L|Zeng X",
    # only in the same-year duplicates of 006 (section 7c): MMWR report on
    # NHIS, AIHW (National Drug Strategy Household Survey) and national
    # surveys cited in WHO (2025) for HRV, CZE (NAUTA), LUX and NOR
    "MMWR|aihw\\.gov\\.au|Stanju u podru|NAUTA|TABAGISME AU LUXEMBOURG",
    "Rusunders",
    sep = "|"
  )

  dt[, source_type := fcase(
    source_channel %in% c("who_trends_estimate", "world_bank_wdi"), "who_modelled",
    has("Eurobarometer", TRUE),                     "eurobarometer",
    has("GATS|Global Adult Tobacco Survey", TRUE),  "gats",
    has("STEPS"),                                   "steps",
    has(secondary_patterns, TRUE),                  "secondary_unspecified",
    has(national_patterns),                         "national_survey",
    default =                                       NA_character_
  )]

  # 5c. Record-level override. CHN 2015 NVP cites both the China Adult Tobacco
  #     Survey (nationally representative, 15+) and the ITC China cohort. The
  #     value is attributed to CATS. This is the only record mentioning ITC.
  override_chn <- dt[, iso == "CHN" & year == 2015L & nds == 2L &
                       grepl("International Tobacco Control", comments)]
  dt[override_chn, source_type := "national_survey"]

  # Every record must be classified; an unmatched record means a new reference
  # that needs a rule.
  if (dt[is.na(source_type), .N] > 0L) {
    print(dt[is.na(source_type), .(iso, year, nds, references)])
    stop("Unclassified source records; add a rule in section 5b.")
  }
  dt[, source_type := factor(source_type, levels = c(
    "who_modelled", "eurobarometer", "gats", "steps",
    "national_survey", "secondary_unspecified"
  ))]

  # 5d. Uncertainty class and provisional effective sample size, following the
  #     n_eff table in the SitRep document. These values are provisional and are
  #     revisited in the sensitivity analysis.
  #     - who_modelled: no n; uncertainty comes from WHO's published intervals
  #       (to be added), so n_eff is NA here.
  #     - eurobarometer: ~1000 per country (~500 in CY, LU, MT), design effect
  #       1.5, so n_eff = n / 1.5.
  #     - GATS, STEPS, national surveys: n_eff = 2000.
  #     - secondary_unspecified: n_eff = 1000.
  eurobarometer_small <- c("CYP", "LUX", "MLT")
  deff_eurobarometer  <- 1.5
  dt[, uncertainty_class := fcase(
    source_type == "who_modelled",          "published_interval",
    source_type == "eurobarometer",         "eurobarometer_design",
    source_type == "secondary_unspecified", "unknown_source",
    default =                               "identified_survey"
  )]
  dt[, n_eff_provisional := fcase(
    source_type == "who_modelled", NA_real_,
    source_type == "eurobarometer" & iso %in% eurobarometer_small,
                                   500 / deff_eurobarometer,
    source_type == "eurobarometer", 1000 / deff_eurobarometer,
    source_type == "secondary_unspecified", 1000,
    default = 2000
  )]
  invisible(dt)
}

classify_sources(prevalence)
# The CHN 2015 override must have hit exactly one record of the main file.
stopifnot(prevalence[iso == "CHN" & year == 2015L & nds == 2L &
                       grepl("International Tobacco Control", comments) &
                       source_type == "national_survey", .N] == 1L)

# Review table: every distinct reference with its classification, for manual
# checking of the rules.
source_review <- prevalence[, .(
  n_records = .N,
  products  = paste(sort(unique(as.character(product))), collapse = ","),
  countries = paste(head(sort(unique(iso)), 6), collapse = ",")
), by = .(source_type, source_channel,
          reference = substr(references, 1, 200),
          comment   = substr(comments, 1, 120))]
setorder(source_review, source_type, source_channel, -n_records)

# ------------------------------------------------------------------------------
# 6. Analysis scope
# ------------------------------------------------------------------------------
# Decision (2026-12-02): the following units are excluded from the analysis.
#   - UK constituent nations and Great Britain (GB-ENG, GB-GBN, GB-NIR,
#     GB-SCT, GB-WLS): sub-national; the UK is analysed as GBR.
#   - CN-HK: special administrative region, not a country.
#   - COK, TON: no NVP start year and no NVP prevalence data.
excluded_units <- c("GB-ENG", "GB-GBN", "GB-NIR", "GB-SCT", "GB-WLS",
                    "CN-HK", "COK", "TON")
stopifnot(all(excluded_units %in% prevalence$iso))

# Decision (2026-12-02): single records removed as data errors. The source
# file is left unchanged; the records are dropped here so that no later step
# uses them.
#   25731  LCA ST 2023, prv = 0.2% (WHO GTCR 2023 country profile, STEPS).
#          WHO modelled estimates for LCA are 13.6% (2022) and 13.8% (2024);
#          0.2% is not a plausible adult smoking prevalence. Found in
#          040-between-source-variance.r, confirmed as an error by TJ.
excluded_record_ids <- c(`25731` = "LCA ST 2023: prv = 0.2 is a data error")
stopifnot(all(as.integer(names(excluded_record_ids)) %in% prevalence$id))
prevalence[, data_error := id %in% as.integer(names(excluded_record_ids))]
prevalence[, in_scope := !iso %in% excluded_units & !data_error]

# Every remaining unit must have a start year (SitRep assumption 5). A unit
# without one would be a new case needing a decision, so the script stops.
stopifnot(prevalence[in_scope == TRUE & !iso %in% start_year$iso, .N] == 0L)

# Excluded units and excluded single records are reported separately.
excluded_records <- prevalence[iso %in% excluded_units, .(
  n_records = .N, n_ST = sum(nds == 1L), n_NVP = sum(nds == 2L)
), by = iso][order(iso)]
excluded_data_errors <- prevalence[data_error == TRUE,
                                   .(id, iso, nds, year, prv, source_type)]
excluded_data_errors[, reason := excluded_record_ids[as.character(id)]]
message("Records excluded: ", prevalence[iso %in% excluded_units, .N], " in ",
        nrow(excluded_records), " units (",
        paste(excluded_records$iso, collapse = ", "), ") and ",
        nrow(excluded_data_errors), " data error(s) (id ",
        paste(excluded_data_errors$id, collapse = ", "), ")")

# ------------------------------------------------------------------------------
# 7. Observation panel
# ------------------------------------------------------------------------------
panel_obs <- prevalence[in_scope == TRUE]

# 7a. Joins. Every join is a left join on iso; row counts must not change.
n_before <- nrow(panel_obs)
panel_obs <- merge(panel_obs, start_year, by = "iso", all.x = TRUE)
panel_obs <- merge(panel_obs,
                   sale_law[, .(iso, legal_value, legal_status, legal_text)],
                   by = "iso", all.x = TRUE)
stopifnot(
  nrow(panel_obs) == n_before,
  panel_obs[is.na(start_year), .N] == 0L
)
n_obs_missing_legal <- panel_obs[is.na(legal_status), .N]
message("In-scope records without a sale-law status: ", n_obs_missing_legal)

# 7b. Derived fields.
#   years_since_start  time axis of the diffusion curve (year - start year)
#   prv_zero           prv = 0 needs a floor before the logit transform
#   before_start       observation predates the NVP start year; for NVP this
#                      contradicts the start year and must be reviewed
panel_obs[, years_since_start := year - start_year]
panel_obs[, prv_zero := prv == 0]
panel_obs[, before_start := year < start_year]

# 7b'. Definition flag (decision 2026-12-18, reviewer comment 4). NVP records
#      whose indicator differs from current use of nicotine vaping products
#      in a national sample, as documented in the record or its source.
#      The main model keeps them; 070 variant excl_def_uncertain drops them.
definition_flags <- data.table(
  iso  = c("JPN", "ISL", "TWN", "GRC"),
  nds  = 2L,
  year = c(2017L, 2018L, 2014L, 2017L),
  definition_note = c(
    "product scope: nicotine e-liquids not authorised for sale in Japan, so e-cigarette use likely includes nicotine-free products; cohort aged 17-71",
    "indicator: daily use only (narrower than current use)",
    "indicator: past-year use (broader than current use)",
    "sample: Attica prefecture only (35% of the adult population), not national"))
stopifnot(nrow(merge(panel_obs, definition_flags, by = c("iso", "nds", "year"))) ==
            nrow(definition_flags))
panel_obs <- merge(panel_obs, definition_flags, by = c("iso", "nds", "year"), all.x = TRUE)
panel_obs[, definition_uncertain := !is.na(definition_note)]
panel_obs[is.na(definition_note), definition_note := ""]

setcolorder(panel_obs, c(
  "iso", "product", "nds", "year", "start_year", "years_since_start", "prv",
  "start_year_source", "prv_zero", "before_start", "age_min", "source_type",
  "source_channel", "uncertainty_class", "n_eff_provisional",
  "legal_status", "legal_value", "wgt", "id"
))
panel_obs[, c("in_scope", "data_error") := NULL]
setorder(panel_obs, iso, nds, year)

# 7c. Same-year duplicates removed by 006-prv-dup-src.r. When a country had
#     two or more records for the same product and year, 006 kept one (non-WHO
#     first) and saved the others. They are not part of the panel, but they
#     are the main material for estimating between-source variance
#     (040-between-source-variance.r), so they are classified here with the
#     same rules. Values and years in the removed file already include the
#     WHO 2019 age-standardised -> crude correction made in 006; only
#     `comments`, which the removed file lacks, is taken from the raw file.
dup_dir <- file.path(tempdir(), "arch_006")
unzip(path_archive, files = c(file_dup_removed, file_raw_prevalence),
      exdir = dup_dir, overwrite = TRUE)
dup_removed <- fread(file.path(dup_dir, file_dup_removed),
                     na.strings = c("", "NA"))
raw_comments <- fread(file.path(dup_dir, file_raw_prevalence),
                      na.strings = c("", "NA"))[, .(id, comments)]
stopifnot(
  !anyDuplicated(dup_removed$id),
  !anyDuplicated(raw_comments$id),
  all(dup_removed$id %in% raw_comments$id),
  # A removed record must not reappear in the panel input.
  !any(dup_removed$id %in% prevalence$id)
)
n_dup_removed <- nrow(dup_removed)
duplicates <- merge(dup_removed, raw_comments, by = "id", all.x = TRUE)
duplicates[is.na(references), references := ""]
duplicates[is.na(comments),   comments   := ""]
classify_sources(duplicates)

# Scope: same exclusions as the panel. The record kept by 006 must be in the
# panel and must match the duplicate on country, product and year.
duplicates <- duplicates[!iso %in% excluded_units]
kept_keys <- panel_obs[, .(kept_id = id, kept_iso = iso, kept_nds = nds,
                           kept_year = year)]
duplicates <- merge(duplicates, kept_keys, by = "kept_id", all.x = TRUE)
stopifnot(
  duplicates[is.na(kept_iso), .N] == 0L,
  duplicates[iso != kept_iso | nds != kept_nds | year != kept_year, .N] == 0L
)
duplicates[, c("kept_iso", "kept_nds", "kept_year", "who") := NULL]
duplicates[, product := factor(product_labels[as.character(nds)],
                               levels = product_labels)]
setcolorder(duplicates, c("iso", "product", "nds", "year", "prv", "id",
                          "kept_id", "source_type", "source_channel",
                          "uncertainty_class", "n_eff_provisional"))
setorder(duplicates, iso, nds, year, id)
message("Same-year duplicates from 006: ", n_dup_removed, " in file, ",
        nrow(duplicates), " in scope")

# ------------------------------------------------------------------------------
# 8. Country table
# ------------------------------------------------------------------------------
# One row per in-scope country with any prevalence record. Counts of points
# per product drive the later decisions on minimum data per country.
points_by_country <- dcast(
  panel_obs[, .(n = .N, first = min(year), last = max(year)),
            by = .(iso, product)],
  iso ~ product, value.var = c("n", "first", "last"), fill = NA
)
setnames(points_by_country, function(x) sub("^(n|first|last)_(.*)$",
                                             "\\2_\\1", x))
points_by_country[is.na(ST_n),  ST_n  := 0L]
points_by_country[is.na(NVP_n), NVP_n := 0L]

# Latest observed NVP prevalence (used for the legal-status comparison).
latest_nvp <- panel_obs[product == "NVP", .SD[which.max(year)], by = iso][
  , .(iso, NVP_latest_year = year, NVP_latest_prv = prv)]

panel_countries <- Reduce(
  function(x, y) merge(x, y, by = "iso", all.x = TRUE),
  list(start_year[iso %in% panel_obs$iso], points_by_country, latest_nvp,
       sale_law[, .(iso, legal_value, legal_status, legal_text, value_source)],
       comtrade_country)
)
stopifnot(
  nrow(panel_countries) == uniqueN(panel_obs$iso),
  !anyDuplicated(panel_countries$iso)
)
panel_countries[, in_comtrade := !is.na(comtrade_n_years)]

# ------------------------------------------------------------------------------
# 9. Profiling tables
# ------------------------------------------------------------------------------
# All tables use the in-scope panel unless the name says otherwise.

# 9a. Records and countries by product, all records vs. in-scope.
tab_records <- rbind(
  prevalence[, .(scope = "all_records", records = .N, countries = uniqueN(iso)),
             by = product],
  panel_obs[, .(scope = "in_scope", records = .N, countries = uniqueN(iso)),
            by = product]
)

# 9b. Distribution of the number of points per country.
tab_points <- panel_obs[, .N, by = .(product, iso)][
  , .(countries = .N), by = .(product, points = N)][order(product, points)]

# 9c. Source types by product, overall and split by publication channel.
tab_source_type <- dcast(panel_obs[, .N, by = .(source_type, product)],
                         source_type ~ product, value.var = "N", fill = 0L)
tab_source_channel <- dcast(
  panel_obs[, .N, by = .(source_type, source_channel, product)],
  source_type + source_channel ~ product, value.var = "N", fill = 0L)

# 9d. Minimum age.
tab_age_min <- dcast(panel_obs[, .N, by = .(age_min, product)],
                     age_min ~ product, value.var = "N", fill = 0L)

# 9e. Zero prevalence records.
tab_zero <- panel_obs[prv_zero == TRUE,
                      .(iso, product, year, prv, source_type)]

# 9f. Records dated before the NVP start year.
tab_before_start <- panel_obs[before_start == TRUE, .(records = .N),
                              by = product]

# 9g. Sale law coding (all countries in the file, after de-duplication).
tab_sale_law <- sale_law[, .(countries = .N),
                         by = .(legal_status, value_source,
                                legal_text = fifelse(is.na(legal_text), "",
                                                     legal_text))][
  order(legal_status, value_source)]

# 9h. COMTRADE coverage by year and by legal status (all sale-law countries).
tab_comtrade_year <- comtrade[, .(countries = .N), by = year][order(year)]
tab_comtrade_legal <- merge(
  sale_law[, .(iso, legal_status)],
  comtrade_country[, .(iso, in_comtrade = TRUE)], by = "iso", all.x = TRUE
)[, .(countries = .N, in_comtrade = sum(!is.na(in_comtrade))),
  by = legal_status][order(legal_status)]

# 9i. Latest NVP prevalence by legal status (in-scope countries with NVP).
tab_nvp_legal <- panel_countries[NVP_n > 0, .(
  countries   = .N,
  median      = median(NVP_latest_prv),
  q25         = quantile(NVP_latest_prv, 0.25, names = FALSE),
  q75         = quantile(NVP_latest_prv, 0.75, names = FALSE),
  max         = max(NVP_latest_prv),
  with_2plus  = sum(NVP_n >= 2L),
  with_3plus  = sum(NVP_n >= 3L)
), by = legal_status][order(legal_status)]

# ------------------------------------------------------------------------------
# 10. Reproduction check against the SitRep document
# ------------------------------------------------------------------------------
# Each figure reported in the SitRep document is recomputed here. The
# `denominator` column states the base: all records in the prevalence file,
# records in the analysis (in_scope), or the whole input file.
n_in_scope <- function(prod) panel_obs[product == prod, .N]
pts <- function(prod) panel_obs[product == prod, .N, by = iso]$N
type_n <- function(type, prod) {
  panel_obs[source_type == type & product == prod, .N]
}
legal_row <- function(status) tab_nvp_legal[legal_status == status]

doc_check <- rbindlist(list(
  list("Countries in the analysis", 174,
       uniqueN(panel_obs$iso), "in_scope"),
  list("Countries in start_dt.csv", 214, n_start_year_file, "file"),
  list("IRL start year (= GBR)", 2007, start_year[iso == "IRL", start_year], "assumed"),
  list("Units excluded", 8, nrow(excluded_records), "all_records"),
  list("Records excluded (units)", 14, prevalence[iso %in% excluded_units, .N], "all_records"),
  list("Records excluded (data errors)", 1, nrow(excluded_data_errors), "all_records"),
  list("ST records", 840, prevalence[nds == 1L, .N], "all_records"),
  list("ST records (in scope)", 831, n_in_scope("ST"), "in_scope"),
  list("ST countries with 4 points", 92, sum(pts("ST") == 4L), "in_scope"),
  list("ST countries with <=2 points", 11, sum(pts("ST") <= 2L), "in_scope"),
  list("NVP records", 292,     # +1: CHN 2024 (section 1a)
       prevalence[nds == 2L, .N], "all_records"),
  list("NVP records (in scope)", 286, n_in_scope("NVP"), "in_scope"),
  list("NVP countries with 1 point", 36, sum(pts("NVP") == 1L), "in_scope"),
  list("NVP countries with 2 points", 13, sum(pts("NVP") == 2L), "in_scope"),
  list("NVP countries with >=3 points", 40, sum(pts("NVP") >= 3L), "in_scope"),
  list("NVP countries with >=1 point", 89, length(pts("NVP")), "in_scope"),
  list("Source: WHO modelled estimates, ST", 605, type_n("who_modelled", "ST"), "in_scope"),
  list("Source: WHO modelled estimates, NVP", 0, type_n("who_modelled", "NVP"), "in_scope"),
  list("Source: Eurobarometer, ST", 25, type_n("eurobarometer", "ST"), "in_scope"),
  list("Source: Eurobarometer, NVP", 67, type_n("eurobarometer", "NVP"), "in_scope"),
  list("Source: GATS, ST", 4, type_n("gats", "ST"), "in_scope"),
  list("Source: GATS, NVP", 18, type_n("gats", "NVP"), "in_scope"),
  list("Source: STEPS, ST", 3, type_n("steps", "ST"), "in_scope"),
  list("Source: STEPS, NVP", 13, type_n("steps", "NVP"), "in_scope"),
  list("Source: national survey, ST", 192, type_n("national_survey", "ST"), "in_scope"),
  list("Source: national survey, NVP", 183, type_n("national_survey", "NVP"), "in_scope"),
  list("Source: secondary, survey not named, ST", 2, type_n("secondary_unspecified", "ST"), "in_scope"),
  list("Source: secondary, survey not named, NVP", 5, type_n("secondary_unspecified", "NVP"), "in_scope"),
  list("age_min = 15, ST", 675, panel_obs[product == "ST" & age_min == 15L, .N], "in_scope"),
  list("age_min = 15, NVP", 168, panel_obs[product == "NVP" & age_min == 15L, .N], "in_scope"),
  list("age_min = 18, NVP", 68, panel_obs[product == "NVP" & age_min == 18L, .N], "in_scope"),
  list("Sale law: rows in file", 206, n_sale_law_rows, "file"),
  list("Sale law: countries", 205, nrow(sale_law), "file"),
  list("Sale law: value 0", 53, sale_law[legal_value == 0 & value_source == "value", .N], "file"),
  list("Sale law: value 1", 93, sale_law[legal_value == 1 & value_source == "value", .N], "file"),
  list("Sale law: value 2", 29, sale_law[legal_value == 2 & value_source == "value", .N], "file"),
  list("Sale law: 'no specific law' text", 28, sale_law[legal_text == "no specific law", .N], "file"),
  list("Sale law: 'no information' texts", 2, sale_law[grepl("^no information", legal_text), .N], "file"),
  list("Sale law: category 2 after recoding", 59, sale_law[legal_value == 2, .N], "file"),
  list("COMTRADE: countries, any year", 115, nrow(comtrade_country), "file"),
  list("COMTRADE: min countries per year", 80, min(tab_comtrade_year$countries), "file"),
  list("COMTRADE: max countries per year", 97, max(tab_comtrade_year$countries), "file"),
  list("COMTRADE coverage: allowed", 70, tab_comtrade_legal[legal_status == "allowed", in_comtrade], "file"),
  list("COMTRADE coverage: banned", 21, tab_comtrade_legal[legal_status == "banned", in_comtrade], "file"),
  list("COMTRADE coverage: category 2", 19, tab_comtrade_legal[legal_status == "no_law_or_no_info", in_comtrade], "file"),
  list("NVP by law: allowed, countries", 59, legal_row("allowed")$countries, "in_scope"),
  list("NVP by law: allowed, median", 3.0, legal_row("allowed")$median, "in_scope"),
  list("NVP by law: allowed, Q1", 1.35, legal_row("allowed")$q25, "in_scope"),
  list("NVP by law: allowed, Q3", 5.55, legal_row("allowed")$q75, "in_scope"),
  list("NVP by law: allowed, max", 18.4, legal_row("allowed")$max, "in_scope"),
  list("NVP by law: banned, countries", 23, legal_row("banned")$countries, "in_scope"),
  list("NVP by law: banned, median", 1.1, legal_row("banned")$median, "in_scope"),
  list("NVP by law: banned, Q1", 0.2, legal_row("banned")$q25, "in_scope"),
  list("NVP by law: banned, Q3", 2.0, legal_row("banned")$q75, "in_scope"),
  list("NVP by law: banned, max", 11.0, legal_row("banned")$max, "in_scope"),
  list("NVP by law: banned, >=2 points", 10, legal_row("banned")$with_2plus, "in_scope"),
  list("NVP by law: banned, >=3 points", 5, legal_row("banned")$with_3plus, "in_scope"),
  list("NVP by law: cat. 2, countries", 7, legal_row("no_law_or_no_info")$countries, "in_scope"),
  list("NVP by law: cat. 2, median", 1.5, legal_row("no_law_or_no_info")$median, "in_scope"),
  list("NVP by law: cat. 2, Q1", 0.4, legal_row("no_law_or_no_info")$q25, "in_scope"),
  list("NVP by law: cat. 2, Q3", 3.7, legal_row("no_law_or_no_info")$q75, "in_scope"),
  list("NVP by law: cat. 2, max", 5.8, legal_row("no_law_or_no_info")$max, "in_scope"),
  list("NVP by law: cat. 2, >=2 points", 0, legal_row("no_law_or_no_info")$with_2plus, "in_scope")
))
setnames(doc_check, c("figure", "document", "computed", "denominator"))
# The document gives at most two decimal places; compare at that precision.
doc_check[, matches := round(computed, 2) == round(document, 2)]

n_mismatch <- doc_check[matches == FALSE, .N]
if (n_mismatch > 0L) {
  warning(n_mismatch, " document figure(s) not reproduced; see ",
          "tab/030-doc_reproduction_check.csv")
  print(doc_check[matches == FALSE])
} else {
  message("All ", doc_check[!is.na(matches), .N],
          " document figures reproduced.")
}

# ------------------------------------------------------------------------------
# 11. Final checks and output
# ------------------------------------------------------------------------------
stopifnot(
  # The panel keeps every in-scope record exactly once.
  nrow(panel_obs) == prevalence[in_scope == TRUE, .N],
  !anyDuplicated(panel_obs[, .(iso, nds, year)]),
  # The source data were not modified (only the rows of section 1a added).
  nrow(prevalence) == n_prevalence_input + n_records_added
)

fwrite(panel_obs, path_panel_obs, na = "NA")
fwrite(panel_countries, path_panel_countries, na = "NA")
fwrite(duplicates, path_duplicates, na = "NA")

out_tables <- list(
  records             = tab_records,
  points_per_country  = tab_points,
  source_type         = tab_source_type,
  source_by_channel   = tab_source_channel,
  source_review       = source_review,
  age_min             = tab_age_min,
  zero_prevalence     = tab_zero,
  before_start_year   = tab_before_start,
  excluded_units      = excluded_records,
  excluded_data_errors = excluded_data_errors,
  sale_law_coding     = tab_sale_law,
  comtrade_by_year    = tab_comtrade_year,
  comtrade_by_legal   = tab_comtrade_legal,
  nvp_latest_by_legal = tab_nvp_legal,
  doc_reproduction_check = doc_check
)
for (nm in names(out_tables)) {
  fwrite(out_tables[[nm]], file.path(dir_tables, paste0("030-", nm, ".csv")),
         na = "NA")
}

message("Written: ", path_panel_obs, " (", nrow(panel_obs), " rows), ",
        path_panel_countries, " (", nrow(panel_countries), " rows), and ",
        length(out_tables), " tables in ", dir_tables, "/")
