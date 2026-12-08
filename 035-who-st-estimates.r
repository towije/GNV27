# ------------------------------------------------------------------------------
# WHO modelled ST estimates: GHO series and uncertainty intervals
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   1. Download the WHO modelled series of current tobacco smoking (WHO GHO,
#      M_Est_smk_curr; this is the 2025 edition of the WHO trends report)
#      for the panel countries. Used by 050 (ST prevalence in the NVP start
#      year) and here (2025-edition intervals).
#   2. Attach a published 95% interval and a logit-scale standard error to
#      every WHO modelled ST record: the 605 panel records and the 38 WHO
#      records among the same-year duplicates removed by 006 (both are used
#      by 040 to form source pairs). SitRep document: "Niepewność",
#      decision 1, and open issue 6.
#
#   The panel's WHO records come from four editions of the WHO global report
#   on trends in prevalence of tobacco use, and each edition contributes its
#   reference year:
#     3rd edition (2019) -> 2018 estimates
#     4th edition (2021) -> 2020 estimates
#     2024 edition       -> 2022 estimates
#     2025 edition       -> 2024 estimates (also in WHO GHO)
#   For the reference year, Annex Table A1.2 of each report ("Current tobacco
#   smoking rates among people aged 15 years and older") gives the crude
#   both-sexes prevalence with lower and upper limits. Records without a
#   published interval (the 9 PHL records from World Bank WDI, 2000-2016, and
#   any WHO record outside its edition's reference year) take the logit
#   half-width of the WHO GHO (2025 edition) interval for the same country
#   and year, interpolated between GHO years (decision of 2026-12-03).
#
# Method
#   1. Download the three report PDFs (cached) and convert them to text with
#      pdftotext -layout (poppler).
#   2. Extract the country rows of Table A1.2: country name (plus ISO3 code in
#      the 2024 edition) followed by 12 values; the first three are the
#      both-sexes lower limit, point estimate and upper limit.
#   3. Map names to ISO3 and join to the WHO records by country and edition
#      (reference year only). Validate that the record value equals the
#      report's point estimate (tolerance 0.05 pp).
#   4. SE on the logit scale: (logit(upper) - logit(lower)) / (2 * 1.96).
#      The 2019 and 2021 reports state that the limits bound a 95% credible /
#      uncertainty interval; the 2024 report does not state the level and the
#      same 95% level is assumed (same method).
#
# Inputs
#   data/derived/panel_countries.csv      030-analysis-panel.r
#   data/derived/panel_observations.csv   030-analysis-panel.r
#   data/derived/duplicate_records.csv    030-analysis-panel.r
#
# Outputs
#   data/external/who_gho_M_Est_smk_curr.csv        cached GHO download
#   data/external/who_trends_reports/*.pdf          cached reports
#                                                   (each with .source.txt)
#   data/external/who_trends_reports/table_A1_2_<edition>.csv
#                                                   extracted table rows
#   data/derived/st_who_gho.csv           WHO GHO series (both sexes, panel
#                                         countries) with bounds
#   data/derived/st_who_intervals.csv     one row per WHO modelled ST record
#                                         (panel + 006 duplicates): interval,
#                                         se_logit, source
#   tab/035-interval_summary.csv          records, matches and interval width
#                                         by edition and origin
#   tab/035-point_mismatch.csv            records whose value differs from
#                                         the report point estimate
#
# Dependencies: R packages data.table, jsonlite, countrycode; system tool
#   pdftotext (poppler). Internet access on the first run.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_panel_countries <- "data/derived/panel_countries.csv"
path_panel_obs       <- "data/derived/panel_observations.csv"
path_duplicates      <- "data/derived/duplicate_records.csv"

dir_external <- "data/external"
dir_reports  <- file.path(dir_external, "who_trends_reports")
dir_derived  <- "data/derived"
dir_tables   <- "tab"
for (d in c(dir_reports, dir_derived, dir_tables)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}
path_gho_raw       <- file.path(dir_external, "who_gho_M_Est_smk_curr.csv")
path_out_st_gho    <- file.path(dir_derived, "st_who_gho.csv")
path_out_intervals <- file.path(dir_derived, "st_who_intervals.csv")

# TRUE forces a new download (WHO may revise GHO values).
refresh_downloads <- FALSE

gho_url <- "https://ghoapi.azureedge.net/api/M_Est_smk_curr"

# Report editions: WHO IRIS download link, reference year of the annex
# tables, and the pattern that identifies the edition in `references`.
editions <- data.table(
  edition   = c("2019", "2021", "2024", "2025"),
  ref_year  = c(2018L, 2020L, 2022L, 2024L),
  ref_regex = c("third edition\\. \\(2019\\)", "^WHO\\. \\(2021\\)",
                "^WHO\\. \\(2024\\)", "^WHO\\. \\(2025\\)"),
  url = c(
    "https://iris.who.int/server/api/core/bitstreams/a64f9b44-346d-465c-895f-376e8709c379/content",
    "https://iris.who.int/server/api/core/bitstreams/94b19096-c193-49c4-bcbb-653aa34ee29a/content",
    "https://iris.who.int/server/api/core/bitstreams/1903bfca-6c2f-470c-bd52-237edf4828ca/content",
    NA_character_),                                   # 2025: WHO GHO
  pdf_name = c("WHO_trends_3rd_ed_2019_9789240000032.pdf",
               "WHO_trends_4th_ed_2021_9789240039322.pdf",
               "WHO_trends_2024_9789240088283.pdf", NA_character_)
)

# Tolerance for "record value equals report point estimate" (values are
# published with one decimal).
point_tolerance <- 0.05
z95 <- qnorm(0.975)

# Country names in the reports that countrycode does not map (or maps
# ambiguously).
custom_names <- c(
  "Micronesia (Federated States of)" = "FSM",
  "Türkiye" = "TUR", "Turkey" = "TUR",
  "Netherlands (Kingdom of the)" = "NLD",
  "Kosovo" = "XKX"
)

logit_pct <- function(p) qlogis(p / 100)

write_source_note <- function(path, url) {
  writeLines(c(paste("url:", url),
               paste("downloaded_at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))),
             paste0(path, ".source.txt"))
}

# ------------------------------------------------------------------------------
# 1. WHO GHO series (2025 edition)
# ------------------------------------------------------------------------------
# M_Est_smk_curr: WHO modelled current tobacco smoking, crude prevalence,
# population 15+, with uncertainty bounds; years 2000, 2005, 2007, 2010,
# 2015, 2020, 2022-2025, 2030 (2030 is a projection).
if (refresh_downloads || !file.exists(path_gho_raw)) {
  gho_json <- jsonlite::fromJSON(gho_url)$value
  gho_raw <- as.data.table(gho_json)[, .(IndicatorCode, SpatialDimType, SpatialDim,
                                         ParentLocationCode, TimeDim, Dim1,
                                         NumericValue, Low, High, Date)]
  fwrite(gho_raw, path_gho_raw)
  write_source_note(path_gho_raw, gho_url)
}
gho_raw <- fread(path_gho_raw)

panel_countries <- fread(path_panel_countries)
st_gho <- gho_raw[SpatialDimType == "COUNTRY" & Dim1 == "SEX_BTSX",
                  .(iso = SpatialDim, year = TimeDim, prv = NumericValue,
                    prv_lo = Low, prv_hi = High, who_published = Date)]
stopifnot(st_gho[, .N, by = .(iso, year)][, all(N == 1L)])
setorder(st_gho, iso, year)
st_gho <- st_gho[iso %in% panel_countries$iso]
fwrite(st_gho, path_out_st_gho)
cat("WHO GHO series:", uniqueN(st_gho$iso), "of", nrow(panel_countries),
    "panel countries\n")

# ------------------------------------------------------------------------------
# 2. Download the reports and extract Table A1.2
# ------------------------------------------------------------------------------
stopifnot(nzchar(Sys.which("pdftotext")))
report_text <- list()
for (i in which(!is.na(editions$url))) {
  pdf <- file.path(dir_reports, editions$pdf_name[i])
  if (refresh_downloads || !file.exists(pdf)) {
    download.file(editions$url[i], pdf, mode = "wb", quiet = TRUE)
    write_source_note(pdf, editions$url[i])
  }
  # IRIS may return an HTML page instead of the PDF.
  stopifnot(identical(readBin(pdf, "raw", 4), charToRaw("%PDF")))
  txt <- system2("pdftotext", c("-layout", shQuote(pdf), "-"), stdout = TRUE)
  # Page breaks (form feeds) start a line; split them off.
  report_text[[editions$edition[i]]] <- unlist(strsplit(txt, "\f", fixed = TRUE))
}

# The table starts at the second "Table A1.2." heading (the first is in the
# list of tables) and ends at the second "Table A1.3." heading. A country row
# has at least three letters and exactly 12 value cells (a number with one
# decimal, "..." for no estimate, or a dash); region rows are skipped.
value_cell <- "(?<!\\S)(?:\\d+\\.\\d|\\.\\.\\.|—)(?!\\S)"
extract_a12 <- function(lines, edition) {
  trimmed <- trimws(lines)
  start <- which(startsWith(trimmed, "Table A1.2."))[2]
  end   <- which(startsWith(trimmed, "Table A1.3."))[2]
  stopifnot(!is.na(start), !is.na(end), end > start)
  block <- lines[start:end]
  n_cells_line <- lengths(regmatches(block, gregexpr(value_cell, block, perl = TRUE)))
  has_letters  <- grepl("[A-Za-z]{3}", block)
  # Long country names can wrap: "United Kingdom of Great Britain and" on
  # one line, the 12 values alone on the next, "Northern Ireland" after
  # them. Such a values-only line takes its name from the line before and
  # the line after.
  wrapped <- which(n_cells_line == 12L & !has_letters)
  wrapped_name <- vapply(wrapped, function(k) {
    paste(trimws(block[k - 1]),
          if (k < length(block) && has_letters[k + 1] && n_cells_line[k + 1] == 0L)
            trimws(block[k + 1]) else "")
  }, "")
  is_row <- (has_letters & n_cells_line > 0L & !grepl("REGION|Table", block)) |
            seq_along(block) %in% wrapped
  rows <- block[is_row]
  cells <- regmatches(rows, gregexpr(value_cell, rows, perl = TRUE))
  stopifnot(all(lengths(cells) == 12L))
  # The label is everything before the first value cell; in the 2024
  # edition it ends with the ISO3 code. Wrapped rows take the joined name.
  label <- trimws(substr(rows, 1, regexpr(value_cell, rows, perl = TRUE) - 1))
  label[which(is_row) %in% wrapped] <- trimws(wrapped_name)
  iso_in_report <- ifelse(grepl("\\s[A-Z]{3}$", label),
                          sub(".*\\s([A-Z]{3})$", "\\1", label), NA_character_)
  num <- function(k) suppressWarnings(as.numeric(vapply(cells, `[`, "", k)))
  data.table(edition = edition, country_name = trimws(sub("\\s[A-Z]{3}$", "", label)),
             iso_in_report = iso_in_report,
             prv_lo = num(1), prv_point = num(2), prv_hi = num(3))
}
a12 <- rbindlist(lapply(names(report_text), function(e) extract_a12(report_text[[e]], e)))
a12[, iso := iso_in_report]
a12[is.na(iso), iso := countrycode::countrycode(country_name, "country.name", "iso3c",
                                                custom_match = custom_names, warn = FALSE)]
cat("Table A1.2 rows by edition:", paste(a12[, paste0(edition, ": ", .N), by = edition]$V1,
                                         collapse = ", "),
    "| rows without ISO3 (dropped):", a12[is.na(iso), paste(country_name, collapse = "; ")], "\n")
stopifnot(a12[!is.na(iso), .N, by = .(edition, iso)][, all(N == 1L)])
for (e in unique(a12$edition)) {
  fwrite(a12[edition == e], file.path(dir_reports, sprintf("table_A1_2_%s.csv", e)))
}

# 2025 edition from WHO GHO (reference year 2024).
report_intervals <- rbind(
  a12[!is.na(iso), .(edition, iso, prv_lo, prv_point, prv_hi)],
  st_gho[year == 2024, .(edition = "2025", iso, prv_lo, prv_point = prv, prv_hi)])
report_intervals <- merge(report_intervals, editions[, .(edition, ref_year)], by = "edition")

# ------------------------------------------------------------------------------
# 3. WHO modelled ST records (panel + 006 duplicates) and their intervals
# ------------------------------------------------------------------------------
panel_obs  <- fread(path_panel_obs)
duplicates <- fread(path_duplicates)
who_st <- rbind(
  panel_obs[product == "ST" & source_type == "who_modelled",
            .(id, iso, year, prv, references, origin = "panel")],
  duplicates[product == "ST" & source_type == "who_modelled",
             .(id, iso, year, prv, references, origin = "duplicate_006")])
stopifnot(!anyDuplicated(who_st$id),
          who_st[origin == "panel", .N] == 605L,
          # No WHO modelled NVP records exist (checked: SitRep source table).
          panel_obs[product == "NVP" & source_type == "who_modelled", .N] == 0L,
          duplicates[product == "NVP" & source_type == "who_modelled", .N] == 0L)

# Edition from the reference string; WDI records get edition "WDI".
who_st[, edition := NA_character_]
for (i in seq_len(nrow(editions))) {
  who_st[grepl(editions$ref_regex[i], references), edition := editions$edition[i]]
}
who_st[grepl("World Bank", references), edition := "WDI"]
stopifnot(!anyNA(who_st$edition))

# Join by country and edition, only for the edition's reference year (other
# years have no published interval).
intervals <- merge(who_st[, .(id, iso, year, prv, edition, origin)], report_intervals,
                   by = c("edition", "iso"), all.x = TRUE)
intervals[!is.na(ref_year) & year != ref_year,
          c("prv_lo", "prv_point", "prv_hi") := NA_real_]
intervals[, ref_year := NULL]
intervals[, point_matches := abs(prv - prv_point) <= point_tolerance]
intervals[, se_logit := (logit_pct(prv_hi) - logit_pct(prv_lo)) / (2 * z95)]
intervals[, interval_source := fifelse(
  is.na(se_logit), NA_character_,
  fifelse(edition == "2025", "WHO GHO M_Est_smk_curr (2025 edition)",
          paste0("WHO trends report ", edition, ", Annex Table A1.2")))]

# Records without a published interval: the 2025-edition (GHO) logit
# half-width for the same country, linearly interpolated between GHO years.
gho_width <- st_gho[!is.na(prv_lo) & !is.na(prv_hi),
                    .(iso, year, se_gho = (logit_pct(prv_hi) - logit_pct(prv_lo)) / (2 * z95))]
need <- intervals[is.na(se_logit), .(id, iso, year)]
if (nrow(need) > 0) {
  need[, se_fill := mapply(function(cc, yy) {
    g <- gho_width[iso == cc]
    if (nrow(g) >= 2) approx(g$year, g$se_gho, xout = yy, rule = 2)$y else NA_real_
  }, iso, year)]
  intervals[need, on = "id", `:=`(
    se_logit = i.se_fill,
    interval_source = "assumed: WHO GHO 2025-edition width, same country and year")]
}
stopifnot(!anyNA(intervals$se_logit), all(intervals$se_logit > 0))

# Interval centred on the record's own value (logit scale). For records
# whose value equals the report point this reproduces the published limits
# up to the asymmetry of WHO's intervals on the logit scale.
intervals[, `:=`(prv_lo_model = 100 * plogis(logit_pct(prv) - z95 * se_logit),
                 prv_hi_model = 100 * plogis(logit_pct(prv) + z95 * se_logit))]
setorder(intervals, iso, year, edition, id)
fwrite(intervals[, .(id, origin, iso, year, edition, prv, prv_lo, prv_point, prv_hi,
                     point_matches, se_logit, prv_lo_model, prv_hi_model,
                     interval_source)],
       path_out_intervals)

# ------------------------------------------------------------------------------
# 4. Summary and checks
# ------------------------------------------------------------------------------
point_mismatch <- intervals[!is.na(prv_point) & !point_matches]
fwrite(point_mismatch, file.path(dir_tables, "035-point_mismatch.csv"))

summary_tab <- intervals[, .(
  records = .N,
  with_published_interval = sum(!is.na(prv_lo) & !is.na(prv_hi)),
  point_matches = sum(point_matches, na.rm = TRUE),
  se_logit_median = round(median(se_logit), 3),
  se_logit_p10 = round(quantile(se_logit, 0.1), 3),
  se_logit_p90 = round(quantile(se_logit, 0.9), 3),
  v_logit_median = round(median(se_logit^2), 4),
  width_pp_median = round(median(prv_hi_model - prv_lo_model), 1)),
  by = .(origin, edition)][order(origin, edition)]
fwrite(summary_tab, file.path(dir_tables, "035-interval_summary.csv"))
print(summary_tab)
cat("Point mismatches:", nrow(point_mismatch), "\n")
if (nrow(point_mismatch) > 0) print(point_mismatch[, .(id, origin, iso, year, edition, prv, prv_point)])
