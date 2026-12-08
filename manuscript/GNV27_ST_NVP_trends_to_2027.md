# Reconstruction of national trends in tobacco smoking and nicotine vaping prevalence, from the introduction of nicotine vaping products to 2027

*Methods and results report. Analysis dated 2 to 3 December 2026.*

Tomasz Jerzyński

---

## Abstract

**Objective.** To reconstruct annual country-level trajectories of the prevalence of current tobacco smoking (ST) and current use of nicotine vaping products (NVP) among people aged 15 years and older. Trajectories run from the year NVP appeared in each country to 2027, with interpolation between and extrapolation beyond sparse, heterogeneous survey observations, and they remain plausible in the extrapolated years.

**Data.** A multi-source panel of 1,116 prevalence records (831 ST, 285 NVP) for 174 countries, compiled and made available by the Global State of Tobacco Harm Reduction project (GSTHR). The panel combines modelled estimates from four editions of the WHO global report on trends in prevalence of tobacco use (2019, 2021, 2024, 2025), Eurobarometer, GATS, STEPS and national surveys. We added NVP start years, the legal status of NVP sales (GSTHR), NVP trade data extracted from UN Comtrade with the NIPROX tool, World Bank WDI and IMF covariates, WHO Global Health Observatory series and UN World Population Prospects 2024 population estimates.

**Methods.** We fitted two Bayesian hierarchical models in Stan. For ST, the model has linear logit trends with correlated country intercepts and slopes, pooled within WHO regions, plus stationary AR(1) deviations. For NVP, the model is a logistic diffusion curve from the national start year, with a hierarchical saturation level that depends on income, baseline smoking prevalence, legal status, region and country, plus stationary AR(1) deviations. Each observation's variance has three parts: sampling variance (from an effective sample size or from published WHO uncertainty intervals), an empirically estimated between-source variance, and, for NVP, an estimated systematic Eurobarometer offset. We harmonised all WHO estimates to the 2025 edition. We validated the models on held-out final observations and ran eleven pre-specified sensitivity analyses.

**Results.** In 2027 the median national prevalence is projected at 15.6% for ST (interquartile range across countries 8.5–22.0%) and 2.3% for NVP (1.2–4.2%). In the 174 countries, the number of NVP users aged 15+ is projected to rise from 51 million (95% credible interval 42–62) in 2015 to 141 million (117–180) in 2025 and 163 million (133–222) in 2027. Scaled to the whole world, the 2027 figure is 167 million (136–227). Over the same period the number of people who smoke falls from 1,033 million (1,006–1,062) in 2015 to 958 million (914–1,004) in 2027. The population aged 15+ grows by 16% over this period, so the two counts are better compared through prevalence. Population-weighted smoking prevalence falls by 3.8 percentage points (19.2% to 15.4%), while NVP prevalence rises by 1.7 points (0.9% to 2.6%). The ST trajectories stay close to the WHO 2025-edition series: in 2027 the median absolute difference is 0.6 pp, and the global number of people who smoke is 2.1% lower than the WHO-based figure. The 2025 NVP total is 12% higher than the earlier GSTHR estimate of 129 million adults aged 17+, which lies within our 80% interval. All sensitivity variants met the pre-specified stability criteria. The choice of reference scale for Eurobarometer data was the most influential assumption, changing the 2027 global NVP total by −9.2%.

---

## 1. Introduction

Since the mid-2000s, nicotine vaping products have spread at very different speeds across countries, while the prevalence of tobacco smoking has continued a slow decline in most of them. Describing how the two products evolve together needs a consistent annual series for each country. The available data do not provide one: NVP prevalence is measured irregularly, with different instruments, minimum ages and definitions, and for about half of the countries it has not been measured at all. ST prevalence is better covered, mainly by WHO modelled estimates. However, successive WHO editions revise one another, and these estimates are not independent observations.

The reason for studying the two products together is the substitution hypothesis that underlies tobacco harm reduction. It holds that the availability of lower-risk nicotine products such as NVP can lead some people who smoke to switch, and so accelerate the decline in smoking. Evidence on this question comes from individual-level studies of switching and cessation, and from country case studies in which a rapid rise in vaping coincided with a faster fall in smoking [references to be added]. Ecological comparisons across many countries require a common, consistent description of both trends over the same period. Such a description does not yet exist for most of the world. This analysis provides it. It does not test the substitution hypothesis: the two trends are reconstructed independently, and their co-occurrence at country or global level cannot by itself establish a causal link (Section 5).

The aim of this analysis was to reconstruct annual trajectories of ST and NVP prevalence (current use, population aged 15+) for every country with a known NVP start year, from that start year to 2027. The reconstruction had four requirements:

1. use all available observations, while weighting them by their reliability;
2. carry the uncertainty from measurement, between-source disagreement and model structure through to the final estimates;
3. keep extrapolated values within plausible bounds;
4. aggregate the country trajectories into regional and global numbers of users with coherent uncertainty intervals.

---

## 2. Data

### 2.1 Prevalence panel

The primary input is a compiled dataset of prevalence records, `TS+NVP_prv-filled.csv`. The records come from many sources (WHO reports, international survey programmes, national surveys and published studies); they were collected, compiled and made available by the Global State of Tobacco Harm Reduction project (GSTHR, gsthr.org). Each record holds a product indicator (`nds`: 1 = ST, 2 = NVP), an ISO 3166 country code, the survey year, prevalence in percent, the minimum age of the surveyed population (`age_min`), and free-text `references` and `comments` that identify the source. The file contains 1,131 records for 182 units.

**Preprocessing before this analysis.** The panel was built from an earlier version of the compiled data in three scripted steps:

- *Duplicates (`006-prv-dup-src.r`).* Where several records shared the same country, product and year, non-WHO sources were preferred; 132 same-year duplicates were removed and archived. The 2019 (third) edition of the WHO report had been entered as age-standardised estimates for 2018 labelled 2019. These were replaced by the crude estimates for both sexes from Table A1.2 of the same report and assigned to 2018, so that all WHO values are crude, like the survey data.
- *Minimum age (`010-prv-min-age.r`).* `age_min` was extracted from the reference and comment text with rule-based pattern matching (for example "aged 18+", "15–64 years"). The extraction recorded only the lower bound of the population described. Terms such as "adults" were not treated as an age.
- *Missing minimum ages (`015-prv-min-age-fill.r`).* Remaining gaps were filled from external sources, and each fill carries its provenance. The sources were: WHO report tables A1.2, A1.6 and A2.4; web-verified survey documentation; and series-level rules (for example Eurobarometer 15+). Each record-level rule must match exactly one record, so a change in the inputs stops the script instead of silently skipping the rule.

**Exclusions (`030-analysis-panel.r`).** Eight units (14 records) were excluded:

- the constituent countries of the United Kingdom (GB-ENG, GB-GBN, GB-NIR, GB-SCT, GB-WLS), because the UK is analysed as GBR;
- Hong Kong SAR (CN-HK), because it is not a sovereign state;
- the Cook Islands and Tonga, which have neither an NVP start year nor NVP data.

One record was excluded as a data error: Saint Lucia, ST, 2023, 0.2%. WHO estimates for that country are 13.6% (2022) and 13.8% (2024). The source files were not modified; every exclusion is applied in code and listed in `tab/030-excluded_units.csv` and `tab/030-excluded_data_errors.csv`.

**Analytical sample.** 174 countries; 831 ST records from 173 countries and 285 NVP records from 89 countries.

**Table 1.** Records in the analytical panel by source type.

| Source type                                           |      ST |     NVP |
| ----------------------------------------------------- | ------: | ------: |
| WHO modelled estimates                                |     605 |       0 |
| Eurobarometer                                         |      25 |      67 |
| Global Adult Tobacco Survey (GATS)                    |       4 |      18 |
| WHO STEPS                                             |       3 |      13 |
| Other identified survey (national or published study) |     192 |     182 |
| Secondary source without an identified survey         |       2 |       5 |
| **Total**                                             | **831** | **285** |

Source types were assigned from the reference and comment text (`tab/030-source_review.csv`):

- The WHO modelled estimates are 596 records from the four editions of the WHO trends report, plus 9 PHL records from World Bank WDI that reproduce WHO estimates.
- The 47 NVP records taken from the e-cigarette table of the 2025 WHO report are survey results, not modelled estimates. Each was assigned to its underlying survey (11 GATS, 8 STEPS, 1 Eurobarometer, 27 national).
- The single record that cites the International Tobacco Control (ITC) project, CHN 2015 NVP, was assigned to the China Adult Tobacco Survey, the nationally representative source.

**Data density.** For ST, the modal country has 4 records (92 countries); 11 countries have 2 or fewer. For NVP, 85 of the 174 countries have no record, 36 have one, 14 have two and 39 have three or more. The most frequent minimum age is 15 (ST 675/831; NVP 167/285); 68 NVP records refer to adults aged 18+. Three NVP records report a prevalence of 0.0% (IND 2017, IRN 2021, KHM 2021). No NVP record precedes the country's NVP start year.

### 2.2 NVP start year, legal status and trade data

- **NVP start year** (`start_dt.csv`, 214 countries): the first year NVP were present on the national market; it defines the beginning of each trajectory. No official record of this date exists. In most countries NVP did not arrive through a formal market opening, a law or a licensing decision; they appeared through grassroots initiatives and consumer interest. The start years are therefore the author's own estimates (T. Jerzyński), triangulated from many dispersed sources: scientific and press articles, legislative archives, blogs, expert statements and information obtained directly from residents of the countries concerned. They are approximations, but we consider them a good approximation of when NVP actually entered each market. Ireland has no entry, so it was assigned the UK start year (2007); the assumption is flagged in the derived data. The earliest start year in the panel is 2004 (China).
- **Legal status of NVP sales** (`NVP-salelaw.csv`, 205 countries after removing a duplicated row for Nepal). Like the prevalence panel, these data were compiled from many sources and made available by GSTHR (gsthr.org). Coding: 0 = sale banned, 1 = sale allowed, 2 = no specific law or no information. Thirty records with a missing code but a text label ("no specific law", "no information") were recoded to 2. This gives 93 countries in the allowed category, 53 banned and 59 in category 2. The distinction between "no law" and "no information" is unknown for half of category 2 and was not used.
- **Trade data** (UN COMTRADE, HS 2404.12, `vaping_nicotine_240412_M.csv`). The NVP trade series were extracted from UN Comtrade with the NIPROX tool (Jerzyński, 2026), which derives proxy indicators of the market dynamics of modern nicotine products, including NVP, from international trade statistics. This HS code exists only from HS2022, so the data cover 2022–2025 (115 countries in total). Trade data were used only as a cross-sectional market-size indicator in sensitivity analyses, not as a time series.

### 2.3 Country covariates and population

Covariates are described in Table 2. Time-varying indicators were averaged over 2015–2024: GNI as a geometric mean, the other indicators as arithmetic means. Saturation is modelled as a time-invariant country trait, so its covariates are time-invariant as well.

**Table 2.** Country-level covariates.

| Covariate                                   | Source                                                                                                              | Role                                  |
| ------------------------------------------- | ------------------------------------------------------------------------------------------------------------------- | ------------------------------------- |
| GNI per capita, Atlas method (log)          | WDI `NY.GNP.PCAP.CD`                                                                                                | main model                            |
| ST prevalence in the NVP start year (logit) | WHO GHO `M_Est_smk_curr` (current tobacco smoking, crude, both sexes, 15+), linear interpolation on the logit scale | main model                            |
| WHO region                                  | WHO GHO country dimension                                                                                           | grouping level                        |
| Legal status of NVP sales                   | `NVP-salelaw.csv`                                                                                                   | main model (weakly informative prior) |
| GNI per capita, PPP                         | WDI `NY.GNP.PCAP.PP.CD`                                                                                             | sensitivity                           |
| Urban population (%)                        | WDI `SP.URB.TOTL.IN.ZS`                                                                                             | sensitivity                           |
| Internet users (%)                          | WDI `IT.NET.USER.ZS`                                                                                                | sensitivity                           |
| Share aged 15–24 among 15+                  | UN WPP 2024                                                                                                         | sensitivity                           |
| NVP imports per person 15+ (USD, 2022)      | UN COMTRADE / WPP                                                                                                   | sensitivity                           |

**Gap filling** (each fill is listed in `tab/050-gap_fills.csv`):

- **GNI Atlas** is available from WDI for 171 countries. For Taiwan and Eritrea, GNI was approximated by IMF WEO GDP per capita multiplied by the country-specific GNI/GDP ratio (ratio = 1 for Taiwan). On the 169 countries that have both sources, this method differs from WDI by a median of 2.7%. For DPR Korea, the geometric mean of low-income countries (USD 658) was used.
- **Baseline ST** comes from WHO GHO for 165 countries. For eight countries without WHO estimates, the earliest panel ST record was used; for Trinidad and Tobago, which has no ST data at all, the mean logit of high-income Latin American and Caribbean countries (16.5%).
- **Taiwan** is missing from both the WDI and WHO classifications. It was assigned to East Asia & Pacific (high income) and the WHO Western Pacific Region.
- **Sensitivity covariates** were not filled.

Log GNI and baseline ST are almost uncorrelated in the countries that inform saturation, those with at least two NVP points (Spearman ρ = −0.17; 0.49 across all 174 countries), so both enter the main model. Internet use, urbanisation and GNI PPP correlate strongly with log GNI (ρ 0.57–0.84), so in sensitivity analyses they replace it rather than being added to it.

**Population.** Denominators are UN World Population Prospects 2024 single-age, both-sex mid-year populations: estimates to 2023, medium-variant projections for 2024–2030. They were tabulated for ages 0+ and from every minimum age present in the panel. WPP and WDI `SP.POP.TOTL` (2022) differ by more than 5% for seven countries (MDA +20%, ALB +15%, TGO +13%, TTO +10%, QAT +9%, BGR +6%, PSE +5%). We still used WPP everywhere, because it is the only uniform source with age-specific projections to 2027.

### 2.4 Data sources and provenance

All external data were downloaded on 3 December 2026. The URL and timestamp of each download are stored next to the raw file (`data/external/*.source.txt`, `tab/050-download_log.csv`).

| Source                                                                                                                                                                                                                                                                                                                    | Content used                                                                                            | Access                                                       |
| ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------ |
| World Health Organization. *WHO global report on trends in prevalence of tobacco use 2000–2025, third edition.* Geneva: WHO; 2019. ISBN 978-92-4-000003-2                                                                                                                                                                 | ST estimates; Table A1.2 (point estimates and 95% intervals, 2018)                                      | WHO IRIS                                                     |
| World Health Organization. *WHO global report on trends in prevalence of tobacco use 2000–2025, fourth edition.* Geneva: WHO; 2021. ISBN 978-92-4-003932-2                                                                                                                                                                | ST estimates; Table A1.2 (2020)                                                                         | WHO IRIS                                                     |
| World Health Organization. *WHO global report on trends in prevalence of tobacco use 2000–2030.* Geneva: WHO; 2024. ISBN 978-92-4-008828-3                                                                                                                                                                                | ST estimates; Table A1.2 (2022)                                                                         | WHO IRIS                                                     |
| World Health Organization. *WHO global report on trends in prevalence of tobacco use 2000–2024 and projections 2025–2030.* Geneva: WHO; 2025. ISBN 978-92-4-011627-6                                                                                                                                                      | ST estimates (2024); e-cigarette survey table A2.4; minimum ages                                        | WHO IRIS                                                     |
| WHO Global Health Observatory, indicator `M_Est_smk_curr`                                                                                                                                                                                                                                                                 | 2025-edition ST series (2000–2030) with uncertainty bounds                                              | `ghoapi.azureedge.net/api/M_Est_smk_curr`                    |
| WHO Global Health Observatory, country dimension                                                                                                                                                                                                                                                                          | WHO regions                                                                                             | `ghoapi.azureedge.net/api/DIMENSION/COUNTRY/DimensionValues` |
| World Bank. *World Development Indicators*                                                                                                                                                                                                                                                                                | GNI Atlas and PPP, GDP per capita, urban population, internet users, total population, country metadata | WDI API (R package `WDI`)                                    |
| International Monetary Fund. *World Economic Outlook*, `NGDPDPC`                                                                                                                                                                                                                                                          | GDP per capita for gap filling                                                                          | `imf.org/external/datamapper/api/v1/NGDPDPC`                 |
| United Nations, Department of Economic and Social Affairs, Population Division. *World Population Prospects 2024*                                                                                                                                                                                                         | Population by single age, 2000–2030; world aggregate (LocID 900)                                        | `population.un.org/wpp` (CSV files, medium variant)          |
| Jerzyński, T., Mzhavanadze, G., Stimson, G. V. (2026). Estimation of the global number of nicotine vapers in 2025. *Global Epidemiology*, 11, 100257. https://doi.org/10.1016/j.gloepi.2026.100257                                                                                                                        | Earlier estimates of the global number of NVP users, 2018–2025 (comparison only)                        | published article                                            |
| Jerzyński, T. Estimated year of NVP market entry by country (unpublished compilation from scientific and press articles, legislative archives, blogs, expert statements and direct information from residents)                                                                                                            | NVP start year (`start_dt.csv`)                                                                         | author's own data                                            |
| Global State of Tobacco Harm Reduction (GSTHR). Compiled multi-source data on ST and NVP prevalence and on the legal status of NVP sales                                                                                                                                                                                  | Prevalence panel (`TS+NVP_prv-filled.csv`); legal status (`NVP-salelaw.csv`)                            | gsthr.org                                                    |
| Jerzyński, T. (2026). *towije/niprox: NIPROX: Source snapshot from 2026-11-05* (Version 1.0.1) [Proxy indicator of the market dynamics of modern nicotine products using international trade statistics from the United Nations Comtrade Database (UN Comtrade); R, csv]. Zenodo. https://doi.org/10.5281/zenodo.24833242 | NVP imports, HS 2404.12, 2022–2025, extracted from UN Comtrade                                          | `vaping_nicotine_240412_M.csv`                               |
| European Commission, Special Eurobarometer surveys on tobacco and electronic cigarettes; GATS; WHO STEPS; national surveys                                                                                                                                                                                                | Survey prevalence records                                                                               | as cited record by record in the panel (`references`)        |

---

## 3. Methods

### Overview: what feeds into the models

Two separate statistical models are fitted, one for tobacco smoking and one for vaping. Each produces, for every analysed country and every year, an estimate of the proportion of adults (aged 15 and over) who currently use the product, with an uncertainty range. The inputs are listed in plain terms below; the technical specification follows in Sections 3.1–3.7.

**Table 2a.** Inputs to the two models.

| Input                                           | What it is                                                                                                | Smoking model                                                         | Vaping model                                                                                            |
| ----------------------------------------------- | --------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| Observed smoking prevalence                     | WHO modelled estimates (all from the 2025 edition) and survey results                                     | the data being fitted                                                 | —                                                                                                       |
| Observed vaping prevalence                      | survey results (national surveys, Eurobarometer, GATS, STEPS)                                             | —                                                                     | the data being fitted                                                                                   |
| Year vaping products entered the market         | first year of presence on the national market; the author's estimate from dispersed sources (Section 2.2) | start of the reported period                                          | start of each country's uptake curve                                                                    |
| Type of source of each record                   | WHO estimate, Eurobarometer, other survey, secondary source                                               | sets how much weight each record receives                             | sets the weight; Eurobarometer readings are adjusted for their systematic difference from other surveys |
| Minimum age of the survey                       | e.g. 15+, 18+                                                                                             | small adjustment to the common 15+ population                         | small adjustment to the common 15+ population                                                           |
| WHO region                                      | the six WHO regions                                                                                       | countries' levels and trends are drawn towards their regional average | adjusts the expected ceiling of vaping uptake                                                           |
| National income                                 | gross national income per person, 2015–2024 average                                                       | —                                                                     | predicts the expected ceiling of vaping uptake                                                          |
| Smoking prevalence when vaping products arrived | WHO estimate for the start year                                                                           | —                                                                     | predicts the expected ceiling of vaping uptake                                                          |
| Legal status of vaping product sales            | allowed, banned, or no specific law / no information (GSTHR)                                              | —                                                                     | predicts the expected ceiling of vaping uptake                                                          |
| Population aged 15+                             | UN World Population Prospects 2024                                                                        | converts prevalence into numbers of users (after fitting)             | converts prevalence into numbers of users (after fitting)                                               |

Trade data on vaping product imports, internet use, urbanisation and the age structure of the population were tested only in sensitivity analyses; they are not part of the main models.

**From 89 countries with vaping data to 174 countries.** Both models are hierarchical: they estimate each country's trajectory and, at the same time, the typical pattern across countries and how that pattern depends on country characteristics.

- *Smoking.* Data exist for 173 of the 174 countries, so the smoking trajectories rest almost entirely on each country's own observations. Trinidad and Tobago has none and receives the average trajectory of its region.
- *Vaping, countries with data (89).* Each trajectory follows the country's own observations and is guided by the common uptake curve in the years before the first and after the last observation.
- *Vaping, countries without data (85).* The trajectory is predicted. The uptake curve starts in the country's own start year. Its expected ceiling comes from the country's income, its smoking prevalence when vaping products arrived, the legal status of sales and its WHO region. The speed and timing of uptake take the typical values estimated across countries with data. These relationships are learnt mostly from the 53 countries with two or more vaping observations (Section 4.1). Predictions for countries without data carry correspondingly wider uncertainty, which is propagated into all regional and global totals (Table 8).

**Which countries are analysed, and why the rest of the world is not modelled.** A country is analysed if it has a known start year for vaping products and at least one prevalence record in the GSTHR data, which gives 174 countries.

Another 41 countries and territories have a known start year but no prevalence record for either smoking or vaping. Most are small states and territories (for example Monaco, Puerto Rico, Greenland), together with a few larger countries with little survey coverage (for example Angola, Sudan, Syria, Tajikistan). Modelling these would mean producing trajectories for both products without a single direct observation, so the estimates would be entirely predicted. Many of these places are not WHO Member States and have no WHO smoking estimate, which the vaping model also needs as an input.

All non-analysed areas together hold only 1.7–2.2% of the world population aged 15+. They therefore receive no country trajectories. Instead, worldwide totals of vaping users are obtained by scaling the 174-country totals by population coverage, assuming the same average prevalence as the analysed countries (Section 3.9). This adds at most 2.2% to any yearly total, so excluding these areas from country-level modelling does not materially affect global estimates.

### 3.1 Outcome definition

The outcome is the prevalence of *current use*. Definitions differ between surveys (daily or occasional use; past 30 days; "currently use"), but we treat them as measuring the same quantity and let the between-source variance (Section 3.3) absorb the differences. Both trajectories are expressed for the population aged 15+. Records with a different minimum age are kept as reported and handled by an observation-level age effect, not by adjusting the source values.

### 3.2 Observation-level uncertainty

Sample sizes and confidence intervals are not available record by record. Retrieving them was judged not worthwhile, for three reasons:

1. 73% of ST records are WHO modelled estimates, for which the WHO reports publish uncertainty intervals.
2. Eurobarometer sample sizes follow from its documented methodology.
3. For the remaining surveys, between-survey disagreement (several percentage points) is much larger than sampling error (typically ±0.3–1 pp), so knowing n would not reduce the dominant error.

Each record was therefore assigned a sampling variance on the logit scale, by source class:

| Source class                                   | Basis of sampling variance                                                  |
| ---------------------------------------------- | --------------------------------------------------------------------------- |
| WHO modelled estimates                         | published 95% interval: SE = (logit(upper) − logit(lower)) / (2 × 1.96)     |
| Eurobarometer                                  | n_eff = 1,000 / deff 1.5 ≈ 667 (Cyprus, Luxembourg, Malta: 500 / 1.5 ≈ 333) |
| GATS, STEPS, other identified surveys          | n_eff ≈ 2,000                                                               |
| Secondary sources without an identified survey | n_eff ≈ 1,000                                                               |

For surveys, v = 1 / (n_eff · p · (1 − p)) on the logit scale. Zero prevalences were floored at 0.5 / n_eff so that the logit is finite.

Script `035-who-st-estimates.r` extracted the WHO intervals from Table A1.2 of the 2019, 2021 and 2024 reports and from the GHO for the 2025 edition. Each WHO edition contributes only its reference year to the panel (2018, 2020, 2022, 2024). The point estimates matched the report values for all 596 WHO records. The median logit SE was 0.16–0.19, which corresponds to a median interval width of 8–10 pp. The 2024 report does not state the interval level, so 95% was assumed, as in the earlier editions. For the 9 PHL records from WDI, the interval width was taken from the 2025-edition GHO series.

### 3.3 Between-source variance and the Eurobarometer offset

Sampling variance does not capture differences in definition, mode and coverage between sources. An additional variance component τ² was therefore estimated from pairs of records for the same country and product that are at most one year apart (`040-between-source-variance.r`). We used the panel together with the 132 archived same-year duplicates. Of 671 candidate pairs, three kinds were excluded:

- 308 pairs of the same source type in different years, which are mostly consecutive waves of one series;
- 58 same-year pairs with identical values, which are the same number published twice;
- 7 pairs of two WHO estimates, which are edition revisions rather than independent sources.

This left 298 pairs: 111 NVP pairs from 26 countries, and 187 ST pairs (170 WHO–survey pairs from 50 countries, 17 survey–survey pairs from 7 countries).

For each pair, the logit difference was modelled as d ~ N(β·Δt, v₁ + v₂ + 2τ²), where β is the mean annual change. τ² was estimated by profile maximum likelihood, with 95% intervals from a country-cluster bootstrap (2,000 replicates, seed 20261202).

**Table 3.** Between-source variance.

| Product | Pair class                                 | Pairs (countries) | τ² (95% CI)              | τ (logit) | τ in pp at typical prevalence |
| ------- | ------------------------------------------ | ----------------: | ------------------------ | --------: | ----------------------------: |
| NVP     | survey–survey                              |          111 (26) | 0.174 (0.082–0.29)       |      0.42 |                     2.0 at 5% |
| NVP     | survey–survey, net of Eurobarometer offset |          111 (26) | **0.093** (0.052–0.13)   |      0.30 |                             — |
| ST      | WHO–survey, original WHO editions          |          170 (50) | 0.015 (0.003–0.032)      |      0.12 |                    2.0 at 20% |
| ST      | WHO–survey, WHO side from the 2025 edition |          170 (50) | **0.0085** (0.001–0.019) |      0.09 |                    1.5 at 20% |
| ST      | survey–survey                              |            17 (7) | 0.004 (0–0.016)          |      0.07 |                    1.0 at 20% |

Values in bold enter the main models.

**Systematic Eurobarometer offset.** In 82 Eurobarometer–national survey pairs from 20 countries, the national survey was higher in 73% of pairs. Adding a constant Eurobarometer offset to the pair model gave δ = −0.48 logit (country-bootstrap SE 0.12; 95% CI −0.70 to −0.23), and τ² for NVP fell to 0.093. About half of the between-source disagreement in NVP is therefore systematic. For ST, no comparable offset was found (+0.04 in WHO–survey pairs).

**Reference scale decision.** The NVP model uses non-Eurobarometer surveys as the reference scale, so Eurobarometer readings are adjusted upwards (odds × ≈1.6 at δ = −0.48). Eurobarometer covers only EU member states, while every other country is measured exclusively by other surveys. Using Eurobarometer as the reference would have shifted most of the world onto the scale of a single regional instrument. This is a harmonisation decision, not a correction towards the truth. Face-to-face Eurobarometer interviews may favour under-reporting, but some national surveys are online panels that may over-represent users. The decision matters most for the 11 countries whose NVP data come only from Eurobarometer: BGR, CYP, DEU, HUN, LTU, MLT, NLD, POL, ROU, SVK and SVN.

### 3.4 Harmonisation of WHO estimates to the 2025 edition

Each WHO edition re-estimates a country's entire series. The median revision between editions is 0.7–0.9 pp, but it exceeds 5 pp in eight countries. For example, Lebanon 2022 is 34.0% in the 2024 edition and 45.7% in the 2025 edition; TLS, NRU, KGZ, VUT, PER, IDN and MMR show similar revisions. A preliminary model that treated records from different editions as repeated measurements averaged the old and new levels, and projected 34.6% for Lebanon in 2027 against a latest WHO estimate of 47%.

All WHO records were therefore replaced by values from the 2025 edition (GHO series), each with that edition's own interval (Table 4). The years 2007, 2010 and 2015 from the same edition were added to anchor the early part of the trajectories. All substitutions are listed in `tab/060-who_harmonisation.csv`.

**Table 4.** Harmonisation of WHO ST records.

| WHO records                                                                               | Number | Countries |
| ----------------------------------------------------------------------------------------- | -----: | --------: |
| 2025 edition, unchanged                                                                   |    155 |       155 |
| replaced by 2025-edition value, year published in GHO (2020, 2022)                        |    298 |       152 |
| replaced by 2025-edition value, year interpolated on the logit scale (2018; PHL from WDI) |    138 |       133 |
| kept, because the country has no GHO series (BRB, DOM, ERI, NAM, YEM)                     |     14 |         5 |
| added: 2025 edition, years 2007, 2010, 2015                                               |    493 |       165 |

The median change was 0.7 pp in published years and 1.3 pp in interpolated years. After harmonisation, the ST model uses 1,293 observations (1,098 WHO, 195 survey) from 173 countries. Trinidad and Tobago has no ST observation and receives a region-level trajectory. Thirty-one records from before 2000 (long series for FIN, KOR, NOR and USA) were excluded, so that 50 years of data do not determine a single linear trend.

The between-source variance for ST was re-estimated with the WHO side of each pair taken from the 2025 edition (τ² = 0.0085), so that it is consistent with the harmonised data. The previous value (0.0152) was kept as a sensitivity variant.

### 3.5 Tobacco smoking trend model

For country *c* and year *t* (2000–2027), true prevalence aged 15+ is modelled as

logit p(c,t) = a(c) + b(c) · (t − 2015)/10 + η(c,t).

**Country trends.** Country intercepts a(c) and slopes per decade b(c) are bivariate normal with an LKJ(2) correlation prior. Country effects are partially pooled towards WHO-region means, which are in turn pooled towards a global mean.

**Deviations.** η(c,t) is a stationary AR(1) process started from its stationary distribution: ρ ~ Beta(3, 2), innovation SD ~ half-N(0, 0.1). Because it is stationary, extrapolated deviations stay within s_η / √(1 − ρ²) of the trend line.

**Observation model.** For observation *i*,

logit(prv_i) ~ N(logit p(c_i, t_i) + γ_age(i), √(v_i + τ²)),

with τ² = 0.0085 fixed and the age effects γ relative to 15+ given N(0, 0.5) priors.

**Other priors.** The global intercept is N(−1.5, 1), about 18% at 2015. The global slope is N(0, 0.5) per decade. Region SDs are half-N(0, 0.5) for intercepts and half-N(0, 0.25) for slopes. Country SDs are half-N(0, 1) for intercepts and half-N(0, 0.25) for slopes.

### 3.6 Nicotine vaping trend model

For country *c* at *s* = 0, …, 23 years after its NVP start year, the latent curve is a logistic diffusion curve,

μ(c,s) = K(c) · g(r(c) · (s − m(c))),  g(x) = 1 / (1 + e^(−x)),

and logit p(c,s) = logit μ(c,s) + η(c,s), where η is a stationary AR(1) process as in the ST model (innovation SD ~ half-N(0, 0.3)). For numerical stability the curve is computed on the log scale.

**Saturation level (hierarchical).** The saturation level is modelled as

logit K(c) = μ_K + β₁·log GNI(c) + β₂·logit ST₀(c) + β_ban·[banned] + β_nolaw·[no law / no information] + u_region + u_country,

with standardised continuous covariates and N(0, 0.5) priors on all β. The legal-status coefficients have deliberately weak priors. The other priors are μ_K ~ N(−2.5, 1) (K ≈ 8% at average covariates), region SD ~ half-N(0, 0.5) and country SD ~ half-N(0, 1). Shrinkage of K towards covariate- and region-predicted means is the main safeguard against implausible extrapolation. For the 85 countries without NVP data, the trajectory is determined entirely by this structure.

**Growth rate and midpoint.** Both are log-normal around common means: log r ~ N(μ_r, s_r), with μ_r ~ N(log 0.3, 0.5); log m ~ N(μ_m, s_m), with μ_m ~ N(log 12, 0.5). The between-country SDs are half-N(0, 0.3).

**Observation model.**

logit(prv_i) ~ N(logit p(c_i, s_i) + δ·EB_i + γ_age(i), √(v_i + τ²)),

with τ² = 0.093 and δ ~ N(−0.48, 0.15). The prior SD approximates the standard error of the pair estimate (RMS pair difference 0.70 / √20 countries ≈ 0.16). It is somewhat wider than the later bootstrap SE (0.12), and therefore conservative.

**Minimum-age effects.** With weak N(0, 0.5) priors, the model attributed about +0.4 logit to surveys of adults aged 18+. These surveys come mainly from high-prevalence countries (USA, GBR, CAN), so the age term absorbed between-country differences and pulled their 15+ trajectories about 30% below all their observations. The age effect is, however, bounded by population arithmetic. People aged 15–17 make up about 5% of the population aged 15+, so even if they used NVP two to three times as often as adults, prevalence at 15+ would be at most 5–10% (relative) higher than at 18+. We therefore used demographically derived priors on the logit scale: 18+ vs 15+ N(−0.05, 0.05); 16–17 vs 15+ N(−0.02, 0.02); under 15 vs 15+ N(0, 0.05). In the ST model the age effects were already close to zero under weak priors (18+: −0.03; 90% interval −0.09 to 0.02), and the priors were left unchanged.

**Curve choice.** The rule was fixed before fitting: a Gompertz curve would replace the logistic curve only if its expected log predictive density on held-out observations were higher by more than two standard errors of the difference. The observed difference was +1.4 (SE 3.2) on 39 held-out observations, so the logistic curve was retained. The Gompertz model is reported as a sensitivity variant.

### 3.7 Estimation

Both models were written in Stan and run directly through CmdStan 2.38 from R (`lib/cmdstan_helpers.r`). Each fit used 4 chains, 1,000 warm-up iterations and seed 20261203:

- ST: 2,000 sampling iterations per chain thinned by 8, adapt_delta 0.95;
- NVP: 4,000 sampling iterations per chain thinned by 16, adapt_delta 0.95, maximum tree depth 12.

Each fit keeps 1,000 posterior draws, and all derived quantities are computed draw by draw. Intervals are central posterior credible intervals (95% and 80%) for prevalences and user counts, and 90% for model parameters.

**Convergence.** The main models had no divergent transitions and E-BFMI was above 1.6. All hyperparameters had R-hat ≤ 1.007. For substantive quantities (country parameters and trajectory cells, excluding about 5,000 standard-normal innovations), the maximum R-hat was 1.013 for ST and 1.018 for NVP; the latter is a single trajectory cell, GBR 2026. The minimum bulk ESS was 624 for ST and 456 for NVP. A refit of the NVP model with 8 chains and a different seed changed the country medians by a median of 0.04 pp and the global total by 0.4%, so the small R-hat excess has no material effect.

### 3.8 Hold-out validation

In countries with at least three observations, all observations from the last year with data were held out and the model was refitted. Coverage was computed for posterior predictive draws of the held-out observations, including v and τ².

### 3.9 Numbers of users and aggregation

For each posterior draw, the number of users in a country and year is prevalence × population aged 15+ (WPP 2024). Regional and global totals are summed within each draw before quantiles are taken, so the intervals keep the correlation between countries that arises from shared model parameters. Population-weighted prevalence is total users divided by total population aged 15+.

- *Analysed countries (`080`, `130-nvp-users-global.r`).* A country contributes NVP users from its start year onwards; before that year its NVP prevalence is zero by definition. The series begins in 2004 (China only until 2006). The 174 countries hold about 98% of the world's population.
- *World (`140-nvp-users-world.r`).* Panel totals were multiplied by the ratio of the world population aged 15+ to the panel population aged 15+, both from WPP 2024 (LocID 900). Panel coverage is 97.8–98.3%, so the factor is 1.017–1.022. Because the factor is fixed within a year, every quantile scales exactly. This assumes that NVP prevalence in non-analysed countries equals the panel's population-weighted prevalence in the same year.
- *Decomposition of change (`170-change-decomposition.r`).* The change in the number of users between 2015 and 2027 was split into two parts. The *population effect* is the change that would have occurred had population-weighted prevalence stayed at its 2015 level: prevalence₂₀₁₅ × population₂₀₂₇ − users₂₀₁₅. The *prevalence effect* is the remainder: users₂₀₂₇ − prevalence₂₀₁₅ × population₂₀₂₇. The split was computed draw by draw for each product separately. The constant-prevalence reference is an accounting device, not a causal scenario. Shifts in population between countries with different prevalence are counted in the prevalence effect.

### 3.10 Plausibility checks

The 2027 projections were screened with pre-set flags (`tab/080-plausibility_flags.csv`):

- an NVP median more than twice the latest observation;
- an NVP upper 95% bound above 25%;
- a 95% interval wider than 15 pp;
- for ST, a 2027 median more than 5 pp from the latest observation.

### 3.11 Sensitivity analyses

Eleven variants were fitted, each changing a single assumption of the main model (`090`–`110`). Before fitting, a variant was declared *stable* if it met all three of the following criteria:

1. the 2027 global number of users (median) changes by less than 10%;
2. the median absolute change in country medians for 2027 is below 0.5 pp (NVP) or 1 pp (ST);
3. the main-model median lies within the variant's 95% interval in at least 95% of countries.

The variants were:

- n_eff × 0.5 and × 2 (both products);
- τ² for ST from the original WHO editions;
- for NVP:
  - no legal-status covariate;
  - no Eurobarometer offset, with τ² = 0.174;
  - Gompertz curve;
  - looser priors on the SDs of growth rate and midpoint (SD 1);
  - persistent deviations (ρ fixed at 0.95);
  - 8 chains with a different seed.

### 3.12 Comparison with external estimates

**Smoking (`150-st-vs-who.r`).** The ST trajectories were compared with the WHO 2025-edition series (GHO) in the 165 countries that have one. The comparison covers 2015, 2020, 2022 and 2024, which are WHO estimates and model inputs, and 2025 and 2027, which are WHO projections and were not model inputs. WHO does not publish 2026–2029, so its 2027 value and bounds were interpolated on the logit scale between the 2025 and 2030 projections. The measures are:

- the difference between our posterior median and the WHO point value;
- whether the WHO value lies within our 95% interval, and whether our median lies within the WHO 95% interval;
- the change between 2024 and 2027 in both series;
- the number of people who smoke over the 165 countries: ours summed draw by draw, WHO as point value × population (WPP 2024).

**Vaping (`160-nvp-vs-previous-estimates.r`).** World NVP user totals (Section 3.9) were compared with two published estimates:

- the earlier GSTHR estimate (GNV25; Jerzyński, Mzhavanadze and Stimson, 2026), which covers adults aged 17+ in 198 countries and gives point estimates without intervals. It imputes missing countries from group means by income group, UN subregion and sales regulation, and projects to the reference year with inflation-adjusted NVP market-size growth ratios;
- the WHO 2025 report's estimate of at least 86 million e-cigarette users aged 15+, which summarises surveys conducted in 2014–2024.

To show the effect of the different age bases, our totals are also given for ages 17+, scaled by the world population ratio 17+/15+ (WPP 2024; 0.956–0.957). This scaling assumes that prevalence at ages 15–16 equals the 15+ average.

### 3.13 Software and reproducibility

All scripts are in R (packages `data.table` and `ggplot2`), numbered by execution order (`030`–`170`), and validate row counts, keys and missing values at each step. Source files are never modified; all exclusions and recodings are applied in code and logged in `tab/`. Random procedures use fixed seeds. Every number in this report is generated by these scripts and can be traced to a file in `tab/` or `data/derived/`.

---

## 4. Results

### 4.1 Model parameters

**Table 5.** Selected posterior parameters (mean, 90% credible interval).

| Parameter                                             | Estimate                           |
| ----------------------------------------------------- | ---------------------------------- |
| ST: global mean slope (logit per decade)              | −0.22 (−0.28 to −0.14)             |
| ST: SD of country slopes                              | 0.154 (0.133–0.176)                |
| ST: AR(1) innovation SD                               | 0.005 (0–0.011)                    |
| NVP: saturation K at average covariates, sale allowed | 4.8% (logit −2.99; −3.39 to −2.41) |
| NVP: log GNI, per SD                                  | +0.46 (0.25–0.69)                  |
| NVP: logit ST in start year, per SD                   | +0.33 (0.07–0.58)                  |
| NVP: sale banned vs allowed                           | −0.53 (−0.89 to −0.15)             |
| NVP: no specific law / no information vs allowed      | +0.19 (−0.32 to 0.72)              |
| NVP: SD of country effects on logit K                 | 0.64 (0.37–0.82)                   |
| NVP: SD of region effects on logit K                  | 0.18 (0.01–0.47)                   |
| NVP: midpoint m (years after start)                   | 14.1 (11.5–19.3)                   |
| NVP: Eurobarometer offset δ (prior mean −0.48)        | −0.55 (−0.68 to −0.40)             |
| NVP: AR(1) autocorrelation ρ                          | 0.75 (0.46–0.94)                   |
| NVP: AR(1) innovation SD                              | 0.15 (0.05–0.23)                   |
| NVP: minimum age 18+ vs 15+                           | −0.01 (−0.09 to 0.07)              |

ST trends are effectively linear on the logit scale (s_η ≈ 0.005). The data shift the Eurobarometer offset slightly beyond its prior mean. The effect of a sales ban is clearly negative and its 90% interval excludes zero, even though its prior was weak. Median posterior saturation is 5.7% in the 83 countries where sale is allowed, 2.7% in the 48 countries with a ban and 2.6% in the 43 countries without a specific law or information (`tab/070-K_by_country.csv`). Most of the variation in K is between countries (SD 0.64) rather than between regions (0.18).

### 4.2 Hold-out validation

**Table 6.** Predictive performance on held-out final observations.

| Model                | Held-out obs. (countries) | 80% coverage | 95% coverage | Mean error (pp) | Mean absolute error (pp) |
| -------------------- | ------------------------: | -----------: | -----------: | --------------: | -----------------------: |
| ST, WHO estimates    |                 158 (158) |         0.99 |         1.00 |           −0.15 |                     0.92 |
| ST, surveys          |                   11 (11) |         0.64 |         0.82 |           −0.31 |                     2.38 |
| NVP, logistic (main) |                   39 (39) |         0.90 |         0.95 |           −1.18 |       1.75 (median 0.92) |
| NVP, Gompertz        |                   39 (39) |         0.82 |         0.92 |           −1.36 |       1.78 (median 0.85) |

The ST result for WHO estimates is optimistic: after harmonisation, the held-out 2024 WHO value and the training values come from the same WHO model run. The NVP model has nominal 95% coverage but under-predicts recent rapid increases, for example:

- Czechia 2024: observed 13.9%, predicted 9.3%;
- Estonia 2024: 13.5% vs 8.7%;
- New Zealand 2024: 14.0% vs 9.4%.

The largest misses were Serbia 2023 (18.4% against a prediction of 1.4% based on a single point four years earlier) and Latvia 2023 (Eurobarometer 8.0% vs 1.8%).

### 4.3 Prevalence in 2027

**Table 7.** Distribution of country posterior medians in 2027 (174 countries).

| Product |  Min |   Q1 | Median |    Q3 |         Max | Median width of 95% CrI (pp) |
| ------- | ---: | ---: | -----: | ----: | ----------: | ---------------------------: |
| ST      | 2.0% | 8.5% |  15.6% | 22.0% | 45.0% (LBN) |                          5.6 |
| NVP     | 0.3% | 1.2% |   2.3% |  4.2% | 17.5% (SRB) |                          6.7 |

**Table 8.** NVP in 2027 by number of NVP data points.

| NVP data points        | Countries | Median NVP 2027 | Median width of 95% CrI (pp) |
| ---------------------- | --------: | --------------: | ---------------------------: |
| ≥3                     |        39 |            5.6% |                          8.3 |
| 2                      |        14 |            2.6% |                          5.0 |
| 1                      |        36 |            2.3% |                          6.1 |
| none (covariates only) |        85 |            1.5% |                          6.0 |

In absolute terms, intervals are widest where prevalence is highest, among the countries with the most data. In relative terms (upper/lower bound), they are widest in countries without data.

**Table 9.** The 15 countries with the highest projected NVP prevalence in 2027 (posterior median, 95% CrI, %).

| ISO | WHO region | NVP points | ST 2027          | NVP 2027        |
| --- | ---------- | ---------: | ---------------- | --------------- |
| SRB | EUR        |          3 | 34.4 (28.9–40.3) | 17.5 (6.7–36.1) |
| BRN | WPR        |          2 | 14.7 (12.0–17.6) | 13.2 (6.4–25.1) |
| CZE | EUR        |         12 | 21.8 (19.7–24.1) | 12.9 (7.0–21.7) |
| NZL | WPR        |          5 | 7.8 (6.6–9.1)    | 12.6 (6.9–21.8) |
| EST | EUR        |         10 | 19.9 (17.1–22.8) | 12.1 (6.6–19.6) |
| FRA | EUR        |          4 | 26.7 (23.3–30.3) | 11.5 (6.3–20.2) |
| GBR | EUR        |         14 | 11.2 (10.2–12.4) | 11.3 (6.9–19.0) |
| JOR | EMR        |          1 | 34.3 (29.1–39.8) | 10.6 (4.6–23.4) |
| LUX | EUR        |          4 | 21.1 (18.3–24.5) | 9.2 (4.8–17.9)  |
| AND | EUR        |          0 | 30.6 (24.8–36.8) | 8.6 (1.7–31.0)  |
| IRL | EUR        |         10 | 15.5 (14.0–17.2) | 8.5 (5.3–14.8)  |
| ISL | EUR        |          3 | 8.2 (6.9–10.0)   | 8.3 (4.2–17.7)  |
| LVA | EUR        |          4 | 28.1 (24.7–31.7) | 8.3 (4.0–17.4)  |
| LTU | EUR        |          3 | 25.0 (21.7–28.6) | 8.0 (4.0–16.8)  |
| CAN | AMR        |          6 | 9.7 (8.2–11.3)   | 7.9 (4.4–14.0)  |

**Table 10.** The 15 most populous analysed countries: projected prevalence in 2027 (posterior median, 95% CrI, %).

| ISO | WHO region | Population 15+, 2027 (millions) | NVP points | ST 2027          | NVP 2027       |
| --- | ---------- | ------------------------------: | ---------: | ---------------- | -------------- |
| CHN | WPR        |                           1,210 |          2 | 22.9 (20.0–26.5) | 1.3 (0.6–3.9)  |
| IND | SEAR       |                           1,141 |          1 | 8.4 (7.0–10.4)   | 0.7 (0.1–2.9)  |
| USA | AMR        |                             292 |         12 | 10.5 (9.5–11.6)  | 7.4 (4.5–12.4) |
| IDN | WPR        |                             222 |          2 | 28.8 (24.1–33.6) | 2.7 (1.3–5.9)  |
| BRA | AMR        |                             174 |          2 | 9.8 (8.2–11.5)   | 2.2 (1.0–5.2)  |
| PAK | EMR        |                             170 |          0 | 11.5 (9.5–13.6)  | 1.4 (0.3–5.8)  |
| NGA | AFR        |                             150 |          0 | 2.6 (2.1–3.3)    | 0.9 (0.2–5.1)  |
| BGD | SEAR       |                             131 |          1 | 14.8 (12.3–17.8) | 1.0 (0.3–4.5)  |
| RUS | EUR        |                             120 |          3 | 22.0 (18.7–25.5) | 5.3 (2.9–10.0) |
| JPN | WPR        |                             109 |          1 | 15.7 (13.5–18.2) | 4.2 (1.7–12.3) |
| MEX | AMR        |                             103 |          3 | 16.1 (14.2–18.1) | 2.8 (1.5–5.3)  |
| PHL | WPR        |                              88 |          2 | 17.6 (15.4–20.0) | 3.2 (1.4–8.4)  |
| ETH | AFR        |                              88 |          0 | 2.7 (2.2–3.3)    | 0.3 (0.0–1.6)  |
| EGY | EMR        |                              85 |          0 | 23.9 (19.2–28.8) | 2.1 (0.5–9.4)  |
| VNM | WPR        |                              80 |          1 | 19.4 (16.1–22.9) | 1.2 (0.3–5.1)  |

*Note.* In the panel, Indonesia is assigned to the WHO Western Pacific Region (WPR), following the WHO GHO country dimension at the time of download. Full results for all countries are in `tab/080-prevalence_2027.csv`.

**Plausibility.** No 2027 median exceeds the highest value observed in the data (NVP: 17.5% vs 18.4%; ST: 45.0% vs 51.2%). The flags raised were:

- *NVP median more than twice the latest observation* (13 countries). The latest observation is either a Eurobarometer reading, which is on a different scale (DEU, GRC, HUN, LUX, NLD, PRT, ROU), or dates from before 2019 (ARG, BHS, ISR, JPN, MKD); Indonesia is the remaining case.
- *NVP upper 95% bound above 25%* (AND, BRN, SRB). Andorra has no NVP data but high income and high smoking prevalence, which raise K. Brunei and Serbia have high observations.
- *ST 95% interval wider than 15 pp* (4 countries: BIH, MKD and SLB, all at 31–41%, and TTO, which has no data).
- *ST median more than 5 pp from the latest observation*: no country after harmonisation, compared with five before it.

### 4.4 Country trajectories

Figures 1–6 show the reconstructed ST and NVP trajectories of all 174 countries on a common linear prevalence axis, from each country's NVP start year to 2027. The 2027 values in these figures are the ones summarised in Tables 7–10. The two products share one y axis per panel, so they can be compared directly. Where smoking is far more common than vaping, the NVP curve therefore sits close to the bottom of the panel; log-scale versions of the same figures are available as `fig/120-st_nvp_trajectories_log_p1–p6.png`.

In every panel:

- lines are posterior medians, and shaded bands are 80% (darker) and 95% (lighter) credible intervals;
- squares are WHO modelled estimates (after harmonisation to the 2025 edition), filled circles are other surveys, and open circles are Eurobarometer readings as reported;
- the dashed vertical line marks the end of the data (2025);
- the NVP trajectory is on the scale of non-Eurobarometer surveys, so it runs above Eurobarometer points by design.

![Figure 1](fig/120-st_nvp_trajectories_p1.png)

**Figure 1.** ST (blue) and NVP (orange) prevalence, current use, population aged 15+, from the NVP start year to 2027; countries AFG–CHN (page 1 of 6).

![Figure 2](fig/120-st_nvp_trajectories_p2.png)

**Figure 2.** As Figure 1; countries CIV–GNB (page 2 of 6).

![Figure 3](fig/120-st_nvp_trajectories_p3.png)

**Figure 3.** As Figure 1; countries GRC–LCA (page 3 of 6).

![Figure 4](fig/120-st_nvp_trajectories_p4.png)

**Figure 4.** As Figure 1; countries LKA–NZL (page 4 of 6).

![Figure 5](fig/120-st_nvp_trajectories_p5.png)

**Figure 5.** As Figure 1; countries OMN–TCD (page 5 of 6).

![Figure 6](fig/120-st_nvp_trajectories_p6.png)

**Figure 6.** As Figure 1; countries TGO–ZWE (page 6 of 6).

The figures show three recurring patterns:

1. **Data-rich countries.** In countries with dense WHO series and several NVP surveys (for example AUS, CAN, GBR, CZE, USA), the trajectories closely follow the data and their intervals are narrow before 2025.
2. **Countries with few or no NVP data.** Without NVP data (for example AFG, AND, ARM, BDI), the NVP band widens steadily after the start year, reflecting reliance on the covariate model.
3. **Eurobarometer-only countries.** In countries with only Eurobarometer data (for example BGR in Figure 1), the NVP trajectory lies above the observed points by the estimated offset.

### 4.5 Numbers of users

**Table 11.** Users aged 15+ in the 174 analysed countries (posterior median, 95% CrI) and population-weighted prevalence.

| Year | NVP users, millions | NVP, % of 15+ | ST users, millions  | ST, % of 15+ |
| ---- | ------------------- | ------------: | ------------------- | -----------: |
| 2015 | 51 (42–62)          |          0.94 | 1,033 (1,006–1,062) |         19.2 |
| 2020 | 86 (74–104)         |          1.50 | 1,002 (975–1,031)   |         17.5 |
| 2024 | 129 (109–161)       |          2.15 | 976 (940–1,014)     |         16.2 |
| 2027 | 163 (133–222)       |          2.61 | 958 (914–1,004)     |         15.4 |

**Table 12.** Users aged 15+ in 2027 by WHO region (posterior median, 95% CrI).

| WHO region                  | Population 15+ (millions) | NVP users, millions     |  NVP, % | ST users, millions        |    ST, % |
| --------------------------- | ------------------------: | ----------------------- | ------: | ------------------------- | -------: |
| African (AFR)               |                       782 | 10.3 (5.6–20.7)         |     1.3 | 53.3 (50.1–56.8)          |      6.8 |
| Americas (AMR)              |                       848 | 38.1 (27.8–55.6)        |     4.5 | 99.3 (93.6–105.0)         |     11.7 |
| Eastern Mediterranean (EMR) |                       526 | 11.4 (6.0–24.7)         |     2.2 | 79.5 (73.1–86.6)          |     15.1 |
| European (EUR)              |                       777 | 45.4 (36.8–57.8)        |     5.8 | 164.2 (158.2–170.4)       |     21.1 |
| South-East Asia (SEAR)      |                     1,440 | 12.3 (4.9–39.5)         |     0.9 | 145.4 (128.6–168.0)       |     10.1 |
| Western Pacific (WPR)       |                     1,869 | 40.6 (27.4–75.2)        |     2.2 | 415.5 (376.6–460.2)       |     22.2 |
| **All analysed countries**  |                 **6,241** | **163.2 (132.7–222.0)** | **2.6** | **958.1 (914.2–1,003.7)** | **15.4** |

Regional medians need not add up to the global median. NVP totals for AFR, EMR and SEAR rest largely on countries without NVP data, so their intervals are wide.

**Table 13.** NVP users aged 15+ from the first NVP market entry (posterior median, 95% CrI).

| Year | Countries contributing | 174 countries, millions | % of 15+ | Coverage of world 15+ | World, millions     |
| ---- | ---------------------: | ----------------------- | -------: | --------------------: | ------------------- |
| 2004 |                      1 | 1.8 (0.1–7.8)           |     0.04 |                 98.3% | 1.8 (0.1–7.9)       |
| 2007 |                     21 | 10.5 (5.6–18.7)         |     0.22 |                 98.3% | 10.6 (5.7–19.0)     |
| 2010 |                     66 | 24.0 (16.7–35.0)        |     0.48 |                 98.2% | 24.5 (17.1–35.6)    |
| 2014 |                    174 | 45.3 (37.3–56.2)        |     0.85 |                 98.2% | 46.1 (37.9–57.2)    |
| 2020 |                    174 | 85.9 (73.9–103.8)       |     1.50 |                 98.1% | 87.6 (75.4–105.9)   |
| 2025 |                    174 | 140.9 (117.0–179.8)     |     2.31 |                 97.9% | 143.9 (119.5–183.7) |
| 2027 |                    174 | 163.2 (132.7–222.0)     |     2.61 |                 97.8% | 166.8 (135.7–226.9) |

![Figure 7](fig/130-nvp_users_global.png)

**Figure 7.** NVP users aged 15+ in the 174 analysed countries, 2004–2027. The line is the posterior median, with 80% and 95% credible bands. Each country contributes from its NVP start year. Values after 2025 (dashed line) are extrapolations.

![Figure 8](fig/140-nvp_users_world.png)

**Figure 8.** NVP users aged 15+ worldwide, 2004–2027. Totals of the 174 analysed countries (dotted line, as in Figure 7) are scaled by their share of the world population aged 15+ (WPP 2024; 97.8–98.3%). The line is the posterior median, with 80% and 95% credible bands.

The number of NVP users grew in three phases:

1. **2004–2006:** only China contributes.
2. **2007–2014:** the total rises quickly as countries enter the market.
3. **From 2014:** all 174 countries contribute, and growth is driven by rising prevalence within countries. The annual increase grows from about 5–6 million users in 2014–2016 to about 11–12 million a year from 2022 onwards.

Between 2025 and 2027 the projected increase is 22 million in the panel, and the 95% interval widens markedly because this period is extrapolated. The scale-up to the world adds at most 3.6 million users (≤2.2%) in any year.

### 4.6 Sensitivity analyses

**Table 14.** Sensitivity of 2027 projections. Δ is the difference between the variant and the main model in each country's posterior median.

| Product | Variant                                | Median \|Δ\| (pp) | 90th pct \|Δ\| (pp) | Max \|Δ\| (pp, country) | Countries with \|Δ\| > 1 pp | Users 2027, millions (95% CrI) | Change in total | Stable |
| ------- | -------------------------------------- | ----------------: | ------------------: | ----------------------- | --------------------------: | ------------------------------ | --------------: | ------ |
| ST      | main model                             |                 — |                   — | —                       |                           — | 958 (914–1,004)                |               — | —      |
| ST      | n_eff × 0.5                            |              0.06 |                0.31 | 1.0 (NLD)               |                           0 | 956 (908–1,008)                |           −0.2% | yes    |
| ST      | n_eff × 2                              |              0.06 |                0.28 | 0.8 (NLD)               |                           0 | 959 (913–1,003)                |           +0.1% | yes    |
| ST      | τ² = 0.0152 (original WHO editions)    |              0.11 |                0.35 | 1.5 (PSE)               |                           2 | 954 (902–1,012)                |           −0.4% | yes    |
| NVP     | main model                             |                 — |                   — | —                       |                           — | 163 (133–222)                  |               — | —      |
| NVP     | n_eff × 0.5                            |              0.12 |                0.25 | 0.9 (SRB)               |                           0 | 165 (132–220)                  |           +1.2% | yes    |
| NVP     | n_eff × 2                              |              0.09 |                0.23 | 1.8 (SRB)               |                           1 | 162 (129–216)                  |           −0.7% | yes    |
| NVP     | no legal status                        |              0.23 |                0.78 | 1.6 (TUR)               |                           9 | 170 (133–232)                  |           +4.2% | yes    |
| NVP     | no Eurobarometer offset, τ² = 0.174    |              0.20 |                1.48 | 6.8 (SRB)               |                          26 | 148 (120–199)                  |           −9.2% | yes    |
| NVP     | Gompertz curve                         |              0.07 |                0.23 | 3.1 (SRB)               |                           1 | 160 (129–211)                  |           −1.9% | yes    |
| NVP     | looser growth-rate and midpoint priors |              0.06 |                0.26 | 0.7 (SRB)               |                           0 | 158 (126–211)                  |           −3.0% | yes    |
| NVP     | persistent deviations (ρ = 0.95)       |              0.07 |                0.28 | 1.3 (BRN)               |                           2 | 170 (134–227)                  |           +3.9% | yes    |
| NVP     | 8 chains, different seed               |              0.04 |                0.14 | 0.7 (SRB)               |                           0 | 162 (131–220)                  |           −0.4% | yes    |

In every variant, the main-model median lay within the variant's 95% interval in all 174 countries. The median ratio of interval widths (variant to main model) was 0.89–1.07.

- **Sampling variance (n_eff).** Results are essentially unchanged, because sampling variance is small relative to τ² and to the WHO model variance. Further work on sample sizes is not needed.
- **Legal status.** The ban coefficient is stable across variants (−0.47 to −0.55). Without the legal-status covariate, the 2027 medians of the 48 countries with a ban rise by 0.42 pp on average (Türkiye 2.5% → 4.1%, Singapore 4.2% → 5.6%). Hold-out predictive density does not discriminate between the two models (difference 4.4, SE 4.5).
- **Eurobarometer reference scale.** This is the most influential assumption:
  - In the 11 countries with only Eurobarometer data, the 2027 medians fall by 2.1 pp on average (for example Latvia 8.3% → 4.8%, Lithuania 8.0% → 4.8%, Cyprus 7.9% → 4.8%).
  - The larger τ² also pulls extreme countries more strongly towards their predicted means (Serbia 17.5% → 10.7%).
  - The global total falls by 9.2%, just inside the 10% threshold.
  - Hold-out performance is worse than in the main model: 95% coverage 0.92 vs 0.95; mean absolute error 2.06 vs 1.75 pp.
- **Curve shape.** The Gompertz curve and looser shape priors change results little, apart from Serbia (Gompertz 14.4%). The country midpoints are not identified by the data: their posterior SD stays at about 0.08 even under the looser prior.
- **Persistent deviations.** These do not remove the under-prediction of recent rises (hold-out mean error −1.18 pp, as in the main model), and they raise the 2027 total by 3.9%. The conservative extrapolation therefore comes from the estimated saturation level, not from the decay of deviations.

### 4.7 Comparison with external estimates

**Smoking: comparison with WHO.**

**Table 15.** ST prevalence: our posterior medians compared with the WHO 2025-edition series, 165 countries. Difference = ours − WHO.

| Year | WHO value                 | Median difference (pp) | Median \|difference\| (pp) | 90th pct \|difference\| (pp) | Max \|difference\| (pp) | Countries with \|difference\| > 2 pp | WHO value within our 95% CrI | Our median within WHO 95% interval | Median width of 95% interval, ours / WHO (pp) |
| ---- | ------------------------- | ---------------------: | -------------------------: | ---------------------------: | ----------------------: | -----------------------------------: | ---------------------------: | ---------------------------------: | --------------------------------------------- |
| 2015 | estimate                  |                  +0.04 |                       0.18 |                         0.87 |                     4.0 |                                    4 |                        98.2% |                              99.4% | 3.8 / 7.6                                     |
| 2020 | estimate                  |                  −0.01 |                       0.31 |                         1.26 |                     3.3 |                                    8 |                        96.4% |                               100% | 3.9 / 7.7                                     |
| 2022 | estimate                  |                  −0.08 |                       0.40 |                         1.36 |                     3.4 |                                   11 |                        96.4% |                               100% | 4.4 / 7.7                                     |
| 2024 | estimate                  |                  −0.06 |                       0.47 |                         1.69 |                     4.1 |                                   13 |                        95.8% |                               100% | 4.8 / 8.0                                     |
| 2025 | projection                |                  −0.05 |                       0.52 |                         1.85 |                     4.3 |                                   15 |                        95.8% |                              99.4% | 5.0 / 7.9                                     |
| 2027 | projection (interpolated) |                  −0.12 |                       0.56 |                         2.14 |                     4.7 |                                   20 |                        96.4% |                              98.8% | 5.6 / 8.3                                     |

**Table 16.** People who smoke, aged 15+, in the 165 countries with a WHO series (millions).

| Year | This analysis, median (95% CrI) | WHO value × population | Difference |
| ---- | ------------------------------- | ---------------------: | ---------: |
| 2015 | 1,020 (994–1,049)               |                  1,026 |      −0.5% |
| 2020 | 990 (963–1,020)                 |                  1,002 |      −1.2% |
| 2022 | 976 (945–1,009)                 |                    991 |      −1.5% |
| 2024 | 964 (929–1,002)                 |                    982 |      −1.8% |
| 2025 | 958 (921–999)                   |                    976 |      −1.8% |
| 2027 | 946 (904–992)                   |                    967 |      −2.1% |

For context, the WHO 2025 report gives 992 million people aged 15+ who smoked worldwide in 2024. Our figure for the 174 analysed countries, which hold 97.9% of the world population aged 15+, is 976 million (940–1,014).

Country trajectories stay close to WHO in the years with WHO estimates. Differences grow slightly in the projected years. Our model projects a decline between 2024 and 2027 in 159 of 165 countries, WHO in 147. The median change is −0.70 pp (ours) against −0.63 pp (WHO), and the country rankings of change agree closely (Spearman ρ = 0.91). The 15 largest differences in 2027 (`tab/150-st_vs_who_largest.csv`) fall into two groups:

- **Survey observations that diverge from WHO** (7 countries). Most are single Eurobarometer readings 5–10 pp from the WHO value: Austria (ours +4.7 pp above WHO), Greece (+4.1) and Poland (+2.6) above, the Netherlands (−2.4) below. The others are a STEPS survey in Nauru (+4.4), a national survey in Peru (−2.7) and a long national series below WHO in Czechia (−3.6).
- **Different shapes of extrapolation** (8 countries without diverging surveys: Lebanon, Congo, Montenegro, Finland, Timor-Leste, Kiribati, Bahamas, Solomon Islands). Here the difference comes from our country-specific linear logit trend against the WHO projection. In Lebanon, for example, WHO projects a rise to 48.9% in 2027, whereas our trajectory continues the long-term decline to 45.0% (95% CrI 38.5–52.3).

**Vaping: comparison with earlier estimates.**

**Table 17.** World NVP users: this analysis compared with published estimates (millions).

| Year | Published estimate                                    | This analysis, 15+, median (80% CrI; 95% CrI) | This analysis, rescaled to 17+ | Difference (15+ / 17+ basis) |
| ---- | ----------------------------------------------------- | --------------------------------------------- | -----------------------------: | ---------------------------- |
| 2018 | GNV25: 58 (17+)                                       | 71 (65–80; 62–85)                             |                             68 | +23% / +18%                  |
| 2020 | GNV25: 68 (17+)                                       | 88 (79–98; 75–106)                            |                             84 | +29% / +23%                  |
| 2021 | GNV25: 82 (17+)                                       | 97 (88–108; 84–116)                           |                             93 | +19% / +13%                  |
| 2023 | GNV25: 114 (17+)                                      | 120 (107–136; 102–146)                        |                            114 | +5% / +0.3%                  |
| 2025 | GNV25: 129 (17+)                                      | 144 (125–167; 120–184)                        |                            138 | +12% / +7%                   |
| 2024 | WHO 2025 report: at least 86 (15+; surveys 2014–2024) | 132 (117–152; 111–164)                        |                              — | +54%                         |

The 2023 and 2025 GNV25 estimates lie within our 80% credible intervals; the 2025 value of 129 million lies close to the lower bound of 125 million. The 2018–2021 estimates lie below our 95% intervals.

### 4.8 Change between 2015 and 2027: population growth and prevalence

**Table 18.** Change in the number of users aged 15+ in the 174 analysed countries, 2015–2027, split into population and prevalence effects (posterior median, 95% CrI). The population aged 15+ grows from 5,384 to 6,241 million (+15.9%).

|                                         | Tobacco smoking (ST) | Nicotine vaping (NVP) |
| --------------------------------------- | -------------------- | --------------------- |
| Users 2015, millions                    | 1,033 (1,006–1,062)  | 51 (42–62)            |
| Users 2027, millions                    | 958 (914–1,004)      | 163 (133–222)         |
| Net change, millions                    | −75 (−121 to −27)    | +112 (80–170)         |
| of which population effect              | +164 (160–169)       | +8 (7–10)             |
| of which prevalence effect              | −239 (−288 to −189)  | +104 (72–162)         |
| Population-weighted prevalence 2015     | 19.2% (18.7–19.7)    | 0.94% (0.79–1.15)     |
| Population-weighted prevalence 2027     | 15.4% (14.6–16.1)    | 2.61% (2.13–3.56)     |
| Change in prevalence, percentage points | −3.8 (−4.6 to −3.0)  | +1.7 (1.1–2.6)        |

Population growth alone would have added about 164 million people who smoke between 2015 and 2027. The fall in smoking prevalence more than offsets this, so the net change is −75 million. For NVP, almost all of the increase comes from higher prevalence; population growth contributes only 8 million. In prevalence terms, the decline in smoking (3.8 points) is more than twice the rise in vaping (1.7 points).

---

## 5. Discussion

This analysis reconstructs coherent annual trajectories of tobacco smoking and nicotine vaping for 174 countries, which hold about 98% of the world's population, from the year NVP entered each market to 2027. The numbers of users carry uncertainty intervals that propagate measurement, between-source and model uncertainty, and the correlation between countries.

The central result is the contrast between the two products. Between 2015 and 2027, the projected number of people who smoke falls by about 75 million (from 1,033 to 958 million), while the number of NVP users roughly triples, from 51 to 163 million. In 2027 ST remains about six times more common than NVP. Population-weighted NVP prevalence is projected at 2.6%, compared with 15.4% for ST.

**Interpreting the co-occurring trends.** The rise of vaping and the decline of smoking are consistent with the substitution hypothesis, and in several countries they are a strong indication that it holds. Examples include New Zealand, the United Kingdom, Iceland and Czechia, where NVP prevalence rises steeply while smoking falls (Figures 1–6). They do not, however, constitute evidence of substitution, for four reasons:

1. *The two models are independent.* No parameter links smoking to vaping, so their co-occurrence in our outputs is a juxtaposition of two separately estimated trends, not an estimated association.
2. *The smoking model is effectively linear.* On the logit scale, ST trajectories follow a straight line (AR(1) innovation SD ≈ 0.005). Most of their information comes from the WHO series, whose decline began before NVP appeared in most countries. Even if smoking declined faster after NVP entered a market, the model as specified could not show it.
3. *Common causes and the ecological fallacy.* Higher-income countries have both higher NVP saturation (Table 5) and, typically, stronger tobacco control, higher cigarette taxes and steeper declines in smoking. An association between the two trends across countries would therefore reflect, at least in part, these shared factors rather than individual switching. Even a robust country-level association would not show that the people who started vaping are the people who stopped smoking.
4. *Counts are not the right comparison.* Comparing a fall of 75 million in the number of people who smoke with a rise of 112 million in NVP users (Table 18) invites the reading that the total number of nicotine users has increased. That reading does not follow from these data. First, the population aged 15+ grows by 16% between 2015 and 2027; at constant prevalence it alone would have added 164 million people who smoke. Measured by prevalence, which removes population growth, smoking falls by 3.8 percentage points and vaping rises by 1.7. Second, ST and NVP users cannot be added together. NVP users include people who also smoke (dual users), people who have quit smoking and people who never smoked, and their proportions are unknown and vary between countries. The total number of people using any nicotine product, which would also include heated tobacco, snus and nicotine pouches, cannot be derived from this analysis. It is neither shown to rise nor shown to fall.

The contribution of this analysis to the substitution debate is therefore descriptive. It provides consistent, uncertainty-quantified annual series for both products in 174 countries. These series can support formal tests in future work, for example of whether smoking declined faster after NVP entry, using survey-based series and comparison countries, or, preferably, individual-level data on switching and dual use.

The growth of NVP use is concentrated geographically. The European Region and the Americas, with 26% of the analysed population aged 15+, account for half of projected NVP users in 2027 (84 of 163 million). In several high-income countries with sustained NVP markets, NVP prevalence approaches or exceeds smoking prevalence by 2027: New Zealand (12.6% vs 7.8%), the United Kingdom (11.3% vs 11.2%), Iceland and Brunei. The Western Pacific Region holds 43% of people who smoke but has comparatively low NVP prevalence, which reflects China (1.3%).

**Determinants of saturation.** Saturation levels rise with national income and with baseline smoking prevalence. This is consistent with NVP diffusing faster in markets with greater purchasing power and a larger pool of people who smoke. Sale bans are associated with markedly lower saturation (odds ratio about 0.59). Bans do not, however, eliminate use: several countries with bans have substantial observed prevalence (for example Brunei, and Australia under its prescription model). Legal status is a snapshot rather than a time series, and bans are more common in lower-income countries. The ban coefficient should therefore be read as an association adjusted for income and baseline smoking, not as a causal effect of prohibition.

**Methodological choices.** Three choices had a material influence on the results:

1. **WHO harmonisation.** Harmonising all WHO estimates to the 2025 edition prevented the model from averaging revised and superseded levels. Before harmonisation, the ST projection for Lebanon was 12 pp below the latest WHO estimate; after it, no country deviates by more than 5 pp.
2. **Separate systematic and random disagreement.** Estimating the Eurobarometer offset separately from random between-source variance halved τ² for NVP and made the NVP data from the EU and from the rest of the world consistent. The price is that the level of NVP in the 11 Eurobarometer-only countries depends on the choice of reference scale. We regard the national surveys as the more appropriate common reference, but this choice is a convention, not an empirical correction.
3. **Demographic priors on minimum-age effects.** Bounding the minimum-age effects by population arithmetic prevented the age term from absorbing between-country differences. Without it, the trajectories of the United States, the United Kingdom and Canada fell about 30% below all their observations.

**Relation to the WHO smoking estimates.** Our ST trajectories are not an independent check of the WHO estimates. After harmonisation, 1,098 of the 1,293 observations in the ST model are WHO 2025-edition values, and only 60 countries contribute survey observations of their own (57 of the 165 with a WHO series). As expected, the trajectories stay close to WHO (Table 15). In 2015–2024 the median absolute difference is 0.2–0.5 pp, and the WHO value lies within our 95% interval in 96–98% of countries. The global number of people who smoke is 0.5–2.1% below the WHO-based figure, always within our 95% interval (Table 16). Departures arise in two situations:

- where independent surveys in the panel diverge from WHO, the model moves part of the way towards them;
- in the projected years, our linear logit trend and the WHO projection can differ in shape. WHO projects an increase between 2024 and 2027 in 18 of 165 countries; our model does so in 6.

It has been suggested that WHO estimates build on earlier years and may carry forward and amplify errors. Our data show that the issue needs precise framing. Each WHO edition re-estimates a country's whole series from the surveys available at the time; it does not append new years to a fixed earlier series. The instability shows up instead as revisions between editions. These are usually small (median 0.7–0.9 pp) but exceed 5 pp in eight countries (for example Lebanon 2022: 34.0% in the 2024 edition, 45.7% in the 2025 edition). We addressed the consequence that matters most for trend reconstruction, the mixing of editions, by using a single edition throughout (Section 3.4).

What our model cannot correct is an error common to all WHO years of a country, for example a series anchored on an unrepresentative survey. Outside the 57 countries with independent surveys, the WHO series is the only information on smoking. There our estimates inherit the WHO level, and their intervals are narrower than WHO's (median width 5.6 vs 8.3 pp in 2027), probably because annual WHO values are treated as separate observations (Limitation 2). Where independent surveys exist, they diverge from WHO in both directions, and the model does not reveal a systematic bias in the WHO series. A genuinely independent assessment of WHO's smoking estimates would require the national survey microdata on which those estimates are based. It is outside the scope of this analysis.

**Relation to earlier estimates of NVP users.** For 2025, our estimate of 144 million NVP users worldwide (95% CrI 120–184) is 12% higher than the earlier GSTHR estimate of 129 million (GNV25). The earlier value lies within our 80% credible interval (125–167 million), close to its lower bound. For 2023 the two estimates practically coincide (120 vs 114 million). The differences are larger for 2018–2021 (+19% to +29%), and there the earlier estimates lie below our intervals. Four methodological differences account for most of the gap:

1. *Age base.* This analysis covers people aged 15+ and GNV25 adults aged 17+. On the 17+ base, the difference in 2025 falls from 12% to 7%.
2. *Eurobarometer scale.* This analysis raises Eurobarometer readings to the level of other surveys. Without that adjustment, the 2027 total would be 9.2% lower (Table 14).
3. *Imputation for countries without surveys.* GNV25 assigned these countries group means by income group, UN subregion and legal status. Here they follow a covariate-predicted diffusion curve from their own start year.
4. *Time dimension.* GNV25 projected each country from its survey year to 2025 using NVP market-size growth ratios. This analysis fits a full trajectory through all observations. The earlier years therefore rely on the shape of the diffusion curve, which in the data-sparse period before 2015 may place uptake somewhat earlier than the market-based approach (Limitation 5).

The WHO 2025 report's figure of "at least 86 million" e-cigarette users is not directly comparable with either estimate. It summarises surveys conducted between 2014 and 2024, so it does not refer to a single year, and WHO presents it as a lower bound. Its magnitude is close to our estimate for 2020 (88 million) and well below our 2024 estimate (132 million). The difference is consistent with the rapid growth of NVP use in recent years, which a summary of surveys spread over a decade does not capture. All three approaches agree on the main conclusion: NVP use reached the order of 100 million or more adults by the early 2020s and continues to grow.

**What the Bayesian model adds over group-mean imputation.** The two approaches reach similar totals for recent years; the new one differs in how it reaches them and in what it can say about uncertainty. GNV25 used deterministic stratified imputation: a country without a survey received the mean prevalence of the countries in its cell (income group × UN subregion × sales regulation), with stepwise fallback to coarser cells. The observed or imputed baseline was then projected to 2025 with NVP market-size growth ratios. The hierarchical Bayesian model replaces each element of this procedure:

1. *Uncertainty.* GNV25 produced point estimates; a multiple-imputation check was run only as a robustness analysis. The Bayesian model gives a full posterior distribution for every country and year. Sums are taken draw by draw, so regional and global intervals keep the correlation between countries that arises from shared parameters. The intervals widen where data are sparse and narrow where they are dense (Table 8), which tells the reader which country estimates can be relied on.
2. *Partial pooling instead of cell means.* A cell mean gives the same value to every country in the cell, however few countries define it. In GNV25, 92 countries with surveys were spread over 180 possible cells, so most occupied cells rested on one or a few countries. The article also notes that the order of the fallback steps affects the results. In the hierarchical model, each country's saturation level is a weighted compromise between its own data and the value predicted from its characteristics. The weight on the country's own data grows with the amount and precision of those data. Countries without data receive the prediction, together with its uncertainty.
3. *Continuous covariates.* Instead of four income groups and fifteen subregions, the model uses log national income and baseline smoking prevalence as continuous predictors, region as a random effect and legal status as an adjustment. Their effects are estimated from the data with explicit uncertainty (Table 5).
4. *All observations and a coherent time series.* GNV25 projected one baseline observation per country forward, and the published series 2018–2025 joins estimates produced at different times and by different procedures. The Bayesian model fits a trajectory through every observation of a country. It yields a single, internally consistent annual series from the start year to 2027, so trends over time can be read directly.
5. *An explicit measurement model.* GNV25 treated every survey value as exact and equivalent. Here each observation carries a variance that reflects its source. The model also includes the estimated disagreement between sources, the systematic Eurobarometer offset and the effect of the survey's minimum age.
6. *No dependence on commercial market data.* The growth ratios in GNV25 depended on market-size estimates, which were imputed from regional aggregates where missing. The Bayesian model derives temporal dynamics from repeated surveys and a diffusion curve; trade data were used only in sensitivity analyses.
7. *Testable predictions.* Because the model makes probabilistic predictions, its performance can be checked on held-out data (95% coverage 0.95; Table 6), and its sensitivity to assumptions can be quantified (Table 14). Neither check was possible for the deterministic procedure.

These advantages have costs. The model needs more assumptions, chiefly the shape of the diffusion curve and the prior distributions. It is computationally heavier, and in data-sparse early years its trajectory reflects the assumed curve more than measurement (Limitation 5). Seen this way, the GNV25 estimate of 129 million for 2025, which lies within our 80% interval, is a plausible value, but it sits towards the lower end of the range consistent with the data and the model. The Bayesian estimate does not show the earlier figure to be wrong. It shows how much uncertainty a single point estimate concealed, and that the most likely value is somewhat higher.

**Plausibility of extrapolation.** In hold-out validation, the NVP model reached nominal 95% coverage, but its mean error was −1.2 pp; recent rapid increases (Czechia, Estonia, New Zealand) were systematically under-predicted. The extrapolation to 2027 is therefore more likely to be conservative than inflated. Variants that allow more persistent deviations or more flexible curve shapes do not remove this bias. It arises from shrinkage of the saturation level, which is the very mechanism that keeps projections for data-poor countries within plausible bounds. We judged this trade-off acceptable: no 2027 median exceeds the highest value ever observed, and all eleven sensitivity variants met the pre-specified stability criteria.

---

## 6. Limitations

1. **Comparability of indicators.** Definitions of current use vary between surveys (daily vs occasional use, recall periods, question wording, interview mode). They are treated as one quantity, and their differences are absorbed into τ² and, for Eurobarometer, into δ. Residual systematic differences between other survey families (for example online panels vs household interviews) are not modelled.
2. **Non-independence of WHO estimates.** WHO ST estimates are themselves model outputs. Successive years from a single edition are smoothed by the WHO model and are not independent observations. Treating them as such probably makes the ST credible intervals too narrow, and it makes the hold-out validation of ST against WHO values optimistic. The ST trajectories therefore largely reproduce the 2025 WHO series, extended by a country-specific linear logit trend. Their 95% intervals are narrower than WHO's own (median 5.6 vs 8.3 pp in 2027). Outside the 57 countries with independent surveys, the ST results cannot serve as an external check of the WHO estimates (Section 4.7).
3. **Linearity of ST trends.** The estimated AR(1) deviations for ST are negligible (s_η ≈ 0.005), so the model does not reproduce curvature in the WHO series (for example the upturns in Guatemala and Kuwait). The effect over a three-year horizon from the last WHO estimate is small.
4. **Sparse NVP data.** 85 countries (with most of the population of AFR, EMR and SEAR) have no NVP observation, and 36 have only one. Their trajectories are determined mainly by the covariate model for saturation and by the common curve shape. Regional totals for these regions have wide intervals (for example SEAR 2027: 12 million, 95% CrI 5–40 million), and point estimates for individual countries should be interpreted with caution. A minimum-data threshold for country-level reporting has not yet been set.
5. **Early years of NVP diffusion.** Before about 2013–2015 there are almost no NVP observations. The early part of each trajectory, and the global series for 2004–2013, reflect the assumed logistic shape, the start years and the covariates more than direct measurement. The start years themselves are estimates: NVP entered most markets informally, without a dated legal or commercial milestone, so the start years were reconstructed from dispersed, partly informal sources. An error of a year or two in a start year shifts the early part of that country's curve, but has little effect on recent years, which are anchored by observations or, for countries without data, by the predicted saturation level.
6. **Under-prediction of rapid growth.** As shown in hold-out validation, the model under-predicts abrupt increases in NVP use. Countries currently experiencing such increases (for example Czechia, Estonia, New Zealand) may reach higher prevalence in 2027 than projected. Serbia, with the highest observation in the data (18.4%) and only three points, is the least stable country in every variant (2027 median 10.7–18.3%).
7. **Eurobarometer reference scale.** In the 11 EU countries with only Eurobarometer data, the NVP level depends on the assumed offset (on average 2.1 pp lower in 2027 without it). Which instrument is closer to the true prevalence cannot be determined from these data.
8. **Legal status as a fixed attribute.** Sales regulations are treated as constant over the whole period, although several bans were introduced after NVP entered the market (for example India 2019, Mexico 2020–2022), and sources on legal status are often incomplete or contradictory. Time-varying policy effects, enforcement and illicit markets are not modelled.
9. **Omitted product substitutes and prices.** Heated tobacco products (for example in Japan), snus (Sweden, Norway) and tobacco prices are not included as covariates. Their omission may bias the NVP saturation level in the affected countries.
10. **Population denominators and covariate imputations.**
    - WPP 2024 differs from census-based national figures by more than 5% in seven countries.
    - Several covariates were imputed (GNI for Taiwan, Eritrea and DPR Korea; baseline ST for nine countries). For eight of these, baseline ST was taken from the earliest panel record, usually from 2018, and is probably underestimated given declining smoking trends.
    - The world totals assume that NVP prevalence in the roughly 2% of the world population outside the panel equals the panel average.
11. **Outcome scope.** The analysis covers current use among people aged 15+ and does not distinguish frequency of use, dual use of ST and NVP, or sex and age subgroups. The ST and NVP models are fitted independently, so the correlation between the two products within a country is not modelled, and the totals for the two products should not be combined into a single uncertainty statement.
12. **No joint model of smoking and vaping.** The two products are modelled independently, and the data contain no information on how they overlap. The analysis therefore cannot:
    - estimate dual use, switching or the number of people using any nicotine product;
    - attribute any part of the decline in smoking to vaping;
    - detect a change in the smoking trend after NVP entry, because the ST model is linear on the logit scale.

    Other non-combustible nicotine products (heated tobacco, snus, nicotine pouches) are not covered. Statements about substitution or about the overall size of the nicotine-using population require joint or individual-level data.
13. **Convergence margin.** A small number of NVP trajectory cells have R-hat values of 1.01–1.02, slightly above the conventional 1.01 threshold. A refit with eight chains and a different seed showed that the effect on the reported results is negligible (median 0.04 pp; global total −0.4%).
