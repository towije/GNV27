# Reconstruction of national trends in tobacco smoking and nicotine vaping prevalence, from the introduction of nicotine vaping products to 2027

*Methods and results report. Analysis dated 2 to 3 December 2026; NVP results updated 18 December 2026 (China 2024 survey added, validation in countries with few data); all results recomputed 19 December 2026 after a second round of review (WHO series as the main smoking source, Eurobarometer offset estimated jointly, India 2017 value corrected, new sensitivity analyses, benchmark against the GNV25 method, Fréchet bounds).*

Tomasz Jerzyński

---

## Abstract

**Objective.** To reconstruct annual country-level trajectories of the prevalence of current tobacco smoking (ST) and current use of nicotine vaping products (NVP) among people aged 15 years and older. Trajectories run from the year NVP appeared in each country to 2027, with interpolation between and extrapolation beyond sparse, heterogeneous survey observations, and they remain plausible in the extrapolated years.

**Data.** A multi-source panel of 1,117 prevalence records (831 ST, 286 NVP) for 174 countries, compiled and made available by the Global State of Tobacco Harm Reduction project (GSTHR). The panel combines modelled estimates from four editions of the WHO global report on trends in prevalence of tobacco use (2019, 2021, 2024, 2025), Eurobarometer, GATS, STEPS and national surveys. We added NVP start years, the legal status of NVP sales (GSTHR), NVP trade data extracted from UN Comtrade with the NIPROX tool, World Bank WDI and IMF covariates, WHO Global Health Observatory series and UN World Population Prospects 2024 population estimates.

**Methods.** ST trajectories are taken from the WHO 2025-edition series (165 countries), with uncertainty from the published WHO intervals. For the 9 countries without a WHO series, and as a sensitivity analysis for all countries, we fitted a Bayesian hierarchical model with linear logit trends and stationary AR(1) deviations. For NVP, we fitted a Bayesian hierarchical model in Stan: a logistic diffusion curve from the national start year, with a saturation level that depends on income, baseline smoking prevalence, legal status, region and country, plus stationary AR(1) deviations. Each observation's variance has three parts: sampling variance, an empirically estimated between-source variance and, for Eurobarometer readings, a systematic offset estimated jointly with the trajectories. We validated the NVP model on held-out final observations, by country-blocked cross-validation and by thinning to a single observation, and compared it on the same held-out data with the group-mean imputation method of the earlier GSTHR estimate (GNV25). We ran 27 sensitivity analyses (22 NVP, 5 ST) and a prior predictive simulation.

**Results.** In 2027 the median national prevalence is projected at 15.5% for ST (interquartile range across countries 8.6–22.7%) and 2.4% for NVP (1.2–4.2%). In the 174 countries, the number of NVP users aged 15+ is projected to rise from 50 million (95% credible interval 41–61) in 2015 to 135 million (112–167) in 2025 and 157 million (125–202) in 2027. Scaled to the whole world, the 2027 figure is 160 million (128–206). Over the same period the number of people who smoke falls from 1,040 million (989–1,102) in 2015 to 981 million (913–1,069) in 2027. The population aged 15+ grows by 16% over this period, so the two counts are better compared through prevalence. Population-weighted smoking prevalence falls by 3.6 percentage points (19.3% to 15.7%), while NVP prevalence rises by 1.6 points (0.9% to 2.5%). The 2025 world NVP total is 7% higher than the earlier GSTHR estimate of 129 million adults aged 17+ (2% on the 17+ basis), which lies within our 80% interval. In country-blocked cross-validation the model's mean absolute error was 1.65 percentage points, against 2.51 for the GNV25 imputation method and 1.98 for a regional median. The Eurobarometer offset was the most influential assumption: without it, the 2027 total would be 11.4% lower, the only variant beyond the pre-specified 10% stability threshold. All other variants changed the total by −6.3% to +2.7%. When all NVP data of a country were withheld, 96% of its observations fell within the 95% predictive interval, but only 84% outside high-income countries. The global total depends most on China's three surveys, all from the China Adult Tobacco Survey: without them, the 2027 total would be 51% higher. Countries without NVP data contribute 16% of the 2027 total; shifting their prevalence by −0.5 to +0.5 on the logit scale, to allow for data missing not at random, changes the total by −6% to +10%. The two products were modelled independently, so these trends describe co-occurrence and do not test whether vaping replaced smoking.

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

The primary input is a compiled dataset of prevalence records, `TS+NVP_prv-filled.csv`. The records come from many sources (WHO reports, international survey programmes, national surveys and published studies); they were collected, compiled and made available by the Global State of Tobacco Harm Reduction project (GSTHR, gsthr.org). Each record holds a product indicator (`nds`: 1 = ST, 2 = NVP), an ISO 3166 country code, the survey year, prevalence in percent, the minimum age of the surveyed population (`age_min`), and free-text `references` and `comments` that identify the source. The file contains 1,131 records for 182 units. One record was added in code (`030-analysis-panel.r`): CHN 2024 NVP, 0.4% current e-cigarette use at ages 15+ from the 2024 China Adult Tobacco Survey (China CDC, 2025; n = 199,684), the third wave of the same series as the panel's CHN 2015 and 2022 NVP records. The ST value from the same survey (23.2%) was already in the panel. Two values were corrected in code. India 2017 NVP was entered as 0.0% (rounded, from Table A2.4 of the WHO 2025 report); the GATS-2 India report (2016–2017) gives 0.02% current e-cigarette use, which replaces it. Canada 2023 NVP (Canadian Substance Use Survey) was entered as 9.8% in error; the survey value is 6.2%.

**Records with uncertain definitions.** Four NVP records were flagged `definition_uncertain` in code and kept in the main model: Japan 2017 (Tabuchi et al.; nicotine-containing liquids cannot legally be sold in Japan, so the reading probably includes e-cigarettes without nicotine, and the cohort covers ages 17–71), Iceland 2018 (daily use only, narrower than current use), Taiwan 2014 (past-year use, broader than current use) and Greece 2017 (Attica only, about 35% of the adult population). A sensitivity variant excludes them (Section 3.11).

**Preprocessing before this analysis.** The panel was built from an earlier version of the compiled data in three scripted steps:

- *Duplicates (`006-prv-dup-src.r`).* Where several records shared the same country, product and year, non-WHO sources were preferred; 132 same-year duplicates were removed and archived. The 2019 (third) edition of the WHO report had been entered as age-standardised estimates for 2018 labelled 2019. These were replaced by the crude estimates for both sexes from Table A1.2 of the same report and assigned to 2018, so that all WHO values are crude, like the survey data.
- *Minimum age (`010-prv-min-age.r`).* `age_min` was extracted from the reference and comment text with rule-based pattern matching (for example "aged 18+", "15–64 years"). The extraction recorded only the lower bound of the population described. Terms such as "adults" were not treated as an age.
- *Missing minimum ages (`015-prv-min-age-fill.r`).* Remaining gaps were filled from external sources, and each fill carries its provenance. The sources were: WHO report tables A1.2, A1.6 and A2.4; web-verified survey documentation; and series-level rules (for example Eurobarometer 15+). Each record-level rule must match exactly one record, so a change in the inputs stops the script instead of silently skipping the rule.

**Exclusions (`030-analysis-panel.r`).** Eight units (14 records) were excluded:

- the constituent countries of the United Kingdom (GB-ENG, GB-GBN, GB-NIR, GB-SCT, GB-WLS), because the UK is analysed as GBR;
- Hong Kong SAR (CN-HK), because it is not a sovereign state;
- the Cook Islands and Tonga, which have neither an NVP start year nor NVP data.

One record was excluded as a data error: Saint Lucia, ST, 2023, 0.2%. WHO estimates for that country are 13.6% (2022) and 13.8% (2024). The source files were not modified; every exclusion is applied in code and listed in `tab/030-excluded_units.csv` and `tab/030-excluded_data_errors.csv`.

**Analytical sample.** 174 countries; 831 ST records from 173 countries and 286 NVP records from 89 countries.

**Table 1.** Records in the analytical panel by source type.

| Source type                                           |      ST |     NVP |
| ----------------------------------------------------- | ------: | ------: |
| WHO modelled estimates                                |     605 |       0 |
| Eurobarometer                                         |      25 |      67 |
| Global Adult Tobacco Survey (GATS)                    |       4 |      18 |
| WHO STEPS                                             |       3 |      13 |
| Other identified survey (national or published study) |     192 |     183 |
| Secondary source without an identified survey         |       2 |       5 |
| **Total**                                             | **831** | **286** |

Source types were assigned from the reference and comment text (`tab/030-source_review.csv`):

- The WHO modelled estimates are 596 records from the four editions of the WHO trends report, plus 9 PHL records from World Bank WDI that reproduce WHO estimates.
- The 47 NVP records taken from the e-cigarette table of the 2025 WHO report are survey results, not modelled estimates. Each was assigned to its underlying survey (11 GATS, 8 STEPS, 1 Eurobarometer, 27 national).
- The single record that cites the International Tobacco Control (ITC) project, CHN 2015 NVP, was assigned to the China Adult Tobacco Survey, the nationally representative source.

**Data density.** For ST, the modal country has 4 records (92 countries); 11 countries have 2 or fewer. For NVP, 85 of the 174 countries have no record, 36 have one, 13 have two and 40 have three or more. The most frequent minimum age is 15 (ST 675/831; NVP 168/286); 68 NVP records refer to adults aged 18+. Two NVP records report a prevalence of 0.0% (IRN 2021, KHM 2021); the lowest non-zero value is India 2017 (0.02%). No NVP record precedes the country's NVP start year.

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
| Observed smoking prevalence                     | WHO 2025-edition series (main source); WHO estimates and survey results (smoking model)                  | main trajectories taken directly from WHO; the model fits all records  | —                                                                                                       |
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

- *Smoking.* For 165 countries the trajectory is the WHO 2025-edition series itself (Section 3.5). For the 9 countries without a WHO series (BRB, DOM, ERI, NAM, TTO, TWN, VCT, VEN, YEM), it comes from the smoking model; Trinidad and Tobago has no smoking data at all and receives the average trajectory of its region.
- *Vaping, countries with data (89).* Each trajectory follows the country's own observations and is guided by the common uptake curve in the years before the first and after the last observation.
- *Vaping, countries without data (85).* The trajectory is predicted. The uptake curve starts in the country's own start year. Its expected ceiling comes from the country's income, its smoking prevalence when vaping products arrived, the legal status of sales and its WHO region. The speed and timing of uptake take the typical values estimated across countries with data. These relationships are learnt mostly from the 53 countries with two or more vaping observations (Section 4.1). Trajectories of the 85 countries without data are reported only in the supplement (Section 4.4), but they enter all regional and global totals. Predictions for countries without data carry correspondingly wider uncertainty, which is propagated into all regional and global totals (Table 8).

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
- 59 same-year pairs with identical values, which are the same number published twice;
- 7 pairs of two WHO estimates, which are edition revisions rather than independent sources.

This left 297 pairs: 110 NVP pairs from 25 countries, and 187 ST pairs (170 WHO–survey pairs from 50 countries, 17 survey–survey pairs from 7 countries).

For each pair, the logit difference was modelled as d ~ N(β·Δt, v₁ + v₂ + 2τ²), where β is the mean annual change. τ² was estimated by profile maximum likelihood, with 95% intervals from a country-cluster bootstrap (2,000 replicates, seed 20261202).

**Table 3.** Between-source variance.

| Product | Pair class                                 | Pairs (countries) | τ² (95% CI)              | τ (logit) | τ in pp at typical prevalence |
| ------- | ------------------------------------------ | ----------------: | ------------------------ | --------: | ----------------------------: |
| NVP     | survey–survey                              |          110 (25) | 0.175 (0.080–0.29)       |      0.42 |                     2.0 at 5% |
| NVP     | survey–survey, net of Eurobarometer offset |          110 (25) | **0.093** (0.051–0.13)   |      0.30 |                             — |
| ST      | WHO–survey, original WHO editions          |          170 (50) | 0.015 (0.003–0.032)      |      0.12 |                    2.0 at 20% |
| ST      | WHO–survey, WHO side from the 2025 edition |          170 (50) | **0.0085** (0.001–0.019) |      0.09 |                    1.5 at 20% |
| ST      | survey–survey                              |            17 (7) | 0.004 (0–0.016)          |      0.07 |                    1.0 at 20% |

Values in bold enter the main models.

**Systematic Eurobarometer offset.** In 82 Eurobarometer–national survey pairs from 20 countries, the national survey was higher in 73% of pairs. Adding a constant Eurobarometer offset to the pair model gave δ = −0.48 logit (country-bootstrap SE 0.12; 95% CI −0.70 to −0.23), and τ² for NVP fell to 0.093. About half of the between-source disagreement in NVP is therefore systematic. For ST, no comparable offset was found (+0.04 in WHO–survey pairs).

In the main NVP model δ is not fixed at this value. The 14 countries with both Eurobarometer and other surveys also enter the model likelihood, so using the pair estimate as an informative prior would count the same information twice. The model therefore estimates δ jointly with the trajectories under a weak prior, N(0, 1); the pair estimate serves only to set τ² (net of the offset) and as an informative-prior variant (Section 3.11).

**Reference scale decision.** The NVP model uses non-Eurobarometer surveys as the reference scale, so Eurobarometer readings are adjusted upwards (odds × ≈1.8 at the estimated δ = −0.57). Eurobarometer covers only EU member states, while every other country is measured exclusively by other surveys. Using Eurobarometer as the reference would have shifted most of the world onto the scale of a single regional instrument. This is a harmonisation decision, not a correction towards the truth. Face-to-face Eurobarometer interviews may favour under-reporting, but some national surveys are online panels that may over-represent users. The decision matters most for the 11 countries whose NVP data come only from Eurobarometer: BGR, CYP, DEU, HUN, LTU, MLT, NLD, POL, ROU, SVK and SVN.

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

For the last-year hold-out validation (Section 3.8), τ² and the offset were re-estimated without the pairs that involve held-out country-years (93 of 110 NVP pairs remain): τ² = 0.137 gross and 0.076 net of the offset, δ = −0.43. The hold-out refits use these values, so the held-out observations do not inform the between-source variance.

### 3.5 Tobacco smoking trajectories

**Main series: WHO 2025 edition (`065-st-who-trajectories.r`).** In the smoking model described below, 85% of the observations are WHO 2025-edition values, its trajectories differ from the WHO series by a median of 0.6 pp (Section 4.7), and its intervals are narrower than WHO's because consecutive WHO values, which come from one smoothed model run, are treated as independent observations. Fitting a model to WHO's model output therefore adds little information and understates uncertainty. The main ST trajectories are instead the WHO series themselves, for the 165 countries that have one:

- values for 2000–2025 are taken from the GHO series; 2026–2027 are interpolated on the logit scale between the 2025 and 2030 projections;
- posterior-like draws are built from the published 95% intervals: in draw *k*, logit p(c,t) = logit WHO(c,t) + z(c,k) · SE(c,t), with SE from the interval width on the logit scale and one standard-normal z per country and draw. The deviation is therefore fully correlated over time within a country, which matches a smoothed series whose level, not its year-to-year noise, is uncertain, and independent between countries (seed 20261218);
- for the 9 countries without a WHO series, the trajectories and draws come from the smoothing model below.

Aggregation over countries uses these draws in the same way as for NVP (Section 3.9). The smoothing model is kept as a sensitivity analysis for all 174 countries (Sections 3.11 and 4.7).

**Smoothing model (`060-trend-model-st.r`).** For country *c* and year *t* (2000–2027), true prevalence aged 15+ is modelled as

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

with standardised continuous covariates and N(0, 0.5) priors on all β. The legal-status coefficients have deliberately weak priors. The other priors are μ_K ~ N(−2.5, 1) (K ≈ 8% at average covariates), region SD ~ half-N(0, 0.5) and country SD ~ half-N(0, 1). The country SD is common to all countries; a variant with separate SDs for high-income and other countries was assessed with a pre-specified rule (Section 4.2) and is reported as a sensitivity analysis. Shrinkage of K towards covariate- and region-predicted means is the main safeguard against implausible extrapolation. For the 85 countries without NVP data, the trajectory is determined entirely by this structure.

**Growth rate and midpoint.** Both are log-normal around common means: log r ~ N(μ_r, s_r), with μ_r ~ N(log 0.3, 0.5); log m ~ N(μ_m, s_m), with μ_m ~ N(log 12, 0.5). The between-country SDs are half-N(0, 0.3).

**Observation model.**

logit(prv_i) ~ N(logit p(c_i, s_i) + δ·EB_i + γ_age(i), √(v_i + τ²)),

with τ² = 0.093 and δ ~ N(0, 1). The weak prior lets the 14 countries with both kinds of survey determine δ within the model (Section 3.3). The earlier informative prior from the pair analysis, N(−0.48, 0.15), is a sensitivity variant.

**Minimum-age effects.** With weak N(0, 0.5) priors, the model attributed about +0.4 logit to surveys of adults aged 18+. These surveys come mainly from high-prevalence countries (USA, GBR, CAN), so the age term absorbed between-country differences and pulled their 15+ trajectories about 30% below all their observations. The age effect is, however, bounded by population arithmetic. People aged 15–17 make up about 5% of the population aged 15+, so even if they used NVP two to three times as often as adults, prevalence at 15+ would be at most 5–10% (relative) higher than at 18+. We therefore used demographically derived priors on the logit scale: 18+ vs 15+ N(−0.05, 0.05); 16–17 vs 15+ N(−0.02, 0.02); under 15 vs 15+ N(0, 0.05). In the ST model the age effects were already close to zero under weak priors (18+: −0.03; 90% interval −0.09 to 0.02), and the priors were left unchanged.

**Curve choice.** The rule was fixed before fitting: a Gompertz curve would replace the logistic curve only if its expected log predictive density on held-out observations were higher by more than two standard errors of the difference. The observed difference was −0.2 (SE 1.2) on 40 held-out observations, so the logistic curve was retained. The Gompertz model is reported as a sensitivity variant.

### 3.7 Estimation

Both models were written in Stan and run directly through CmdStan 2.38 from R (`lib/cmdstan_helpers.r`). Each fit used 4 chains, 1,000 warm-up iterations and seed 20261203:

- ST: 2,000 sampling iterations per chain thinned by 8, adapt_delta 0.95;
- NVP: 4,000 sampling iterations per chain thinned by 16, adapt_delta 0.95, maximum tree depth 12.

Each fit keeps 1,000 posterior draws, and all derived quantities are computed draw by draw. Intervals are central posterior credible intervals (95% and 80%) for prevalences and user counts, and 90% for model parameters.

**What the intervals cover.** The NVP credible intervals include sampling variance, the estimated between-source variance, uncertainty in the Eurobarometer offset, the AR(1) deviations and uncertainty in all model parameters, including the saturation level of countries without data. They are conditional on the model structure and on the inputs treated as fixed: the logistic curve shape, the NVP start years, legal status, the covariates, population denominators and the assumption that countries without data resemble countries with data given their covariates (conditional MAR). The sensitivity analyses (Section 4.6) and the delta adjustment (Table 14a) show how much these fixed choices move the results; that variation is not inside the intervals. The ST intervals of the main series are WHO's own and inherit its assumptions.

**Convergence.** The main NVP model had no divergent transitions and E-BFMI was above 1.7. All hyperparameters had R-hat ≤ 1.014. For substantive quantities (country parameters and trajectory cells, excluding about 5,000 standard-normal innovations), the maximum R-hat was 1.015 and the minimum bulk ESS 614 (smoothing ST model: 1.013 and 624). A refit of the NVP model with 8 chains and a different seed changed the country medians by a median of 0.04 pp and the global total by 1.0%. Across the 81 sensitivity and validation refits, R-hat for substantive quantities stayed at or below 1.02 and bulk ESS above 320; 16 refits had 1 or 2 divergent transitions out of 1,000 draws.

### 3.8 Hold-out validation

In countries with at least three observations, all observations from the last year with data were held out and the model was refitted. Coverage was computed for posterior predictive draws of the held-out observations, including v and τ².

This design tests short-term extrapolation in data-rich countries. It does not test the case that drives most country estimates: 85 of the 174 countries have no NVP observation and 36 have one. For the NVP model we therefore added three checks (`105-country-validation.r`). All refits use the main model and its sampler settings.

- *Country-blocked cross-validation.* The 89 countries with NVP data were split into 10 folds, stratified by number of observations and WHO region. In each refit, all NVP observations of one fold were withheld and predicted from the covariates, the start year and the shared parameters, as for a country without data.
- *Thinning to one observation.* With the same folds, each fold country with at least two observations kept one randomly chosen observation. Its observations from other years were predicted; other observations from the kept year were dropped. This mimics a country with a single survey. The countries were thinned one fold at a time because the countries with two or more observations are those that inform the saturation level.
- *Population perspective.*
  - Prediction errors were also expressed as numbers of users (error × population aged 15+) and as a population-weighted mean absolute error. Population-weighted coverage was not computed, because two or three countries would dominate it.
  - The main model was refitted without all observations of each of the four most populous countries with NVP data (China, India, the United States and Indonesia), and of Japan, whose single record has an uncertain definition, one at a time.
  - We checked whether the covariates of countries without data lie within the range of the countries that inform the saturation level.

Each design was compared with a benchmark that uses no model:

- for countries held out entirely, the median of the training observations in the same WHO region within ±2 years;
- for thinning, the value of the kept observation;
- for the last-year hold-out, the mean of the last training year.

**Benchmark against the GNV25 method (`175-gnv25-benchmark.r`).** On exactly the same training and held-out records, we also predicted with the imputation procedure of GNV25: the mean prevalence of training countries in the same cell of World Bank income group × UN subregion × legal status, with fallback to income × legal status, subregion × legal status, income × subregion and legal status alone. GNV25's second stage, projection with NVP market-size growth ratios, could not be reproduced because the market data are not available to us; it was set to a ratio of 1. For held-out years of countries that keep other records, the GNV25 method carries the country's own latest value forward, which equals the simple benchmark above. The comparison of the Bayesian model with the GNV25 imputation is therefore informative mainly in the country-blocked design.

In the last-year hold-out, τ² and δ come from pairs without the held-out country-years (Section 3.3). In the country-blocked and thinning designs, τ² was estimated from all data; with the weak prior, δ is estimated within each refit.

*Separate between-country SD of saturation.* Because the first run of these checks showed too narrow intervals outside high-income countries, we refitted all three designs with separate SDs of the country effects on logit K for high-income and other countries (World Bank income groups). Before the refits we fixed the rule: the separate SDs would replace the common SD only if the expected log predictive density was not worse by more than two standard errors in any of the three designs and the 95% coverage outside high-income countries in the country-blocked design reached at least 0.90.

### 3.9 Numbers of users and aggregation

For each posterior draw, the number of users in a country and year is prevalence × population aged 15+ (WPP 2024). Regional and global totals are summed within each draw before quantiles are taken, so the intervals keep the correlation between countries that arises from shared model parameters. Population-weighted prevalence is total users divided by total population aged 15+.

- *Analysed countries (`080`, `130-nvp-users-global.r`).* A country contributes NVP users from its start year onwards; before that year its NVP prevalence is zero by definition. The series begins in 2004 (China only until 2006). The 174 countries hold about 98% of the world's population.
- *World (`140-nvp-users-world.r`).* Panel totals were multiplied by the ratio of the world population aged 15+ to the panel population aged 15+, both from WPP 2024 (LocID 900). Panel coverage is 97.8–98.3%, so the factor is 1.017–1.022. Because the factor is fixed within a year, every quantile scales exactly. This assumes that NVP prevalence in non-analysed countries equals the panel's population-weighted prevalence in the same year.
- *Decomposition of change (`170-change-decomposition.r`).* The change in the number of users between 2015 and 2027 was split into two parts. The *population effect* is the change that would have occurred had population-weighted prevalence stayed at its 2015 level: prevalence₂₀₁₅ × population₂₀₂₇ − users₂₀₁₅. The *prevalence effect* is the remainder: users₂₀₂₇ − prevalence₂₀₁₅ × population₂₀₂₇. The split was computed draw by draw for each product separately. The constant-prevalence reference is an accounting device, not a causal scenario. Shifts in population between countries with different prevalence are counted in the prevalence effect.
- *Bounds on combined use (`180-frechet-bounds.r`).* ST and NVP users overlap (dual use) by an unknown amount, so their counts cannot be added. Without information on the overlap, the share of people who use at least one of the two products in country *c* lies between the Fréchet bounds max(S, V) and min(1, S + V), where S and V are the two prevalences. We computed both bounds country by country and draw by draw, aggregated them with population weights and compared the bounds in 2015, 2020, 2025 and 2027. The ST and NVP draws come from independent fits and were paired by index.
- *Country scenarios (`185-country-scenarios.r`).* For China, India and Japan, which hold 40% of the population aged 15+ and whose NVP data are sparse or uncertain, we replaced the country's trajectory in every draw by alternative values and recomputed the totals: China at the CATS 2024 level of 0.4% or held flat from 2024; India at the GATS-2 level of 0.02% or held flat from 2019, the year of its sales ban; Japan halved, held flat at its 2017 reading, or taken from the refit without the Japanese record.

### 3.10 Plausibility checks

The 2027 projections were screened with pre-set flags (`tab/080-plausibility_flags.csv`):

- an NVP median more than twice the latest observation;
- an NVP upper 95% bound above 25%;
- a 95% interval wider than 15 pp;
- for ST, a 2027 median more than 5 pp from the latest observation.

### 3.11 Sensitivity analyses

Twenty-seven variants were fitted (22 NVP, 5 ST), each changing a single assumption of the main model (`090`–`110`). Before fitting, a variant was declared *stable* if it met all three of the following criteria:

1. the 2027 global number of users (median) changes by less than 10%;
2. the median absolute change in country medians for 2027 is below 0.5 pp (NVP) or 1 pp (ST);
3. the main-model median lies within the variant's 95% interval in at least 95% of countries.

The 10% threshold is a convention for flagging influential assumptions, not a test. We therefore also report each variant's change in millions of users, for 2025 (the last year with data) as well as 2027.

The variants were:

- *ST (smoothing model, compared with its own main fit):* n_eff × 0.5 and × 2; τ² from the original WHO editions; WHO variance multiplied by the number of WHO records of the country, which treats a country's WHO values as worth one observation in total; only WHO values for years divisible by 5. The last two approximate the correlation between consecutive WHO estimates. The WHO 2025 series (the main ST source) is also compared with the smoothing model.
- *NVP, measurement:* n_eff × 0.5 and × 2; informative prior on δ from the pair analysis, N(−0.48, 0.15); no Eurobarometer offset, with τ² = 0.174; no offset with τ² = 0.093; offset with τ² = 0.174 (the last two separate the effect of the offset from that of τ²); exclusion of the four records with uncertain definitions (Section 2.1).
- *NVP, structure:* no legal-status covariate; Gompertz curve; looser priors on the SDs of growth rate and midpoint (SD 1); persistent deviations (ρ fixed at 0.95); separate SDs of the country effects on logit K for high-income and other countries; a rise-and-decline curve, in which the logistic curve is multiplied by a decline term exp(−λ · log(1 + e^(s − m − d))) that allows a sustained fall after a delay d past the midpoint, with log λ ~ N(log 0.05, 1) and d ~ half-N(0, 5).
- *NVP, priors and start years:* prior mean of μ_K shifted by ±1 logit; prior means of log r and log m shifted by ±0.5; NVP start year shifted by ±2 years in the 85 countries without NVP data.
- *Monte Carlo:* 8 chains with a different seed.
- *Prior predictive simulation:* the NVP model run without the likelihood, to show what the priors alone imply for prevalence and user totals.

**Missing-data mechanism.** The NVP model assumes that countries without NVP data are exchangeable with countries with data, given the covariates of the saturation level and the WHO region (conditional missing at random, MAR), as did GNV25. Data could instead be missing not at random (MNAR): countries may start monitoring vaping once it is common, which would make countries without data lower than predicted, or bans may discourage surveillance despite informal markets, which would make countries with a ban higher. A Bayesian model does not remove this assumption; it only states it explicitly. We assessed it with a delta adjustment (`115-missing-data-sensitivity.r`):

- a shift δ was added to the logit of NVP prevalence over the whole trajectory of each of the 85 countries without data, in every posterior draw, and the totals were recomputed. Because these countries contribute nothing to the likelihood, this is exactly the model with an offset δ for them, and no refit is needed;
- δ ranged from −1 to +1 (odds ratios 0.37–2.72);
- in a second scenario, countries without data with a ban were shifted by +δ and the other countries without data by −δ;
- we report the tipping points, the values of δ that change the 2027 median total by ±10% (the stability threshold above);
- as an empirical reference for plausible values of δ, we used the logit error (prediction minus observation) of the country-blocked cross-validation, averaged within countries, by number of NVP observations and income group.

### 3.12 Comparison with external estimates

**Smoking (`150-st-vs-who.r`).** Because the main ST trajectories are the WHO series, this comparison concerns the smoothing model (Section 3.5): its trajectories were compared with the WHO 2025-edition series (GHO) in the 165 countries that have one. The comparison covers 2015, 2020, 2022 and 2024, which are WHO estimates and model inputs, and 2025 and 2027, which are WHO projections and were not model inputs. WHO does not publish 2026–2029, so its 2027 value and bounds were interpolated on the logit scale between the 2025 and 2030 projections. The measures are:

- the difference between our posterior median and the WHO point value;
- whether the WHO value lies within our 95% interval, and whether our median lies within the WHO 95% interval;
- the change between 2024 and 2027 in both series;
- the number of people who smoke over the 165 countries: ours summed draw by draw, WHO as point value × population (WPP 2024).

**Vaping (`160-nvp-vs-previous-estimates.r`).** World NVP user totals (Section 3.9) were compared with two published estimates:

- the earlier GSTHR estimate (GNV25; Jerzyński, Mzhavanadze and Stimson, 2026), which covers adults aged 17+ in 198 countries and gives point estimates without intervals. It imputes missing countries from group means by income group, UN subregion and sales regulation, and projects to the reference year with inflation-adjusted NVP market-size growth ratios;
- the WHO 2025 report's estimate of at least 86 million e-cigarette users aged 15+, which summarises surveys conducted in 2014–2024.

To show the effect of the different age bases, our totals are also given for ages 17+, scaled by the world population ratio 17+/15+ (WPP 2024; 0.956–0.957). This scaling assumes that prevalence at ages 15–16 equals the 15+ average.

### 3.13 Software and reproducibility

All scripts are in R (packages `data.table` and `ggplot2`), numbered by execution order (`030`–`185`), and validate row counts, keys and missing values at each step. Source files are never modified; all exclusions and recodings are applied in code and logged in `tab/`. Random procedures use fixed seeds. Every number in this report is generated by these scripts and can be traced to a file in `tab/` or `data/derived/`.

---

## 4. Results

### 4.1 Model parameters

**Table 5.** Selected posterior parameters (mean, 90% credible interval).

| Parameter                                             | Estimate                           |
| ----------------------------------------------------- | ---------------------------------- |
| ST smoothing model: global mean slope (logit per decade) | −0.21 (−0.28 to −0.14)          |
| ST smoothing model: SD of country slopes              | 0.154 (0.133–0.176)                |
| ST smoothing model: AR(1) innovation SD               | 0.005 (0–0.011)                    |
| NVP: saturation K at average covariates, sale allowed | 4.5% (logit −3.05; −3.43 to −2.63) |
| NVP: log GNI, per SD                                  | +0.45 (0.24–0.66)                  |
| NVP: logit ST in start year, per SD                   | +0.32 (0.08–0.57)                  |
| NVP: sale banned vs allowed                           | −0.52 (−0.85 to −0.18)             |
| NVP: no specific law / no information vs allowed      | +0.18 (−0.37 to 0.75)              |
| NVP: SD of country effects on logit K                 | 0.67 (0.40–0.84)                   |
| NVP: SD of region effects on logit K                  | 0.17 (0.01–0.44)                   |
| NVP: midpoint m (years after start)                   | 13.7 (11.4–17.2)                   |
| NVP: Eurobarometer offset δ (weak prior N(0, 1))      | −0.57 (−0.74 to −0.41)             |
| NVP: AR(1) autocorrelation ρ                          | 0.73 (0.40–0.95)                   |
| NVP: AR(1) innovation SD                              | 0.14 (0.03–0.22)                   |
| NVP: minimum age 18+ vs 15+                           | −0.01 (−0.09 to 0.07)              |

ST trends in the smoothing model are effectively linear on the logit scale (s_η ≈ 0.005). Estimated within the model under a weak prior, the Eurobarometer offset (−0.57) is close to, and slightly larger than, the estimate from record pairs (−0.48), so the data in the model determine it on their own. The effect of a sales ban is clearly negative and its 90% interval excludes zero, even though its prior was weak. Median posterior saturation is 5.4% in the 83 countries where sale is allowed, 2.6% in the 48 countries with a ban and 2.6% in the 43 countries without a specific law or information (`tab/070-K_by_country.csv`). Most of the variation in K is between countries (SD 0.67) rather than between regions (0.17).

### 4.2 Hold-out validation

**Table 6.** Predictive performance on held-out final observations.

| Model                | Held-out obs. (countries) | 80% coverage | 95% coverage | Mean error (pp) | Mean absolute error (pp) |
| -------------------- | ------------------------: | -----------: | -----------: | --------------: | -----------------------: |
| ST smoothing model, WHO estimates |    158 (158) |         0.99 |         1.00 |           −0.15 |                     0.92 |
| ST smoothing model, surveys |            11 (11) |         0.64 |         0.82 |           −0.31 |                     2.38 |
| NVP, logistic (main) |                   40 (40) |         0.88 |         0.95 |           −1.15 |       1.66 (median 0.81) |
| NVP, Gompertz        |                   40 (40) |         0.85 |         0.95 |           −1.28 |       1.68 (median 0.78) |

The ST result for WHO estimates is optimistic: after harmonisation, the held-out 2024 WHO value and the training values come from the same WHO model run. The NVP model has nominal 95% coverage but under-predicts recent rapid increases, for example:

- Czechia 2024: observed 13.9%, predicted 9.4%;
- Estonia 2024: 13.5% vs 9.4%;
- New Zealand 2024: 14.0% vs 9.5%.

The largest misses were Serbia 2023 (18.4% against a prediction of 1.4% based on a single point four years earlier) and Latvia 2023 (Eurobarometer 8.0% vs 1.8%).

**Countries with no or one NVP observation.** Table 6a compares the three validation designs for NVP.

**Table 6a.** NVP model: predictive performance by validation design. Benchmarks: regional median (country-blocked), kept value (thinning), last training value (last year). MAE, mean absolute error.

| Design                                   | Held-out obs. (countries) | 80% coverage | 95% coverage | Mean error (pp) | MAE (pp) | Benchmark MAE (pp) | Model closer than benchmark | Median 95% width (pp) |
| ---------------------------------------- | ------------------------: | -----------: | -----------: | --------------: | -------: | -----------------: | --------------------------: | --------------------: |
| Last year held out                       |                   40 (40) |         0.88 |         0.95 |           −1.15 |     1.66 |               1.95 |                         58% |                   6.3 |
| Country-blocked (all observations held out) |               286 (89) |         0.87 |         0.96 |           −0.60 |     1.65 |               1.98 |                         61% |                  11.6 |
| Thinned to one observation               |                  197 (53) |         0.82 |         0.97 |           −0.60 |     1.36 |               1.88 |                         64% |                   7.4 |

Predictions for countries without their own data have close to nominal coverage overall and are more accurate than the regional median, but their intervals are wide. Calibration depends on how similar a country is to those with data:

- High-income countries: 95% coverage 0.98 (235 observations, 52 countries).
- Other countries: 95% coverage 0.84 and 80% coverage 0.71 (51 observations, 37 countries).
- Countries that in fact have only one observation: 95% coverage 0.89 (36 countries).

The largest misses outside the 95% intervals were under-predictions in Brunei (2016: 16.7% vs 0.5%; 2023: 11.0% vs 1.3%), Serbia (2023: 18.4% vs 2.9%) and Jordan (2020: 10.3% vs 1.0%). China was over-predicted: its observations of 0.5% (2015), 0.7% (2022) and 0.4% (2024) fell below the 95% intervals (predicted medians 3.1%, 5.6% and 5.9%). The other misses were observations at or near zero (Bosnia and Herzegovina, Uruguay, Portugal, Iran, Cambodia). With the corrected value of 0.02%, India's observation now lies within its interval.

*Separate between-country SD of saturation.* With separate SDs, the SD of the country effects on logit K was 0.52 (90% CrI 0.20–0.73) in high-income countries and 0.96 (0.65–1.29) in the others. The expected log predictive density was not worse in any design (difference +7.2, SE 7.0, last year; +7.8, SE 4.2, country-blocked; −1.3, SE 1.8, thinning). However, 95% coverage outside high-income countries in the country-blocked design rose only from 0.84 to 0.88, although the median width of these intervals grew from 7.2 to 10.0 pp. The pre-specified threshold of 0.90 was not met, so the main model keeps a common SD (`tab/105-ksd_comparison.csv`). Wider between-country uncertainty in saturation therefore does not explain the misses outside high-income countries. Most of them are values close to zero that the model over-predicts, or extreme values, whichever SD is used.

A single observation improves prediction compared with no data (MAE 1.36 vs 1.65 pp; median interval width 7.4 vs 11.6 pp). The error grows with distance from that observation: the MAE is 0.71 pp one to two years after it and 1.8–2.2 pp three or more years after it.

Expressed in numbers of users, 58% of the summed absolute error of the country-blocked design comes from China, 10% from the United Kingdom and 8% from the United States. The population-weighted MAE is 1.92 pp, higher than the unweighted 1.65 pp because of China.

**Comparison with the GNV25 imputation method.** Table 6c compares the model with the GNV25 procedure on the same held-out records (`tab/175-benchmark_summary.csv`).

**Table 6c.** NVP: mean absolute error (pp) of the Bayesian model and of the GNV25 imputation method on identical held-out records.

| Design | Held-out obs. (countries) | Bayesian model | GNV25 method (stage 1) | Simple benchmark | Model closer than GNV25 method |
| ------ | ------------------------: | -------------: | ---------------------: | ---------------: | -----------------------------: |
| Country-blocked | 286 (89) | 1.65 (population-weighted 1.92) | 2.51 (2.01) | 1.98 (regional median) | 62% |
| Thinned to one observation | 197 (53) | 1.36 (0.74) | 1.88 (1.36)ᵃ | 1.88ᵃ | 64% |
| Last year held out | 40 (40) | 1.66 (0.73) | 1.95 (0.56)ᵃ | 1.95ᵃ | 58% |

ᵃ For countries with their own records, the GNV25 method carries the latest value forward, which is the simple benchmark.

For countries without data, the model's error is a third lower than that of the GNV25 cell means, and lower than that of the regional median. When a country has its own records, the model also beats carrying the latest value forward on average. In the last-year design, however, the population-weighted error is higher for the model (0.73 vs 0.56 pp): in a few populous countries with long series, the latest value predicts the next one better than the fitted curve. Because GNV25's market-growth projection could not be reproduced, this comparison covers its imputation step, not its full procedure.

**Dependence of the global total on data-poor and large countries.** Of the 157 million NVP users projected for 2027, 25 million (95% CrI 15–42; 16% of the total) are in the 85 countries without NVP data. Another 28 million (18–56) are in the 36 countries with one observation, 18 million (12–27) in the 13 with two and 82 million (66–107) in the 40 with three or more (`tab/105-users_by_data_tier.csv`). Table 6b shows the effect of withholding the data of the most populous countries.

**Table 6b.** Global NVP users aged 15+ in 2027 when all NVP observations of one country are withheld.

| Data withheld        | Observations | Users 2027, million (95% CrI) | Change in total | Country's 2027 prevalence: main → withheld |
| -------------------- | -----------: | ----------------------------: | --------------: | -----------------------------------------: |
| none (main model)    |            0 |                 157 (125–202) |               — |                                          — |
| China                |            3 |                 237 (157–443) |            +51% |                                0.9% → 6.8% |
| United States        |           12 |                 163 (121–233) |          +4.0% |                                7.1% → 7.8% |
| Indonesia            |            2 |                 163 (131–214) |          +3.8% |                                2.5% → 3.5% |
| India                |            1 |                 162 (130–224) |          +3.6% |                                0.7% → 1.0% |
| Japan                |            1 |                 156 (126–201) |          −0.2% |                                4.2% → 4.3% |

Without its three surveys, China would receive the saturation level typical of countries with similar income and smoking prevalence, about seven times the level the model gives it from its data. The three surveys are consecutive waves of one series (China Adult Tobacco Survey 2015, 2022 and 2024) and agree with one another (0.4–0.7%). India, Indonesia and the United States each move the total by about 4%. Japan's 2027 prevalence hardly changes without its single record (4.2% → 4.3%), so its level comes mostly from its covariates, not from the uncertain 2017 reading.

**Country scenarios.** Table 6d shows how the 2027 total changes if the three most populous countries with uncertain NVP data follow other plausible paths (`tab/185-country_scenarios.csv`).

**Table 6d.** Global NVP users aged 15+ (174 countries) under alternative trajectories for China, India and Japan.

| Scenario | Country prevalence 2027 | Users 2025, millions | Users 2027, millions (95% CrI) | Change in 2027 total |
| -------- | ----------------------: | -------------------: | -----------------------------: | -------------------: |
| main model | CHN 0.93%, IND 0.68%, JPN 4.20% | 135 | 157 (125–202) | — |
| China at CATS 2024 level (0.4%) | 0.40% | 129 | 149 (119–190) | −7.3 million (−4.7%) |
| China flat from 2024 | 0.77% | 134 | 154 (124–196) | −2.1 million (−1.3%) |
| India at GATS-2 level (0.02%) | 0.02% | 128 | 148 (120–183) | −9.0 million (−5.8%) |
| India flat from 2019 (sales ban) | 0.21% | 131 | 150 (122–188) | −6.4 million (−4.1%) |
| Japan halved | 2.10% | 133 | 154 (123–198) | −2.6 million (−1.7%) |
| Japan flat at 2017 reading | 1.96% | 133 | 154 (123–196) | −2.9 million (−1.8%) |
| Japan record dropped (refit) | 4.29% | 136 | 157 (124–203) | +0.4 million (+0.2%) |

The model places China's and India's 2027 prevalence above their latest readings because both countries' trajectories are still rising on the fitted curve and because, for India, the only observation is from 2017, before its 2019 sales ban. If both countries stayed at their latest survey levels, the total would be about 16 million (10%) lower. Each scenario alone changes the total by less than 6%.

**Covariate range.** The covariates of 54 of the 85 countries without data (64%) lie outside the range of the 53 countries with two or more observations, which inform the saturation level. This is concentrated in the African Region:

- No African country has more than one NVP observation.
- 32 of its 37 countries without data are outside the covariate range.
- These 37 countries hold 685 million people aged 15+.

In the European and Western Pacific regions, most countries without data lie close to countries with data (`tab/105-covariate_overlap.csv`). Convergence of the validation refits was similar to that of the main model (Section 3.7).

### 4.3 Prevalence in 2027

**Table 7.** Distribution of country posterior medians in 2027 (174 countries).

| Product |  Min |   Q1 | Median |    Q3 |         Max | Median width of 95% CrI (pp) |
| ------- | ---: | ---: | -----: | ----: | ----------: | ---------------------------: |
| ST      | 2.0% | 8.6% |  15.5% | 22.7% | 48.9% (LBN) |                          8.5 |
| NVP     | 0.3% | 1.2% |   2.4% |  4.2% | 18.2% (SRB) |                          6.6 |

**Table 8.** NVP in 2027 by number of NVP data points.

| NVP data points        | Countries | Median NVP 2027 | Median width of 95% CrI (pp) |
| ---------------------- | --------: | --------------: | ---------------------------: |
| ≥3                     |        40 |            5.4% |                          7.9 |
| 2                      |        13 |            2.5% |                          4.9 |
| 1                      |        36 |            2.4% |                          6.4 |
| none (covariates only) |        85 |            1.5% |                          6.4 |

In absolute terms, intervals are widest where prevalence is highest, among the countries with the most data. In relative terms (upper/lower bound), they are widest in countries without data.

**Table 9.** The 15 countries with the highest projected NVP prevalence in 2027 (posterior median, 95% CrI, %).

| ISO | WHO region | NVP points | ST 2027          | NVP 2027        |
| --- | ---------- | ---------: | ---------------- | --------------- |
| SRB | EUR        |          3 | 36.0 (26.2–46.8) | 18.2 (7.3–37.9) |
| BRN | WPR        |          2 | 15.2 (11.4–19.6) | 13.5 (6.6–23.8) |
| NZL | WPR        |          5 | 7.4 (4.9–11.1)   | 12.7 (7.4–22.2) |
| CZE | EUR        |         12 | 25.4 (20.8–30.7) | 12.6 (7.1–21.5) |
| EST | EUR        |         10 | 20.0 (16.7–24.1) | 11.9 (6.9–20.5) |
| FRA | EUR        |          4 | 28.1 (23.3–33.5) | 11.7 (6.4–20.3) |
| GBR | EUR        |         14 | 10.3 (8.4–12.7)  | 11.1 (7.1–17.3) |
| JOR | EMR        |          1 | 34.6 (27.5–42.0) | 10.8 (4.7–23.8) |
| LUX | EUR        |          4 | 22.7 (18.6–28.1) | 9.2 (4.8–17.7)  |
| LVA | EUR        |          4 | 26.2 (21.5–31.3) | 8.7 (4.3–18.8)  |
| AND | EUR        |          0 | 32.3 (21.5–46.8) | 8.6 (1.7–29.2)  |
| ISL | EUR        |          3 | 7.7 (6.4–9.3)    | 8.4 (4.4–18.2)  |
| LTU | EUR        |          3 | 24.1 (19.1–30.5) | 8.3 (4.0–16.8)  |
| IRL | EUR        |         10 | 15.7 (12.7–19.5) | 8.2 (5.2–14.1)  |
| CYP | EUR        |          3 | 30.7 (22.4–40.4) | 7.9 (3.9–14.7)  |

**Table 10.** The 15 most populous analysed countries: projected prevalence in 2027 (posterior median, 95% CrI, %).

| ISO | WHO region | Population 15+, 2027 (millions) | NVP points | ST 2027          | NVP 2027       |
| --- | ---------- | ------------------------------: | ---------: | ---------------- | -------------- |
| CHN | WPR        |                           1,210 |          3 | 23.8 (18.8–29.4) | 0.9 (0.5–2.1)  |
| IND | SEAR       |                           1,141 |          1 | 8.5 (6.6–10.9)   | 0.7 (0.2–2.9)  |
| USA | AMR        |                             292 |         12 | 12.6 (10.2–15.7) | 7.1 (4.4–12.3) |
| IDN | WPR        |                             222 |          2 | 30.2 (23.7–38.4) | 2.5 (1.2–5.5)  |
| BRA | AMR        |                             174 |          2 | 11.1 (7.8–15.3)  | 2.2 (1.0–4.7)  |
| PAK | EMR        |                             170 |          0 | 10.9 (7.8–15.3)  | 1.5 (0.3–6.3)  |
| NGA | AFR        |                             150 |          0 | 2.6 (1.8–3.8)    | 0.9 (0.2–4.6)  |
| BGD | SEAR       |                             131 |          1 | 14.7 (11.5–18.5) | 1.0 (0.3–4.0)  |
| RUS | EUR        |                             120 |          3 | 21.8 (17.8–26.4) | 5.1 (2.9–9.3)  |
| JPN | WPR        |                             109 |          1 | 14.0 (11.5–17.0) | 4.2 (1.6–13.7) |
| MEX | AMR        |                             103 |          3 | 14.8 (12.5–17.8) | 2.7 (1.5–4.9)  |
| PHL | WPR        |                              88 |          2 | 18.5 (14.2–24.0) | 3.2 (1.3–7.9)  |
| ETH | AFR        |                              88 |          0 | 3.1 (2.2–4.3)    | 0.3 (0.0–1.7)  |
| EGY | EMR        |                              85 |          0 | 25.8 (19.3–34.0) | 2.2 (0.4–8.4)  |
| VNM | WPR        |                              80 |          1 | 19.8 (15.8–24.7) | 1.2 (0.3–4.3)  |

*Note.* In the panel, Indonesia is assigned to the WHO Western Pacific Region (WPR), following the WHO GHO country dimension at the time of download. Full results for all countries are in `tab/080-prevalence_2027.csv`.

**Plausibility.** No 2027 NVP median exceeds the highest value observed in the data (18.2% vs 18.4%). ST values are now the WHO series (maximum 48.9%, Lebanon). The flags raised were:

- *NVP median more than twice the latest observation* (13 countries). The latest observation is either a Eurobarometer reading, which is on a different scale (DEU, GRC, HUN, LUX, NLD, PRT, ROU), or dates from before 2019 (ARG, BHS, ISR, JPN, MKD); Indonesia is the remaining case.
- *NVP upper 95% bound above 25%* (AND, SRB). Andorra has no NVP data but high income and high smoking prevalence, which raise K. Serbia has the highest observation in the data.
- *NVP 95% interval wider than 15 pp* (8 countries, all with high predicted prevalence or few data: AND, BRN, CUB, JOR, KWT, LBN, SRB, TUV).
- *ST 95% interval wider than 15 pp* (27 countries). These are WHO's own intervals, wide in small states and in countries with few surveys (for example Pacific island states, Lebanon, Bosnia and Herzegovina); TTO comes from the smoothing model and has no data.
- *ST median more than 5 pp from the latest observation*: no country.

### 4.4 Country trajectories

Figures 1–3 show the reconstructed ST and NVP trajectories of the 89 countries with at least one NVP observation, on a common linear prevalence axis, from each country's NVP start year to 2027. The trajectories of the 85 countries without NVP data rest entirely on information borrowed from other countries; they are hypothetical and are shown only in the supplement (Figures S1–S3), although they enter all regional and global totals. For most African countries among them, the covariates lie outside the range of the countries that inform the saturation level (Section 4.2). The 2027 values in these figures are the ones summarised in Tables 7–10. The ST lines are the WHO 2025-edition series (smoothing model for 9 countries). The two products share one y axis per panel, so they can be compared directly. Where smoking is far more common than vaping, the NVP curve therefore sits close to the bottom of the panel; log-scale versions of the same figures are available as `fig/120-st_nvp_trajectories_log_p1–p3.png` and `fig/120-supp_st_nvp_trajectories_log_p1–p3.png`.

In every panel:

- lines are posterior medians, and shaded bands are 80% (darker) and 95% (lighter) credible intervals;
- squares are WHO modelled estimates (2025 edition), filled circles are other surveys, and open circles are Eurobarometer readings as reported;
- the dashed vertical line marks the end of the data (2025);
- the NVP trajectory is on the scale of non-Eurobarometer surveys, so it runs above Eurobarometer points by design.

![Figure 1](fig/120-st_nvp_trajectories_p1.png)

**Figure 1.** ST (blue) and NVP (orange) prevalence, current use, population aged 15+, from the NVP start year to 2027, countries with NVP data; ALB–FRA (page 1 of 3).

![Figure 2](fig/120-st_nvp_trajectories_p2.png)

**Figure 2.** As Figure 1; countries GBR–NOR (page 2 of 3).

![Figure 3](fig/120-st_nvp_trajectories_p3.png)

**Figure 3.** As Figure 1; countries NPL–ZAF (page 3 of 3).

**Supplementary Figures S1–S3** (`fig/120-supp_st_nvp_trajectories_p1–p3.png`). As Figure 1, for the 85 countries without NVP data: AFG–GUY, HND–PAK and PER–ZWE. The NVP trajectories are hypothetical predictions from the covariates and the shared parameters.

The figures show three recurring patterns:

1. **Data-rich countries.** In countries with several NVP surveys (for example AUS, CAN, GBR, CZE, USA), the NVP trajectories closely follow the data and their intervals are narrow before 2025. The ST band is the WHO interval, which is wider than the band of a model fitted to the data and does not narrow around national surveys.
2. **Countries with few or no NVP data.** With a single NVP observation (for example ALB, ARG, BOL), the band narrows around that observation and widens away from it. Without NVP data (Figures S1–S3, for example AFG, AND, ARM, BDI), the NVP band widens steadily after the start year, reflecting reliance on the covariate model.
3. **Eurobarometer-only countries.** In countries with only Eurobarometer data (for example BGR in Figure 1), the NVP trajectory lies above the observed points by the estimated offset.

### 4.5 Numbers of users

**Table 11.** Users aged 15+ in the 174 analysed countries (posterior median, 95% CrI) and population-weighted prevalence.

| Year | NVP users, millions | NVP, % of 15+ | ST users, millions  | ST, % of 15+ |
| ---- | ------------------- | ------------: | ------------------- | -----------: |
| 2015 | 50 (42–61)          |          0.93 | 1,040 (989–1,102)   |         19.3 |
| 2020 | 84 (72–98)          |          1.46 | 1,016 (956–1,091)   |         17.7 |
| 2024 | 124 (104–149)       |          2.06 | 996 (929–1,081)     |         16.6 |
| 2025 | 135 (112–167)       |          2.22 | 990 (924–1,075)     |         16.2 |
| 2027 | 157 (125–202)       |          2.51 | 981 (913–1,069)     |         15.7 |

**Table 12.** Users aged 15+ in 2027 by WHO region (posterior median, 95% CrI).

| WHO region                  | Population 15+ (millions) | NVP users, millions     |  NVP, % | ST users, millions        |    ST, % |
| --------------------------- | ------------------------: | ----------------------- | ------: | ------------------------- | -------: |
| African (AFR)               |                       782 | 10.5 (5.4–21.7)         |     1.3 | 55.2 (50.1–60.9)          |      7.1 |
| Americas (AMR)              |                       848 | 36.9 (27.6–53.2)        |     4.3 | 107.6 (97.0–120.0)        |     12.7 |
| Eastern Mediterranean (EMR) |                       526 | 11.9 (6.0–23.5)         |     2.3 | 80.8 (70.7–92.3)          |     15.4 |
| European (EUR)              |                       777 | 44.9 (36.7–56.6)        |     5.8 | 163.4 (154.9–171.6)       |     21.0 |
| South-East Asia (SEAR)      |                     1,440 | 12.4 (5.2–38.3)         |     0.9 | 146.9 (124.0–174.0)       |     10.2 |
| Western Pacific (WPR)       |                     1,869 | 35.1 (24.6–53.8)        |     1.9 | 427.9 (364.0–504.1)       |     22.9 |
| **All analysed countries**  |                 **6,241** | **156.6 (125.0–201.7)** | **2.5** | **981.2 (912.8–1,069.4)** | **15.7** |

Regional medians need not add up to the global median. NVP totals for AFR, EMR and SEAR rest largely on countries without NVP data, so their intervals are wide.

**Table 13.** NVP users aged 15+ from the first NVP market entry (posterior median, 95% CrI).

| Year | Countries contributing | 174 countries, millions | % of 15+ | Coverage of world 15+ | World, millions     |
| ---- | ---------------------: | ----------------------- | -------: | --------------------: | ------------------- |
| 2004 |                      1 | 1.9 (0.2–6.7)           |     0.04 |                 98.3% | 2.0 (0.2–6.9)       |
| 2007 |                     21 | 10.6 (6.0–19.1)         |     0.22 |                 98.3% | 10.8 (6.1–19.4)     |
| 2010 |                     66 | 24.3 (17.0–34.5)        |     0.48 |                 98.2% | 24.7 (17.3–35.1)    |
| 2014 |                    174 | 45.0 (36.8–55.7)        |     0.85 |                 98.2% | 45.8 (37.5–56.7)    |
| 2020 |                    174 | 83.8 (72.0–98.3)        |     1.46 |                 98.1% | 85.4 (73.5–100.2)   |
| 2025 |                    174 | 135.1 (111.8–166.8)     |     2.22 |                 97.9% | 138.0 (114.2–170.4) |
| 2027 |                    174 | 156.6 (125.0–201.7)     |     2.51 |                 97.8% | 160.0 (127.7–206.2) |

![Figure 7](fig/130-nvp_users_global.png)

**Figure 7.** NVP users aged 15+ in the 174 analysed countries, 2004–2027. The line is the posterior median, with 80% and 95% credible bands. Each country contributes from its NVP start year. Values after 2025 (dashed line) are extrapolations.

![Figure 8](fig/140-nvp_users_world.png)

**Figure 8.** NVP users aged 15+ worldwide, 2004–2027. Totals of the 174 analysed countries (dotted line, as in Figure 7) are scaled by their share of the world population aged 15+ (WPP 2024; 97.8–98.3%). The line is the posterior median, with 80% and 95% credible bands.

The number of NVP users grew in three phases:

1. **2004–2006:** only China contributes.
2. **2007–2014:** the total rises quickly as countries enter the market.
3. **From 2014:** all 174 countries contribute, and growth is driven by rising prevalence within countries. The annual increase grows from about 5–6 million users in 2014–2016 to about 10–11 million a year from 2022 onwards.

The figures before about 2013 are a model-dependent reconstruction, not an estimate from measurement: there are almost no NVP observations before 2013, so the early part of the series follows from the start years, the assumed logistic shape and the covariates (Limitation 5). Shifting the start years of the 85 countries without data by ±2 years changes the 2025 total by −3.5 to +4.1 million (Section 4.6), and the relative effect is larger in the early years. Between 2025 and 2027 the projected increase is 21 million in the panel, and the 95% interval widens markedly because this period is extrapolated. The scale-up to the world adds at most 3.5 million users (≤2.2%) in any year.

### 4.6 Sensitivity analyses

**Table 14.** Sensitivity of 2027 projections. Δ is the difference between the variant and the reference model in each country's posterior median. ST variants are compared with the smoothing model, NVP variants with the main NVP model.

| Product | Variant | Median \|Δ\| (pp) | 90th pct \|Δ\| (pp) | Max \|Δ\| (pp, country) | Countries with \|Δ\| > 1 pp | Users 2027, millions (95% CrI) | Change 2025, millions | Change 2027, millions (%) | Stable |
| ------- | ------- | ----------------: | ------------------: | ----------------------- | --------------------------: | ------------------------------ | --------------------: | ------------------------: | ------ |
| ST | smoothing model (reference for the ST rows) | — | — | — | — | 958 (914–1,004) | — | — | — |
| ST | n_eff × 0.5 | 0.06 | 0.31 | 1.0 (NLD) | 0 | 956 (908–1,008) | −0.9 | −2.1 (−0.2%) | yes |
| ST | n_eff × 2 | 0.06 | 0.28 | 0.8 (NLD) | 0 | 959 (913–1,003) | +0.8 | +0.9 (+0.1%) | yes |
| ST | τ² = 0.0152 (original WHO editions) | 0.11 | 0.35 | 1.5 (PSE) | 2 | 954 (902–1,012) | −2.7 | −3.9 (−0.4%) | yes |
| ST | WHO variance × number of WHO records | 0.55 | 2.03 | 5.5 (NRU) | 46 | 944 (890–1,014) | −10.8 | −14.1 (−1.5%) | yes |
| ST | WHO values every 5 years only | 0.56 | 1.82 | 4.5 (NRU) | 44 | 945 (889–1,007) | −10.2 | −12.9 (−1.3%) | yes |
| ST | WHO 2025 series (main ST source) | 0.54 | 2.10 | 4.7 (AUT) | 49 | 981 (913–1,069) | +20.0 | +23.0 (+2.4%) | yes |
| NVP | main model | — | — | — | — | 157 (125–202) | — | — | — |
| NVP | n_eff × 0.5 | 0.09 | 0.23 | 0.8 (LVA) | 0 | 158 (130–204) | +3.7 | +1.9 (+1.2%) | yes |
| NVP | n_eff × 2 | 0.10 | 0.22 | 0.9 (SRB) | 0 | 153 (125–196) | −4.3 | −3.6 (−2.3%) | yes |
| NVP | informative prior on δ, N(−0.48, 0.15) | 0.05 | 0.16 | 0.6 (AND) | 0 | 153 (127–199) | −2.5 | −3.5 (−2.2%) | yes |
| NVP | no Eurobarometer offset, τ² = 0.174 | 0.22 | 1.63 | 7.2 (SRB) | 27 | 139 (114–182) | −14.3 | −17.8 (−11.4%) | no |
| NVP | no offset, τ² = 0.093 | 0.14 | 1.45 | 4.1 (SRB) | 23 | 147 (117–197) | −9.5 | −9.9 (−6.3%) | yes |
| NVP | offset, τ² = 0.174 | 0.10 | 0.34 | 5.5 (SRB) | 5 | 152 (124–192) | −3.0 | −5.0 (−3.2%) | yes |
| NVP | records with uncertain definition excluded | 0.05 | 0.19 | 0.4 (ISL) | 0 | 156 (128–202) | −0.4 | −0.4 (−0.3%) | yes |
| NVP | no legal status | 0.23 | 0.71 | 1.7 (AND) | 6 | 160 (128–218) | +3.0 | +3.5 (+2.2%) | yes |
| NVP | Gompertz curve | 0.06 | 0.18 | 2.8 (SRB) | 1 | 153 (125–193) | −2.9 | −3.5 (−2.2%) | yes |
| NVP | looser growth-rate and midpoint priors | 0.06 | 0.19 | 0.9 (AND) | 0 | 153 (123–197) | −2.2 | −3.6 (−2.3%) | yes |
| NVP | persistent deviations (ρ = 0.95) | 0.06 | 0.24 | 1.6 (BRN) | 2 | 158 (126–207) | −0.3 | +1.5 (+1.0%) | yes |
| NVP | separate SD of country effects on K, high income / other | 0.09 | 0.36 | 3.7 (SRB) | 3 | 159 (127–212) | +1.6 | +2.4 (+1.5%) | yes |
| NVP | rise-and-decline curve | 0.06 | 0.27 | 0.8 (SRB) | 0 | 151 (119–195) | −1.4 | −5.7 (−3.7%) | yes |
| NVP | prior mean of μ_K − 1 | 0.06 | 0.17 | 0.5 (LVA) | 0 | 153 (125–198) | −2.1 | −3.2 (−2.0%) | yes |
| NVP | prior mean of μ_K + 1 | 0.06 | 0.21 | 0.6 (ISL) | 0 | 157 (128–205) | +0.2 | +0.8 (+0.5%) | yes |
| NVP | prior mean of log r − 0.5 | 0.05 | 0.14 | 0.3 (MNG) | 0 | 154 (125–197) | −1.9 | −2.4 (−1.5%) | yes |
| NVP | prior mean of log r + 0.5 | 0.04 | 0.14 | 0.9 (SRB) | 0 | 156 (127–198) | −0.4 | −0.7 (−0.4%) | yes |
| NVP | prior mean of log m − 0.5 | 0.05 | 0.15 | 0.4 (LVA) | 0 | 153 (126–198) | −2.0 | −3.8 (−2.4%) | yes |
| NVP | prior mean of log m + 0.5 | 0.06 | 0.20 | 0.5 (LBN) | 0 | 155 (127–203) | −1.6 | −1.1 (−0.7%) | yes |
| NVP | start year − 2, countries without data | 0.00 | 0.38 | 0.9 (AND) | 0 | 161 (127–207) | +4.1 | +4.2 (+2.7%) | yes |
| NVP | start year + 2, countries without data | 0.00 | 0.41 | 0.8 (TUV) | 0 | 153 (123–196) | −3.5 | −4.0 (−2.5%) | yes |
| NVP | 8 chains, different seed | 0.04 | 0.13 | 0.6 (AND) | 0 | 155 (127–204) | −1.2 | −1.6 (−1.0%) | yes |

In every variant, the reference median lay within the variant's 95% interval in all 174 countries (WHO series against the smoothing model: 173). The median ratio of interval widths (variant to reference) was 0.90–1.58. Shifting start years affects only the 85 countries without data, so its median |Δ| over all countries is zero.

- **Sampling variance (n_eff).** Results are essentially unchanged, because sampling variance is small relative to τ² and to the WHO model variance.
- **Correlation of WHO estimates (ST).** When the smoothing model gives each country's WHO values the weight of one observation in total, or uses only one WHO value every five years, the median width of the 2027 intervals rises from 5.6 to 8.0 and 7.5 pp, close to WHO's own 8.7 pp, while totals change by −1.3% to −1.5%. The narrow intervals of the smoothing model thus came from treating consecutive WHO values as independent, which is why the WHO series with its own intervals is now the main ST source.
- **Legal status.** The ban coefficient is stable across variants (−0.45 to −0.54). Without the legal-status covariate, the 2027 medians of the 48 countries with a ban rise by 0.49 pp on average (Türkiye 2.7% → 3.9%, Singapore 3.9% → 5.1%). Hold-out predictive density does not discriminate between the two models (difference −1.5, SE 2.0).
- **Eurobarometer offset.** This is the most influential assumption and the only one beyond the 10% threshold:
  - Without the offset (τ² = 0.174), the 2027 total falls by 17.8 million (−11.4%), and the 2025 total by 14.3 million (−10.6%).
  - In the 11 countries with only Eurobarometer data, the 2027 medians fall by 2.1 pp (median; for example Lithuania 8.3% → 4.6%, Cyprus 7.9% → 4.8%); Latvia, which also has national data, falls from 8.7% to 4.7%. The larger τ² also pulls extreme countries more strongly towards their predicted means (Serbia 18.2% → 11.0%).
  - Separating the two parts: removing the offset alone (τ² kept at 0.093) lowers the total by 6.3%; widening τ² alone (offset kept) by 3.2%. The two changes reinforce each other.
  - Hold-out performance without the offset is worse: 95% coverage 0.93 vs 0.95, mean absolute error 1.97 vs 1.66 pp.
  - Using the informative prior from the pair analysis instead of the weak prior changes δ from −0.57 to −0.54 and the total by −2.2%, about twice the Monte Carlo difference between two runs of the main model (−1.0%); the double use of the pair information therefore had no material effect.
- **Records with uncertain definitions.** Excluding the four flagged records (Japan, Iceland, Taiwan, Greece) changes the total by −0.3%; the largest country change is 0.4 pp (Iceland).
- **Curve shape.** The Gompertz curve, looser shape priors and persistent deviations change the total by −2.3% to +1.0%, with the largest country changes in Serbia and Brunei. The rise-and-decline curve lowers the 2027 total by 3.7%, but its decline rate is determined mainly by its prior (mean log λ −3.2, 90% CrI −4.8 to −1.5, i.e. about 4% a year), because few countries have observations long after their midpoint. Its hold-out predictive density does not differ from the logistic curve (difference +0.4, SE 0.3). The data therefore neither require nor exclude a later decline.
- **Priors.** Shifting the prior mean of the saturation level by ±1 logit, or those of the growth rate and midpoint by ±0.5, changes the 2027 total by −2.4% to +0.5%. Without data, the priors alone imply a 2027 total of 459 million with a 95% interval of 24–2,087 million, and a median country prevalence of 3.5% (0.002–54%) (`tab/110-prior_predictive.csv`). The priors are therefore weakly informative on the scale of the results, and the posterior total of 157 million is determined by the data.
- **Start years.** Shifting the start year by ±2 years in the 85 countries without NVP data changes the 2025 total by −3.5 to +4.1 million and the 2027 total by −2.5% to +2.7%. The effect concentrates in the early years of these countries' curves (Limitation 5).
- **Persistent deviations.** These do not remove the under-prediction of recent rises (hold-out mean error −1.13 pp, against −1.15 pp in the main model). The under-prediction therefore comes from the estimated saturation level, not from the decay of deviations.
- **Separate SD of country effects on saturation.** With separate SDs (0.52 for high-income countries, 0.96 for the others), the 2027 intervals widen (median ratio 1.23), while medians hardly move (largest changes Serbia 18.2% → 21.9% and Jordan 10.8% → 13.0%). The total rises by 1.5%. This variant did not meet the pre-specified rule for replacing the main model (Section 4.2).

**Missing-data mechanism.** Table 14a shows the 2027 total when the 85 countries without NVP data are shifted on the logit scale (`tab/115-delta_global.csv`, `fig/115-delta_adjustment.png`).

**Table 14a.** NVP users aged 15+ in 2027 (174 countries) when the logit prevalence of the 85 countries without NVP data is shifted by δ.

| δ (logit) | Odds ratio | Users 2027, millions (95% CrI) | Change in total | Share from countries without data |
| --------: | ---------: | ------------------------------ | --------------: | --------------------------------: |
|        −1 |       0.37 | 140 (113–181)                  |          −10.6% |                                7% |
|     −0.69 |        0.5 | 144 (116–185)                  |           −8.3% |                                9% |
|      −0.5 |       0.61 | 147 (118–189)                  |           −6.4% |                               11% |
|     −0.25 |       0.78 | 151 (122–194)                  |           −3.3% |                               13% |
|         0 |          1 | 157 (125–202)                  |               — |                               16% |
|     +0.25 |       1.28 | 164 (130–210)                  |           +4.5% |                               20% |
|      +0.5 |       1.65 | 173 (136–222)                  |          +10.5% |                               24% |
|     +0.69 |          2 | 181 (141–234)                  |            +16% |                               27% |
|        +1 |       2.72 | 197 (152–257)                  |            +26% |                               33% |

- In the main model, countries without NVP data contribute 16% of the 2027 total (95% CrI 10–25%), compared with about 18% in GNV25.
- The effect is asymmetric, because prevalence is low and an upward shift on the logit scale raises it nearly in proportion to the odds. The total changes by 10% at δ = +0.48 (odds ratio 1.62) or δ = −0.91 (0.40).
- The totals of the African and Eastern Mediterranean regions depend strongly on the assumption: at δ = ±0.5 they change by −32% / +50% (AFR) and −29% / +45% (EMR). The other regions change by at most 7%.
- With opposite shifts by legal status (25 countries without data with a ban, 60 other countries without data), the two mechanisms largely cancel: the total changes by −1.5% to −2.8% for |δ| from 0.25 to 1.
- In the country-blocked cross-validation, the model over-predicted the withheld countries by +0.16 logit on average (SE 0.11). The over-prediction grew as the number of observations fell: +0.05 (SE 0.10) in countries with three or more observations, +0.18 (0.33) with two, +0.29 (0.22) with one. It was +0.03 (0.11) in high-income countries and +0.35 (0.22) in the others (`tab/115-cv_logit_error.csv`).

### 4.7 Comparison with external estimates

**Smoking: smoothing model compared with WHO.** The main ST trajectories are the WHO series, so this comparison shows what the smoothing model, now a sensitivity analysis, would have changed.

**Table 15.** ST prevalence: posterior medians of the smoothing model compared with the WHO 2025-edition series, 165 countries. Difference = model − WHO.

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

For context, the WHO 2025 report gives 992 million people aged 15+ who smoked worldwide in 2024. Our main figure for the 174 analysed countries, which hold 97.9% of the world population aged 15+, is 996 million (929–1,081); the smoothing model gives 976 million (940–1,014). The main figure is higher than the WHO-value-based total in Table 16 because it is a median of summed draws over 174 countries, not a sum of point values over 165.

The smoothing model's country trajectories stay close to WHO in the years with WHO estimates. Differences grow slightly in the projected years. Our model projects a decline between 2024 and 2027 in 159 of 165 countries, WHO in 147. The median change is −0.70 pp (ours) against −0.63 pp (WHO), and the country rankings of change agree closely (Spearman ρ = 0.91). The 15 largest differences in 2027 (`tab/150-st_vs_who_largest.csv`) fall into two groups:

- **Survey observations that diverge from WHO** (7 countries). Most are single Eurobarometer readings 5–10 pp from the WHO value: Austria (ours +4.7 pp above WHO), Greece (+4.1) and Poland (+2.6) above, the Netherlands (−2.4) below. The others are a STEPS survey in Nauru (+4.4), a national survey in Peru (−2.7) and a long national series below WHO in Czechia (−3.6).
- **Different shapes of extrapolation** (8 countries without diverging surveys: Lebanon, Congo, Montenegro, Finland, Timor-Leste, Kiribati, Bahamas, Solomon Islands). Here the difference comes from the smoothing model's country-specific linear logit trend against the WHO projection. In Lebanon, for example, WHO projects a rise to 48.9% in 2027, whereas the smoothing model continues the long-term decline to 45.0% (95% CrI 38.5–52.3).

Switching the main ST source from the smoothing model to the WHO series raises the 2027 number of people who smoke by 23 million (2.4%) and widens the country intervals (median width 8.5 vs 5.6 pp). It changes no conclusion of this report.

**Vaping: comparison with earlier estimates.**

**Table 17.** World NVP users: this analysis compared with published estimates (millions).

| Year | Published estimate                                    | This analysis, 15+, median (80% CrI; 95% CrI) | This analysis, rescaled to 17+ | Difference (15+ / 17+ basis) |
| ---- | ----------------------------------------------------- | --------------------------------------------- | -----------------------------: | ---------------------------- |
| 2018 | GNV25: 58 (17+)                                       | 70 (63–78; 60–82)                             |                             67 | +21% / +16%                  |
| 2020 | GNV25: 68 (17+)                                       | 85 (77–95; 73–100)                            |                             82 | +26% / +20%                  |
| 2021 | GNV25: 82 (17+)                                       | 95 (86–106; 82–111)                           |                             90 | +15% / +10%                  |
| 2023 | GNV25: 114 (17+)                                      | 116 (104–129; 98–138)                         |                            111 | +2% / −3%                    |
| 2025 | GNV25: 129 (17+)                                      | 138 (122–157; 114–170)                        |                            132 | +7% / +2%                    |
| 2024 | WHO 2025 report: at least 86 (15+; surveys 2014–2024) | 127 (112–143; 106–152)                        |                              — | +47%                         |

The 2023 and 2025 GNV25 estimates lie within our 80% credible intervals; on the 17+ basis they differ from our medians by −3% and +2%. The 2018 and 2020 estimates lie below our 95% intervals, and the 2021 estimate at their lower edge.

### 4.8 Change between 2015 and 2027: population growth and prevalence

**Table 18.** Change in the number of users aged 15+ in the 174 analysed countries, 2015–2027, split into population and prevalence effects (posterior median, 95% CrI). The population aged 15+ grows from 5,384 to 6,241 million (+15.9%).

|                                         | Tobacco smoking (ST) | Nicotine vaping (NVP) |
| --------------------------------------- | -------------------- | --------------------- |
| Users 2015, millions                    | 1,040 (989–1,102)    | 50 (42–61)            |
| Users 2027, millions                    | 981 (913–1,069)      | 157 (125–202)         |
| Net change, millions                    | −58 (−77 to −33)     | +106 (75–148)         |
| of which population effect              | +166 (157–175)       | +8 (7–10)             |
| of which prevalence effect              | −224 (−237 to −208)  | +98 (67–140)          |
| Population-weighted prevalence 2015     | 19.3% (18.4–20.5)    | 0.93% (0.77–1.13)     |
| Population-weighted prevalence 2027     | 15.7% (14.6–17.1)    | 2.51% (2.00–3.23)     |
| Change in prevalence, percentage points | −3.6 (−3.8 to −3.3)  | +1.6 (1.1–2.2)        |

Population growth alone would have added about 166 million people who smoke between 2015 and 2027. The fall in smoking prevalence more than offsets this, so the net change is −58 million. For NVP, almost all of the increase comes from higher prevalence; population growth contributes only 8 million. In prevalence terms, the decline in smoking (3.6 points) is more than twice the rise in vaping (1.6 points). The interval for the change in smoking is narrow because the WHO-based draws are fully correlated over time within each country: the level of a country's series is uncertain, its change much less so.

**Bounds on combined use.** Table 18a gives the Fréchet bounds on the share of people aged 15+ who use at least one of the two products (`tab/180-frechet_bounds.csv`). They hold whatever the extent of dual use.

**Table 18a.** Population-weighted share using ST and/or NVP: bounds and change between years (posterior median, 95% CrI).

| Comparison | Lower bound in base year | Upper bound in end year | Upper bound (end) − lower bound (base), pp | Probability that upper (end) < lower (base) |
| ---------- | -----------------------: | ----------------------: | -----------------------------------------: | ------------------------------------------: |
| 2015 → 2027 | 19.3% | 18.3% | −1.1 (−1.6 to −0.3) | 0.995 |
| 2015 → 2025 | 19.3% | 18.5% | −0.8 (−1.3 to −0.2) | 0.995 |
| 2020 → 2027 | 17.7% | 18.3% | +0.5 (0.0 to 1.3) | 0.02 |

Even if no NVP user had ever smoked, so that the two groups did not overlap at all, the share of the population aged 15+ using at least one of the two products would be lower in 2027 than the lowest share compatible with the data in 2015. The decline in the prevalence of combined use between 2015 and 2027 therefore does not depend on assumptions about dual use. Over the shorter period 2020–2027 the bounds overlap, so the direction of change cannot be determined without data on dual use. In numbers of people, the bounds do not exclude growth (the upper bound in 2027 is 99 million above the lower bound in 2015), because the population grows by 16%.

---

## 5. Discussion

This analysis reconstructs coherent annual trajectories of nicotine vaping for 174 countries, which hold about 98% of the world's population, from the year NVP entered each market to 2027, and sets them beside the WHO smoking series for the same countries and years. The numbers of users carry uncertainty intervals that propagate measurement, between-source and model uncertainty, and the correlation between countries; what these intervals do not cover is stated in Section 3.7.

The central result is the contrast between the two products. Between 2015 and 2027, the number of people who smoke falls by about 58 million (from 1,040 to 981 million), while the number of NVP users roughly triples, from 50 to 157 million. In 2027 ST remains about six times more common than NVP. Population-weighted NVP prevalence is projected at 2.5%, compared with 15.7% for ST.

**Interpreting the co-occurring trends.** The rise of vaping and the decline of smoking are compatible with the substitution hypothesis; in several countries, for example New Zealand, the United Kingdom, Iceland and Czechia, NVP prevalence rises steeply while smoking falls (Figures 1–3). This analysis does not, however, test the hypothesis, and its results should not be cited as evidence for or against it, for four reasons:

1. *The two series are independent.* No parameter links smoking to vaping, so their co-occurrence in our outputs is a juxtaposition of two separately estimated trends, not an estimated association.
2. *The smoking series cannot show a break.* The main ST series are WHO's, which are smoothed model estimates that do not use NVP information, and the smoothing model is linear on the logit scale (AR(1) innovation SD ≈ 0.005). Most smoking declines began before NVP appeared. Even if smoking declined faster after NVP entered a market, neither series is designed to show it.
3. *Common causes and the ecological fallacy.* Higher-income countries have both higher NVP saturation (Table 5) and, typically, stronger tobacco control, higher cigarette taxes and steeper declines in smoking. An association between the two trends across countries would therefore reflect, at least in part, these shared factors rather than individual switching. Even a robust country-level association would not show that the people who started vaping are the people who stopped smoking.
4. *Counts are not the right comparison.* Comparing a fall of 58 million in the number of people who smoke with a rise of 106 million in NVP users (Table 18) invites the reading that the total number of nicotine users has increased. That reading does not follow from these data. First, the population aged 15+ grows by 16% between 2015 and 2027; at constant prevalence it alone would have added 166 million people who smoke. Measured by prevalence, which removes population growth, smoking falls by 3.6 percentage points and vaping rises by 1.6. Second, ST and NVP users cannot be added together, because NVP users include people who also smoke (dual users), people who have quit smoking and people who never smoked, in unknown proportions. What the data do allow is a bound: whatever the extent of dual use, the share of people aged 15+ who smoke or vape or both was lower in 2027 than in 2015, with probability 0.995 (Table 18a). In numbers of people the bounds do not exclude an increase. Use of other nicotine products (heated tobacco, snus, nicotine pouches) is not covered.

The contribution of this analysis to the substitution debate is therefore descriptive. It provides consistent, uncertainty-quantified annual series for both products in 174 countries. These series can support formal tests in future work, for example of whether smoking declined faster after NVP entry, using survey-based series and comparison countries, or, preferably, individual-level data on switching and dual use.

The growth of NVP use is concentrated geographically. The European Region and the Americas, with 26% of the analysed population aged 15+, account for more than half of projected NVP users in 2027 (82 of 157 million). In several high-income countries with sustained NVP markets, NVP prevalence approaches or exceeds smoking prevalence by 2027: New Zealand (12.7% vs 7.4%), the United Kingdom (11.1% vs 10.3%), Iceland (8.4% vs 7.7%) and Brunei (13.5% vs 15.2%). The Western Pacific Region holds 44% of people who smoke but has comparatively low NVP prevalence, which reflects China (0.9%).

**Determinants of saturation.** Saturation levels rise with national income and with baseline smoking prevalence. This is consistent with NVP diffusing faster in markets with greater purchasing power and a larger pool of people who smoke. Sale bans are associated with markedly lower saturation (odds ratio about 0.6). Bans do not, however, eliminate use: several countries with bans have substantial observed prevalence (for example Brunei, and Australia under its prescription model). Legal status is a snapshot rather than a time series, and bans are more common in lower-income countries. The ban coefficient should therefore be read as an association adjusted for income and baseline smoking, not as a causal effect of prohibition.

**Methodological choices.** Three choices had a material influence on the results:

1. **A single WHO edition.** Mixing WHO editions made a model average revised and superseded levels (Lebanon's projection was 12 pp below the latest WHO estimate). Harmonising to the 2025 edition removed this, and using the 2025 series directly as the main ST source also avoids treating consecutive WHO values as independent observations.
2. **Separate systematic and random disagreement.** Estimating the Eurobarometer offset separately from random between-source variance halved τ² for NVP and made the NVP data from the EU and from the rest of the world consistent. The offset is now estimated within the model (−0.57), and it is the single most influential assumption: without it the 2027 total would be 11.4% lower. The level of NVP in the 11 Eurobarometer-only countries depends on the choice of reference scale. We regard the national surveys as the more appropriate common reference, but this choice is a convention, not an empirical correction.
3. **Demographic priors on minimum-age effects.** Bounding the minimum-age effects by population arithmetic prevented the age term from absorbing between-country differences. Without it, the trajectories of the United States, the United Kingdom and Canada fell about 30% below all their observations.

**Relation to the WHO smoking estimates.** The main ST trajectories are the WHO 2025-edition series, so they are not an independent check of WHO. We adopted them after finding that a model fitted to the panel adds little: 1,098 of its 1,293 observations are WHO values, only 57 of the 165 countries with a WHO series have independent surveys, and its trajectories stay within a median of 0.2–0.6 pp of WHO (Table 15). Its narrower intervals (5.6 vs 8.3 pp in 2027) came from treating consecutive WHO values as independent; when that correlation is approximated, its intervals widen to 7.5–8.0 pp (Section 4.6). Using WHO directly raises the 2027 number of people who smoke by 2.4% relative to the smoothing model and changes no conclusion.

It has been suggested that WHO estimates build on earlier years and may carry forward and amplify errors. Each WHO edition re-estimates a country's whole series from the surveys available at the time; it does not append new years to a fixed earlier series. The instability shows up instead as revisions between editions. These are usually small (median 0.7–0.9 pp) but exceed 5 pp in eight countries (for example Lebanon 2022: 34.0% in the 2024 edition, 45.7% in the 2025 edition). Using a single edition throughout avoids mixing them. Where independent surveys in the panel exist, they diverge from WHO in both directions and do not reveal a systematic bias. An error common to all WHO years of a country, for example a series anchored on an unrepresentative survey, cannot be detected with these data; a genuinely independent assessment would require the national survey microdata on which WHO's estimates rest.

**Relation to earlier estimates of NVP users.** For 2025, our estimate of 138 million NVP users worldwide (95% CrI 114–170) is 7% higher than the earlier GSTHR estimate of 129 million (GNV25). The earlier value lies within our 80% credible interval (122–157 million). For 2023 the two estimates practically coincide (116 vs 114 million). The differences are larger for 2018–2021 (+15% to +26%); the 2018 and 2020 estimates lie below our 95% intervals and the 2021 estimate at their lower edge. Four methodological differences are the likely sources of the gap:

1. *Age base.* This analysis covers people aged 15+ and GNV25 adults aged 17+. On the 17+ base, the difference in 2025 falls from 7% to 2%.
2. *Eurobarometer scale.* This analysis raises Eurobarometer readings to the level of other surveys. Without that adjustment, the 2025 total would be 10.6% lower and the 2027 total 11.4% lower (Table 14).
3. *Imputation for countries without surveys.* GNV25 assigned these countries group means by income group, UN subregion and legal status. Here they follow a covariate-predicted diffusion curve from their own start year.
4. *Time dimension.* GNV25 projected each country from its survey year to 2025 using NVP market-size growth ratios. This analysis fits a full trajectory through all observations. The earlier years therefore rely on the shape of the diffusion curve, which in the data-sparse period before 2015 may place uptake somewhat earlier than the market-based approach (Limitation 5).

The WHO 2025 report's figure of "at least 86 million" e-cigarette users is not directly comparable with either estimate. It summarises surveys conducted between 2014 and 2024, so it does not refer to a single year, and WHO presents it as a lower bound. Its magnitude is close to our estimate for 2020 (85 million) and well below our 2024 estimate (127 million). The difference is consistent with the rapid growth of NVP use in recent years, which a summary of surveys spread over a decade does not capture. All three approaches agree on the main conclusion: NVP use reached the order of 100 million or more adults by the early 2020s and continues to grow.

**What the Bayesian model adds over group-mean imputation.** The two approaches reach similar totals for recent years; the new one differs in how it reaches them and in what it can say about uncertainty. GNV25 used deterministic stratified imputation: a country without a survey received the mean prevalence of the countries in its cell (income group × UN subregion × sales regulation), with stepwise fallback to coarser cells. The observed or imputed baseline was then projected to 2025 with NVP market-size growth ratios. The hierarchical Bayesian model replaces each element of this procedure:

1. *Uncertainty.* GNV25 produced point estimates; a multiple-imputation check was run only as a robustness analysis. The Bayesian model gives a full posterior distribution for every country and year. Sums are taken draw by draw, so regional and global intervals keep the correlation between countries that arises from shared parameters. The intervals widen where data are sparse and narrow where they are dense (Table 8), which tells the reader which country estimates can be relied on.
2. *Partial pooling instead of cell means.* A cell mean gives the same value to every country in the cell, however few countries define it. In GNV25, 92 countries with surveys were spread over 180 possible cells, so most occupied cells rested on one or a few countries. The article also notes that the order of the fallback steps affects the results. In the hierarchical model, each country's saturation level is a weighted compromise between its own data and the value predicted from its characteristics. The weight on the country's own data grows with the amount and precision of those data. Countries without data receive the prediction, together with its uncertainty.
3. *Continuous covariates.* Instead of four income groups and fifteen subregions, the model uses log national income and baseline smoking prevalence as continuous predictors, region as a random effect and legal status as an adjustment. Their effects are estimated from the data with explicit uncertainty (Table 5).
4. *All observations and a coherent time series.* GNV25 projected one baseline observation per country forward, and the published series 2018–2025 joins estimates produced at different times and by different procedures. The Bayesian model fits a trajectory through every observation of a country. It yields a single, internally consistent annual series from the start year to 2027, so trends over time can be read directly.
5. *An explicit measurement model.* GNV25 treated every survey value as exact and equivalent. Here each observation carries a variance that reflects its source. The model also includes the estimated disagreement between sources, the systematic Eurobarometer offset and the effect of the survey's minimum age.
6. *No dependence on commercial market data.* The growth ratios in GNV25 depended on market-size estimates, which were imputed from regional aggregates where missing. The Bayesian model derives temporal dynamics from repeated surveys and a diffusion curve; trade data were used only in sensitivity analyses.
7. *Testable predictions.* Because the model makes probabilistic predictions, its performance can be checked on held-out data (95% coverage 0.95; Table 6), and its sensitivity to assumptions can be quantified (Table 14). Applied to the same held-out countries, the GNV25 imputation step had a mean absolute error of 2.51 pp against 1.65 pp for the model (Table 6c). For countries with their own records the model was more accurate on average than carrying the latest value forward, but not in population-weighted terms in the last-year design, so the gain is clearest for countries without data.

These advantages have costs. The model needs more assumptions, chiefly the shape of the diffusion curve and the prior distributions; the sensitivity analyses show that, within the ranges tried, these change the 2027 total by less than 3%. It is computationally heavier, and in data-sparse early years its trajectory reflects the assumed curve more than measurement (Limitation 5). Seen this way, the GNV25 estimate of 129 million for 2025, which lies within our 80% interval and 7% below our median, is a plausible value. The Bayesian estimate does not show the earlier figure to be wrong. It shows how much uncertainty a single point estimate concealed, and that the most likely value is similar or slightly higher.

**Plausibility of extrapolation.** In the last-year hold-out, the NVP model reached nominal 95% coverage, but its mean error was −1.2 pp; recent rapid increases in data-rich countries (Czechia, Estonia, New Zealand) were under-predicted. Variants that allow more persistent deviations or more flexible curve shapes do not remove this. It arises from shrinkage of the saturation level, which is the very mechanism that keeps projections for data-poor countries within plausible bounds. This does not mean that the global total is conservative. The errors point in different directions in different groups: countries without data, and especially lower-income countries with one observation, were over-predicted in cross-validation (Section 4.6, Table 14a), and the most populous countries with sparse data, China and India, are projected above their latest survey readings (Table 6d). We cannot say whether the global total is more likely too high or too low; the uncertainty is better described by the intervals and the sensitivity analyses than by a direction. No 2027 median exceeds the highest value ever observed, and all but one of the 27 sensitivity variants met the pre-specified stability criteria; the exception, removal of the Eurobarometer offset, changed the total by −11.4%.

**Reliability for countries with few data.** Most country trajectories rest on borrowed information, so the key question is how well the model predicts a country it has not seen. When all data of a country were withheld, its observations were predicted with nominal 95% coverage and more accurately than by the regional median or by the GNV25 cell means. However, the intervals were wide (median 11.6 pp), and outside high-income countries they were too narrow (coverage 0.84). Allowing a larger between-country spread of saturation in these countries widened their intervals but raised coverage only to 0.88, so the problem lies less in the spread of saturation than in individual observations near zero or far above the expected level. A single survey markedly improves the estimate, especially within a few years of the survey. For these reasons we show country trajectories only for the 89 countries with at least one NVP observation and keep the 85 hypothetical trajectories for the supplement. Two results qualify the global total.

- Countries without any NVP data contribute 16% of the 2027 total (25 of 157 million), close to the 18% in GNV25. Most of the African countries among them lie outside the covariate range in which the model was checked. Their estimates rest on the assumption that they resemble countries with data with the same covariates (conditional MAR). A systematic shift of all of them by up to ±0.5 on the logit scale, comparable to the effect of a sales ban, changes the global total by −6% to +10% (147–173 million); the upward shift just reaches the 10% threshold (at δ = +0.48). The direction is more likely downward: in cross-validation the model over-predicted the least-monitored countries (one observation) by about 0.3 logit, which fits the view that countries start monitoring vaping once it is common. If the data are missing for this reason, our total is more likely an upper than a lower estimate. The totals for the African and Eastern Mediterranean regions are far more sensitive (±30–50% at δ = ±0.5).
- China's three low readings (0.5% in 2015, 0.7% in 2022 and 0.4% in 2024) hold the total down: without them the model would predict a level typical of countries with similar income and smoking prevalence, and the 2027 total would be 51% higher. This dependence exceeds the effect of any modelling assumption we varied. The 2024 survey confirmed the two earlier readings, but all three come from one survey series (the China Adult Tobacco Survey), so an independent Chinese source would still do more to narrow the global estimate than any refinement of the model. In the other direction, if China stayed at its 2024 level of 0.4% and India at its 2017 level of 0.02%, the 2027 total would be about 16 million (10%) lower (Table 6d).
- Japan's single record probably includes nicotine-free e-cigarettes. Its influence is small: without it, or with it halved, the total changes by −2% to +2%.

---

## 6. Limitations

1. **Comparability of indicators.** Definitions of current use vary between surveys (daily vs occasional use, recall periods, question wording, interview mode). They are treated as one quantity, and their differences are absorbed into τ² and, for Eurobarometer, into δ. Residual systematic differences between other survey families (for example online panels vs household interviews) are not modelled. Four NVP records with clearly different definitions or coverage (Japan 2017, Iceland 2018, Taiwan 2014, Greece 2017) were kept and flagged; excluding them changes the total by less than 0.5%.
2. **Smoking series taken from WHO.** The main ST trajectories are WHO's model estimates, so they inherit WHO's assumptions and any error common to all years of a country's WHO series; they are not an independent estimate of smoking. Our draws approximate WHO's uncertainty from its published intervals, with deviations fully correlated over time within a country and independent between countries. WHO does not publish its joint uncertainty, so both choices are approximations: the first makes intervals for change over time narrow (Table 18), and the second may make the interval for the global total too narrow if WHO's errors are correlated between countries. For 2026–2027, the WHO values are interpolated between its 2025 and 2030 projections.
3. **Smoothing model for 9 countries.** For the 9 countries without a WHO series, ST comes from the smoothing model, whose deviations from a linear logit trend are negligible (s_η ≈ 0.005) and whose intervals are too narrow when WHO values are treated as independent (Section 4.6). These countries hold about 1% of the population aged 15+, so the effect on totals is small.
4. **Sparse NVP data.** 85 countries (with most of the population of AFR, EMR and SEAR) have no NVP observation, and 36 have only one. Their trajectories are determined mainly by the covariate model for saturation and by the common curve shape. Regional totals for these regions have wide intervals (for example SEAR 2027: 12 million, 95% CrI 5–38 million), and point estimates for individual countries should be interpreted with caution.
   - *What validation shows.* Country-blocked cross-validation shows that such predictions are well calibrated in high-income countries (95% coverage 0.98). In other countries the intervals are too narrow (0.84; Table 6a), and a separate between-country SD of saturation for these countries did not correct this (0.88).
   - *What validation cannot test.* Most African countries lie outside the covariate range of the countries that inform the saturation level, and no African country has more than one NVP observation. Their trajectories are extrapolations that no validation based on the available data can check.
   - *Dependence on single surveys.* The global total also depends on a few surveys in populous countries: without China's three surveys, all from one series, the 2027 total would be 51% higher (Table 6b). India's level rests on one survey from 2017, before its 2019 sales ban; holding India at that level would lower the 2027 total by 6% (Table 6d).
   - *Reporting threshold.* Country trajectories are shown only for countries with at least one NVP observation; the 85 countries without data appear in the supplement and in the totals.
   - *Missing-data mechanism.* Estimates for countries without data assume conditional MAR, which the data cannot test. The global total changes by less than 10% for shifts of up to ±0.5 logit in these countries, but the totals for AFR and EMR depend on the assumption strongly (Table 14a).
5. **Early years of NVP diffusion.** Before about 2013–2015 there are almost no NVP observations. The early part of each trajectory, and the global series for 2004–2013, are a model-dependent reconstruction: they reflect the assumed logistic shape, the start years and the covariates more than direct measurement, and their intervals cover parameter uncertainty within that model, not uncertainty about the model itself. The figures for 2004–2007 in particular (1.9–10.6 million) should not be read as measured values. The start years themselves are estimates: NVP entered most markets informally, without a dated legal or commercial milestone, so the start years were reconstructed from dispersed, partly informal sources. An error of a year or two in a start year shifts the early part of that country's curve, but has little effect on recent years, which are anchored by observations or, for countries without data, by the predicted saturation level: shifting the start years of all 85 countries without data by ±2 years changes the 2027 total by −2.5% to +2.7%.
6. **Under-prediction of rapid growth.** As shown in hold-out validation, the model under-predicts abrupt increases in NVP use. Countries currently experiencing such increases (for example Czechia, Estonia, New Zealand) may reach higher prevalence in 2027 than projected. Conversely, countries without data and lower-income countries with a single observation were over-predicted in cross-validation, so the direction of the error in the global total is not known. Serbia, with the highest observation in the data (18.4%) and only three points, is the least stable country across variants (2027 median 11.0–21.9%).
7. **Eurobarometer reference scale.** In the 11 EU countries with only Eurobarometer data, the NVP level depends on the offset (median 2.1 pp lower in 2027 without it), and without the offset the global total is 11.4% lower, the only variant beyond the 10% threshold. Which instrument is closer to the true prevalence cannot be determined from these data.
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
13. **Convergence margin.** A small number of NVP trajectory cells have R-hat values of 1.01–1.02, slightly above the conventional 1.01 threshold. A refit with eight chains and a different seed showed that the effect on the reported results is negligible (median 0.04 pp; global total −1.0%).
14. **Scope of the credible intervals.** The intervals are conditional on the model structure and on the inputs treated as fixed (Section 3.7). They do not include the variation across sensitivity variants, uncertainty in the start years, legal status or population denominators, or departures from conditional MAR. The plausible range for the global NVP total is therefore wider than the 95% credible interval, by roughly the spread of Table 14 and Table 14a.
