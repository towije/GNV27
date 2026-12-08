# GNV27: national trends in tobacco smoking and nicotine vaping to 2027

This repository reconstructs annual country-level trajectories of the prevalence of
current **tobacco smoking (ST)** and current use of **nicotine vaping products (NVP)**
among people aged 15+. It covers 174 countries, from each country's NVP start year
to 2027. It also derives the national, panel-wide and world numbers of users.

The models are Bayesian hierarchical models written in Stan:

- **ST:** linear logit trends with correlated country intercepts and slopes,
  pooled within WHO regions, plus stationary AR(1) deviations. WHO modelled
  estimates are harmonised to the 2025 edition.
- **NVP:** a logistic diffusion curve from the national start year, plus
  stationary AR(1) deviations. The country saturation level depends on income,
  baseline smoking prevalence, legal status of NVP sales, region and country.
  Eurobarometer data get an estimated systematic offset.

Every observation's variance combines sampling variance with an empirically
estimated between-source variance. The models are validated on held-out final
observations, and eleven pre-specified sensitivity analyses are run.
The full methods and results are in
[`manuscript/GNV27_ST_NVP_trends_to_2027.md`](manuscript/GNV27_ST_NVP_trends_to_2027.md).

Author: Tomasz Jerzyński. Prevalence data: Global State of Tobacco Harm Reduction (GSTHR).

## Repository structure

| Path | Contents |
|---|---|
| `030-…170-*.r` | Analysis scripts; the numeric prefix is the execution order |
| `lib/cmdstan_helpers.r` | Runs CmdStan directly from R (compile, sample, read draws, diagnostics) |
| `stan/` | Stan models: `060-st_trend.stan`, `070-nvp_trend.stan` |
| `data/` | Input data (see below) |
| `tab/` | Output tables (CSV), prefixed with the script that writes them |
| `fig/` | Output figures (PNG), prefixed with the script that writes them |
| `manuscript/` | Methods and results report |

### Input data

| File | Contents |
|---|---|
| `data/TS+NVP_prv-filled.csv` | Prevalence records for ST and NVP (GSTHR panel), with minimum respondent age |
| `data/start_dt.csv` | NVP start year per country |
| `data/NVP-salelaw.csv` | Legal status of NVP sales (GSTHR) |
| `data/vaping_nicotine_240412_M.csv` | UN Comtrade imports of NVP, HS 2404.12, 2022–2025 (extracted with NIPROX) |
| `!arch.zip` | Same-year duplicate records removed from the panel (`TS+NVP_prv_dup_removed.csv`) and the raw prevalence file with their comments (`TS+NVP_prv.csv`). Read by `030`; the duplicates are used to estimate between-source variance in `040` |

Some data are not tracked and are created when the pipeline runs:

- `data/external/`: downloads cached on first run. These are WHO GHO, World Bank
  WDI, IMF WEO, UN WPP 2024, and the WHO trends reports (PDF). Each file is saved
  with a `.source.txt` note recording its URL and download date.
- `data/derived/`: intermediate data passed between scripts, including the
  posterior draws (`*.rds`) and the sensitivity-analysis fits.

## Pipeline

| Script | Step | Main outputs |
|---|---|---|
| `030-analysis-panel.r` | Build the analysis panel; classify sources; profiling tables | `data/derived/panel_*.csv`, `tab/030-*` |
| `035-who-st-estimates.r` | WHO modelled ST series (GHO) and 95% intervals from the WHO reports | `data/derived/st_who_*.csv`, `tab/035-*` |
| `040-between-source-variance.r` | Between-source variance (τ²) and Eurobarometer offset from source pairs | `data/derived/between_source_variance.csv`, `tab/040-*` |
| `050-country-covariates.r` | Country covariates and UN WPP population | `data/derived/country_covariates.csv`, `population_wpp.csv` |
| `060-trend-model-st.r` | ST trend model, 2000–2027 | `data/derived/st_trajectories.csv`, draws, `tab/060-*` |
| `070-trend-model-nvp.r` | NVP trend model, start year–2027 | `data/derived/nvp_trajectories.csv`, draws, `tab/070-*` |
| `080-trajectories-2027.r` | 2027 prevalence, users 15+, plausibility checks, country figures | `tab/080-*`, `fig/080-*` |
| `090-sensitivity-inputs.r` | Bootstrap SE of the Eurobarometer offset | `tab/090-*` |
| `100-sensitivity-fits.r` | Fit all sensitivity variants of 060 and 070 | `data/derived/sensitivity/`, `tab/100-fit_log.csv` |
| `110-sensitivity-comparison.r` | Compare variants with the main models against the stability criteria | `tab/110-*`, `fig/110-*` |
| `120-trajectories-combined.r` | ST and NVP on one panel per country (linear and log scale) | `fig/120-*` |
| `130-nvp-users-global.r` | NVP users 15+ in the 174 countries, from 2004 | `tab/130-*`, `fig/130-*` |
| `140-nvp-users-world.r` | NVP users 15+ scaled to the world population | `tab/140-*`, `fig/140-*` |
| `150-st-vs-who.r` | ST trajectories vs WHO 2025-edition estimates and projections | `tab/150-*` |
| `160-nvp-vs-previous-estimates.r` | World NVP users vs GNV25 and WHO 2025 estimates | `tab/160-*` |
| `170-change-decomposition.r` | Change in user numbers 2015→2027: population vs prevalence effect | `tab/170-*` |

Each script's opening comment block lists its inputs, outputs, dependencies and
the methodological decisions it implements.

## Requirements

- **R** (developed with R 4.6) and the packages `data.table`, `ggplot2`, `jsonlite`,
  `countrycode`, `WDI` and `R.utils`. The `parallel` package ships with R.
- **CmdStan** (developed with 2.38). It is called directly, so `cmdstanr` and
  `rstan` are not needed. It is found through the `CMDSTAN` environment variable,
  or else the newest `~/.cmdstan/cmdstan-*` folder. The models compile on first
  use, and the executables are written to `stan/` (not tracked).
- **pdftotext** (poppler), used by `035` to read tables from the WHO reports.
- Internet access on the first run (`035`, `050`, `140`).

## Running

Run the scripts from the repository root, in numeric order:

```sh
for f in 0[3-9]*.r 1[0-7]*.r; do Rscript "$f" || break; done
```

Approximate runtimes: `060` a few minutes, `070` 10–20 minutes, and `100` 40–60
minutes on 8 cores. `100` skips variants that have already been fitted, so an
interrupted run can be resumed. Every procedure that uses random numbers sets
a seed.

## License

- **Code** (R scripts, `lib/`, `stan/`): MIT License, see [`LICENSE`](LICENSE).
- **Results and text** (`tab/`, `fig/`, `manuscript/`): [Creative Commons Attribution 4.0
  International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
- **Input data** (`data/`, `!arch.zip`): not covered by the licenses above. These files
  remain subject to the terms of their original sources: the Global State of Tobacco
  Harm Reduction project (prevalence records, NVP start years, legal status) and
  UN Comtrade (trade data). Please cite those sources when you reuse the data.
