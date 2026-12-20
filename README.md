# GNV27: national trends in tobacco smoking and nicotine vaping to 2027

This repository reconstructs annual country-level trajectories of the prevalence of
current **tobacco smoking (ST)** and current use of **nicotine vaping products (NVP)**
among people aged 15+. It covers 174 countries, from each country's NVP start year
to 2027. It also derives the national, panel-wide and world numbers of users.

The models are Bayesian hierarchical models written in Stan:

- **ST:** the main series are the WHO 2025-edition modelled estimates, with
  draws from their published intervals. Our own reconstruction (linear logit
  trends pooled within WHO regions, plus AR(1) deviations) is a sensitivity
  analysis and fills in the 9 countries that have no WHO series.
- **NVP:** a logistic diffusion curve from the national start year, plus
  stationary AR(1) deviations. The country saturation level depends on income,
  baseline smoking prevalence, legal status of NVP sales, region and country.
  Eurobarometer data get a systematic offset, estimated jointly with a weak prior.

Every observation's variance combines sampling variance with an empirically
estimated between-source variance. The models are validated on held-out final
observations; the NVP model is also validated by country-blocked
cross-validation and thinning to one observation (countries with no or one
survey). Twenty-seven sensitivity variants are fitted (22 NVP, 5 ST), plus a prior predictive simulation.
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
  posterior draws (`*.rds`), the sensitivity-analysis fits and the validation
  fits (`data/derived/validation/`).

## Pipeline

| Script | Step | Main outputs |
|---|---|---|
| `030-analysis-panel.r` | Build the analysis panel; classify sources; profiling tables | `data/derived/panel_*.csv`, `tab/030-*` |
| `035-who-st-estimates.r` | WHO modelled ST series (GHO) and 95% intervals from the WHO reports | `data/derived/st_who_*.csv`, `tab/035-*` |
| `040-between-source-variance.r` | Between-source variance (τ²) and Eurobarometer offset from source pairs | `data/derived/between_source_variance.csv`, `tab/040-*` |
| `050-country-covariates.r` | Country covariates and UN WPP population | `data/derived/country_covariates.csv`, `population_wpp.csv` |
| `060-trend-model-st.r` | ST trend model, 2000–2027 (sensitivity analysis since 2026-12-18) | `data/derived/st_model_trajectories.csv`, draws, `tab/060-*` |
| `065-st-who-trajectories.r` | Main ST series: WHO 2025 estimates with draws from their intervals; model 060 for the 9 countries without a WHO series | `data/derived/st_trajectories.csv`, draws, `tab/065-*` |
| `070-trend-model-nvp.r` | NVP trend model, start year–2027 | `data/derived/nvp_trajectories.csv`, draws, `tab/070-*` |
| `080-trajectories-2027.r` | 2027 prevalence, users 15+, plausibility checks, country figures | `tab/080-*`, `fig/080-*` |
| `090-sensitivity-inputs.r` | Bootstrap SE of the Eurobarometer offset | `tab/090-*` |
| `100-sensitivity-fits.r` | Fit all sensitivity variants of 060 and 070 | `data/derived/sensitivity/`, `tab/100-fit_log.csv` |
| `105-country-validation.r` | Validation for countries with few data: country-blocked CV, thinning to one observation, influence of large countries, covariate range (24 refits of 070) | `data/derived/validation/`, `tab/105-*`, `fig/105-*` |
| `110-sensitivity-comparison.r` | Compare variants with the main models against the stability criteria | `tab/110-*`, `fig/110-*` |
| `115-missing-data-sensitivity.r` | Missing-data mechanism (MNAR): shift of logit NVP in the 85 countries without data, totals and tipping points (no refit) | `tab/115-*`, `fig/115-*` |
| `120-trajectories-combined.r` | ST and NVP on one panel per country (linear and log scale); main pages for the 89 countries with NVP data, supplement pages (`120-supp_*`) for the 85 without | `fig/120-*` |
| `130-nvp-users-global.r` | NVP users 15+ in the 174 countries, from 2004 | `tab/130-*`, `fig/130-*` |
| `140-nvp-users-world.r` | NVP users 15+ scaled to the world population | `tab/140-*`, `fig/140-*` |
| `150-st-vs-who.r` | ST trajectories vs WHO 2025-edition estimates and projections | `tab/150-*` |
| `160-nvp-vs-previous-estimates.r` | World NVP users vs GNV25 and WHO 2025 estimates | `tab/160-*` |
| `170-change-decomposition.r` | Change in user numbers 2015→2027: population vs prevalence effect | `tab/170-*` |
| `175-gnv25-benchmark.r` | Model vs the GNV25 imputation method and simple benchmarks on the same validation sets | `tab/175-*` |
| `180-frechet-bounds.r` | Bounds on the combined prevalence of smoking and/or vaping (Fréchet), draw by draw | `tab/180-*` |
| `185-country-scenarios.r` | Alternative assumptions for China, India and Japan and their effect on the totals | `tab/185-*` |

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

Approximate runtimes on 8 cores: `060` a few minutes, `070` 10–20 minutes, `100`
2–2.5 hours (28 variants) and `105` about 2 hours. `100` skips variants that have already been fitted, so an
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
