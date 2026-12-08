# ------------------------------------------------------------------------------
# Input for the sensitivity analyses: standard error of the Eurobarometer
# offset
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Step 5 of the SitRep 2027 plan. 070 uses the prior N(-0.48, 0.15) for the
#   Eurobarometer offset; 040 reports only the point estimate, and 0.15 was
#   an approximation. Here the offset is re-estimated on the same 111 NVP
#   survey~survey pairs of 040 with a country bootstrap (2000 resamples),
#   giving its standard error.
#
#   (Until 2026-12-03 this script also re-estimated the ST tau2 on
#   2025-edition WHO values. That estimate became the main ST value and is
#   now computed in 040, variant who2025_values.)
#
#   Estimator (copied from 040, section 3): for a pair, d = logit_b - logit_a
#   ~ Normal(X gamma, v_a + v_b + 2 tau2), X = (dt, Eurobarometer contrast);
#   tau2 by profile maximum likelihood; intervals from a bootstrap over
#   countries.
#
# Inputs
#   tab/040-candidate_pairs.csv               040-between-source-variance.r
#   data/derived/between_source_variance.csv  040 (point estimate, check)
#
# Outputs
#   tab/090-eb_offset_bootstrap.csv      Eurobarometer offset: estimate,
#                                        bootstrap SE and 95% interval
#
# Dependencies: R package data.table.
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------------------------
path_pairs      <- "tab/040-candidate_pairs.csv"
path_tau2_main  <- "data/derived/between_source_variance.csv"
dir_tables      <- "tab"

n_bootstrap <- 2000L
seed        <- 20261202L       # same seed as 040

# ------------------------------------------------------------------------------
# 1. Estimator (identical to 040, section 3)
# ------------------------------------------------------------------------------
fit_tau2 <- function(d, v, X) {
  X <- as.matrix(X)
  keep <- apply(X, 2, function(col) any(col != 0))
  Xk <- X[, keep, drop = FALSE]
  gamma_given <- function(tau2) {
    if (ncol(Xk) == 0L) return(numeric(0))
    w <- 1 / (v + 2 * tau2)
    drop(solve(crossprod(Xk, w * Xk), crossprod(Xk, w * d)))
  }
  mean_given <- function(tau2) {
    if (ncol(Xk) == 0L) return(rep(0, length(d)))
    drop(Xk %*% gamma_given(tau2))
  }
  profile_nll <- function(log_tau2) {
    tau2 <- exp(log_tau2) - 1e-8
    -sum(dnorm(d, mean = mean_given(tau2), sd = sqrt(v + 2 * tau2), log = TRUE))
  }
  opt <- optimize(profile_nll, lower = log(1e-8), upper = log(100))
  tau2 <- max(exp(opt$minimum) - 1e-8, 0)
  gamma <- setNames(rep(NA_real_, ncol(X)), colnames(X))
  gamma[keep] <- gamma_given(tau2)
  list(tau2 = tau2, gamma = gamma)
}

# Point estimate and country bootstrap; returns tau2 and every gamma.
estimate_with_bootstrap <- function(pp, mean_terms) {
  est <- fit_tau2(pp$d, pp$v_pair, pp[, ..mean_terms])
  countries <- unique(pp$iso)
  by_country <- split(pp, by = "iso")
  boot <- rbindlist(lapply(seq_len(n_bootstrap), function(b) {
    draw <- rbindlist(by_country[sample(countries, replace = TRUE)])
    f <- fit_tau2(draw$d, draw$v_pair, draw[, ..mean_terms])
    as.data.table(as.list(c(tau2 = f$tau2, f$gamma)))
  }))
  list(est = est, boot = boot, n_pairs = nrow(pp), n_countries = length(countries))
}

# ------------------------------------------------------------------------------
# 2. Load and check
# ------------------------------------------------------------------------------
pairs <- fread(path_pairs)[status == "used"]
tau2_main <- fread(path_tau2_main)

nvp_pairs <- pairs[product == "NVP" & pair_class == "survey_vs_survey"]
stopifnot(nrow(nvp_pairs) == 111L, uniqueN(nvp_pairs$iso) == 26L)

# ------------------------------------------------------------------------------
# 3. Eurobarometer offset: bootstrap standard error
# ------------------------------------------------------------------------------
# Contrast as in 040: +1 if only record b is a Eurobarometer, -1 if only a.
nvp_pairs[, eb_contrast := (source_type_b == "eurobarometer") -
                           (source_type_a == "eurobarometer")]
set.seed(seed)
eb <- estimate_with_bootstrap(nvp_pairs[, .(iso, d, v_pair, dt, eb_contrast)],
                              c("dt", "eb_contrast"))
# Must reproduce 040 up to the rounding of the exported pair table.
stopifnot(abs(eb$est$gamma[["eb_contrast"]] -
                tau2_main[product == "NVP", eb_offset_logit]) < 1e-3)
eb_table <- data.table(
  n_pairs = eb$n_pairs, n_countries = eb$n_countries,
  n_pairs_with_eurobarometer = nvp_pairs[eb_contrast != 0, .N],
  n_countries_with_eurobarometer_pairs = nvp_pairs[eb_contrast != 0, uniqueN(iso)],
  eb_offset = eb$est$gamma[["eb_contrast"]],
  eb_offset_se_bootstrap = sd(eb$boot$eb_contrast),
  eb_offset_lo95 = quantile(eb$boot$eb_contrast, 0.025),
  eb_offset_hi95 = quantile(eb$boot$eb_contrast, 0.975),
  prior_sd_used_in_070 = 0.15
)
fwrite(eb_table, file.path(dir_tables, "090-eb_offset_bootstrap.csv"))
print(eb_table)
