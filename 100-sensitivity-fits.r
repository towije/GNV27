# ------------------------------------------------------------------------------
# Sensitivity analyses: fit the model variants
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   Step 5 of the SitRep 2027 plan. Runs every sensitivity variant of the ST
#   (060) and NVP (070) trend models by calling the model scripts with
#   `variant=<name>`. The variants are defined (and documented) in section 0a
#   of each model script; each changes one assumption of the main model.
#   Two variants run at the same time (each uses 4 cores; chains8 uses 8).
#   A variant whose trajectory file already exists is skipped unless
#   refresh_fits is TRUE, so an interrupted run can be resumed.
#
# Inputs
#   060-trend-model-st.r, 070-trend-model-nvp.r and their inputs
#
# Outputs (written by the model scripts, in data/derived/sensitivity/)
#   <product>_<variant>_trajectories.csv, _trajectory_draws.rds
#   <product>_<variant>-diagnostics.csv, -parameters.csv, ...
#   logs/<product>_<variant>.log    console output of each run
#   tab/100-fit_log.csv             status and run time of every variant
#
# Dependencies: R packages data.table, parallel; CmdStan.
#   Runtime: about 2-2.5 hours on 8 cores (28 variants since 2026-12-18).
# ------------------------------------------------------------------------------
rm(list = ls())
library(data.table)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 0. Parameters
# ------------------------------------------------------------------------------
dir_sensitivity <- "data/derived/sensitivity"
dir_logs <- file.path(dir_sensitivity, "logs")
dir.create(dir_logs, showWarnings = FALSE, recursive = TRUE)
refresh_fits <- FALSE
parallel_runs <- 2L

# Variants: those with a validation refit (longer) first. Added 2026-12-18
# (reviewer comments 4-6): eb_*, nonmono (validation refit), excl_def_uncertain,
# prior_*, start_*_nodata, prior_predictive (NVP); who_var_inflate, who_thin5 (ST).
jobs <- rbind(
  data.table(product = "nvp", variant = c("no_legal", "no_eb_offset", "shape_free",
                                          "persistent_dev", "ksd_income",
                                          "eb_informative", "eb_off_tau2main",
                                          "eb_on_tau2wide", "nonmono")),
  data.table(product = "nvp", variant = c("chains8", "gompertz", "neff_x0.5", "neff_x2",
                                          "excl_def_uncertain",
                                          "prior_k_lo", "prior_k_hi", "prior_r_lo",
                                          "prior_r_hi", "prior_mid_early", "prior_mid_late",
                                          "start_m2_nodata", "start_p2_nodata",
                                          "prior_predictive")),
  data.table(product = "st", variant = c("tau2_original", "neff_x0.5", "neff_x2",
                                         "who_var_inflate", "who_thin5"))
)
jobs[, script := fifelse(product == "st", "060-trend-model-st.r", "070-trend-model-nvp.r")]
jobs[, output := file.path(dir_sensitivity, sprintf("%s_%s_trajectories.csv", product, variant))]
jobs[, log := file.path(dir_logs, sprintf("%s_%s.log", product, variant))]

# ------------------------------------------------------------------------------
# 1. Run
# ------------------------------------------------------------------------------
run_job <- function(i) {
  j <- jobs[i]
  if (!refresh_fits && file.exists(j$output)) {
    return(data.table(product = j$product, variant = j$variant, status = "skipped (exists)",
                      minutes = NA_real_))
  }
  t0 <- Sys.time()
  status <- system2("Rscript", c(j$script, paste0("variant=", j$variant)),
                    stdout = j$log, stderr = j$log)
  data.table(product = j$product, variant = j$variant,
             status = if (identical(as.integer(status), 0L) && file.exists(j$output))
                        "ok" else paste("failed, see", j$log),
             minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}
fit_log <- rbindlist(parallel::mclapply(seq_len(nrow(jobs)), run_job,
                                        mc.cores = parallel_runs, mc.preschedule = FALSE))
fit_log[, finished := format(Sys.time(), "%Y-%m-%d %H:%M")]
fwrite(fit_log, "tab/100-fit_log.csv")
print(fit_log)
if (any(grepl("failed", fit_log$status))) stop("Some variants failed: see tab/100-fit_log.csv")
