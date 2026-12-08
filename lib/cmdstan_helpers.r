# ------------------------------------------------------------------------------
# Helper functions: run CmdStan directly from R (no cmdstanr / rstan needed)
# Created by: Tomasz Jerzyński
# Date: 2026-12-03
#
# Purpose
#   The trend models (060, 070) are Bayesian hierarchical models written in
#   Stan. CmdStan is installed locally (~/.cmdstan); the R interfaces
#   (cmdstanr, rstan) are not. These helpers compile a .stan file with
#   CmdStan's make, write the data as JSON, run the chains in parallel,
#   read the draws back into data.table and compute convergence diagnostics
#   with CmdStan's stansummary.
#
# Sourced by: 060-trend-model-st.r, 070-trend-model-nvp.r
# Dependencies: R packages data.table, jsonlite, parallel; CmdStan >= 2.33.
#   The CmdStan location is taken from the environment variable CMDSTAN, or
#   the newest ~/.cmdstan/cmdstan-* folder.
# ------------------------------------------------------------------------------

# Locate the CmdStan installation.
cmdstan_home <- function() {
  env <- Sys.getenv("CMDSTAN", "")
  if (nzchar(env)) return(normalizePath(env))
  cands <- sort(Sys.glob(path.expand("~/.cmdstan/cmdstan-*")), decreasing = TRUE)
  if (!length(cands)) stop("CmdStan not found: set the CMDSTAN environment variable.")
  normalizePath(cands[1])
}

# Compile a .stan file into an executable next to it. Recompiles only when the
# .stan file is newer than the executable, so reruns are fast.
compile_stan <- function(stan_file) {
  stan_file <- normalizePath(stan_file)
  exe <- sub("\\.stan$", "", stan_file)
  if (file.exists(exe) && file.mtime(exe) >= file.mtime(stan_file)) return(exe)
  message("Compiling ", basename(stan_file), " ...")
  out <- system2("make", c("-C", cmdstan_home(), exe), stdout = TRUE, stderr = TRUE)
  if (!file.exists(exe)) {
    cat(out, sep = "\n")
    stop("Compilation failed: ", stan_file)
  }
  exe
}

# Write the data list as CmdStan JSON. Scalars must be wrapped in
# jsonlite::unbox() by the caller; everything else is written as an array
# (a length-1 vector stays an array, as Stan expects for vector[1]).
# Matrices are written row by row, which is the layout Stan expects.
write_stan_json <- function(data_list, path) {
  jsonlite::write_json(data_list, path, auto_unbox = FALSE, digits = NA,
                       matrix = "rowmajor")
  invisible(path)
}

# Run `chains` chains in parallel (one process each) and return the paths of
# the output CSV files. Each chain gets seed and chain id, so results are
# reproducible. Raw output goes to out_dir (temporary, not in Dropbox).
run_stan <- function(exe, data_list, out_dir, chains = 4L, iter_warmup = 1000L,
                     iter_sampling = 1000L, thin = 1L, seed = 20261203L,
                     adapt_delta = 0.9, max_depth = 10L, tag = "fit") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  data_file <- file.path(out_dir, paste0(tag, "-data.json"))
  write_stan_json(data_list, data_file)
  run_chain <- function(ch) {
    out_csv <- file.path(out_dir, sprintf("%s-chain%d.csv", tag, ch))
    log_txt <- file.path(out_dir, sprintf("%s-chain%d.log", tag, ch))
    args <- c("method=sample",
              sprintf("num_warmup=%d", iter_warmup),
              sprintf("num_samples=%d", iter_sampling),
              sprintf("thin=%d", thin),
              "adapt", sprintf("delta=%s", adapt_delta),
              "algorithm=hmc", "engine=nuts", sprintf("max_depth=%d", max_depth),
              sprintf("id=%d", ch),
              "data", sprintf("file=%s", data_file),
              "random", sprintf("seed=%d", seed),
              "output", sprintf("file=%s", out_csv), "sig_figs=6")
    status <- system2(exe, args, stdout = log_txt, stderr = log_txt)
    if (!identical(as.integer(status), 0L) || !file.exists(out_csv)) {
      stop("Chain ", ch, " failed; see ", log_txt)
    }
    out_csv
  }
  t0 <- Sys.time()
  files <- unlist(parallel::mclapply(seq_len(chains), run_chain, mc.cores = chains))
  message(sprintf("%s: %d chains finished in %.1f min", tag, chains,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  files
}

# Read the draws of all chains into one data.table (comment lines removed).
# `columns` (regular expression) limits the columns read, to save memory.
read_draws <- function(files, columns = NULL) {
  rbindlist(lapply(seq_along(files), function(i) {
    hdr <- names(fread(cmd = sprintf("grep -v '^#' '%s' | head -1", files[i])))
    keep <- if (is.null(columns)) hdr else
      union(c("lp__", "divergent__", "treedepth__", "energy__"),
            grep(columns, hdr, value = TRUE))
    d <- fread(cmd = sprintf("grep -v '^#' '%s'", files[i]), select = keep)
    d[, .chain := i]
    d[, .draw := seq_len(.N)]
    d
  }))
}

# Convergence diagnostics: R-hat and effective sample sizes for every
# parameter (stansummary, rank-normalised split R-hat), plus sampler
# diagnostics (divergences, max tree depth hits, E-BFMI per chain).
# max_rhat / min_ess_* cover all quantities; *_substantive exclude the raw
# standard-normal innovations (names starting with "z_"), which are
# thousands of nuisance parameters: with several thousand of them a few
# R-hat values just above 1.01 are expected by chance, while the quantities
# reported (hyperparameters, country parameters, trajectories p) are judged
# on the substantive columns.
diagnose_fit <- function(files, max_depth = 10L) {
  sum_csv <- tempfile(fileext = ".csv")
  system2(file.path(cmdstan_home(), "bin", "stansummary"),
          c(sprintf("--csv_filename=%s", sum_csv), files),
          stdout = FALSE, stderr = FALSE)
  s <- fread(cmd = sprintf("grep -v '^#' '%s'", sum_csv))
  setnames(s, 1, "name")
  # Use the same naming as the draw columns: a[1,2] -> a.1.2
  s[, name := gsub("\\]", "", gsub("[\\[,]", ".", name))]
  s <- s[!grepl("__$", name)]
  sampler <- read_draws(files, columns = "^$")
  ebfmi <- sampler[, .(ebfmi = sum(diff(energy__)^2) / sum((energy__ - mean(energy__))^2)),
                   by = .chain]
  list(
    summary = s,
    overview = data.table(
      n_draws        = nrow(sampler),
      divergences    = sum(sampler$divergent__),
      treedepth_hits = sum(sampler$treedepth__ >= max_depth),
      min_ebfmi      = min(ebfmi$ebfmi),
      max_rhat       = max(s$R_hat, na.rm = TRUE),
      min_ess_bulk   = min(s$ESS_bulk, na.rm = TRUE),
      min_ess_tail   = min(s$ESS_tail, na.rm = TRUE),
      worst_param    = s[which.max(R_hat), name],
      max_rhat_substantive     = max(s[!grepl("^z_", name), R_hat], na.rm = TRUE),
      min_ess_bulk_substantive = min(s[!grepl("^z_", name), ESS_bulk], na.rm = TRUE),
      min_ess_tail_substantive = min(s[!grepl("^z_", name), ESS_tail], na.rm = TRUE),
      worst_param_substantive  = s[!grepl("^z_", name)][which.max(R_hat), name]
    )
  )
}

# Turn draws of a Stan matrix p[i,j] (columns "p.i.j") into a long
# data.table with columns .draw_id, i, j, value.
draws_matrix_long <- function(draws, par) {
  cols <- grep(sprintf("^%s\\.[0-9]+\\.[0-9]+$", par), names(draws), value = TRUE)
  long <- melt(draws[, c(".chain", ".draw", cols), with = FALSE],
               id.vars = c(".chain", ".draw"), variable.name = "par",
               value.name = "value", variable.factor = FALSE)
  idx <- tstrsplit(long$par, ".", fixed = TRUE)
  long[, `:=`(i = as.integer(idx[[2]]), j = as.integer(idx[[3]]), par = NULL)]
  long[, .draw_id := (.chain - 1L) * max(.draw) + .draw]
  long[, c(".chain", ".draw") := NULL]
  long[]
}
