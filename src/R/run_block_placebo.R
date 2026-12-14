#!/usr/bin/env Rscript
# Block placebo interval for GeoLift's ASCM fit (tool: geolift_block_placebo)
#
# CLI interface:
#   Rscript run_block_placebo.R --input panel.csv --output result.json \
#     --locations "City 3" --treatment_start 91 --treatment_end 105 \
#     --alpha 0.05 [--lib <R library>] [--seed N]
#
# Input CSV: long panel with columns geo, date (integer day), Y.
#
# Point estimate: the same ASCM fit GeoLift() makes (Ridge, scm = TRUE,
# fixedeff = TRUE), using the augsynth code built into causewise; ATT = mean
# effect over the test days (per treated geo, per day).
# Reference distribution: for every test-length block of the pre-period, refit
# with that block held out (moved to the end and treated as a fake test
# period) and record the mean placebo effect e_s. Unit fixed effects and the
# SCM/ridge weights do not depend on day order, so moving the block to the end
# is a pure hold-out.
# Interval: ATT +/- qt(1 - alpha/2, df) * RMS(e), with
#   df = floor(pre_days / L) - 1
# (the number of independent test-length stretches in the pre-period, minus
# 1). Needs df >= 2, i.e. at least 3 * L pre-period days; otherwise the tool
# reports an error (n/a), as in scenario A4 (30 pre-period days, L = 15).
# Significance: CI excludes 0 (same rule as the other tools). The p-value is
# the matching t test, 2 * (1 - pt(|ATT| / RMS(e), df)).
# Deterministic: --seed is accepted for a common interface but unused.

args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) > 0 && idx < length(args)) return(args[idx + 1])
  default
}

input_file <- parse_arg("--input")
output_file <- parse_arg("--output")
locations <- trimws(strsplit(parse_arg("--locations"), ",")[[1]])
treatment_start <- as.integer(parse_arg("--treatment_start", "91"))
treatment_end <- as.integer(parse_arg("--treatment_end", "105"))
alpha <- as.numeric(parse_arg("--alpha", "0.05"))
lib_dir <- parse_arg("--lib")

if (!is.null(lib_dir)) .libPaths(c(lib_dir, .libPaths()))
suppressPackageStartupMessages({
  library(causewise)
  library(jsonlite)
})

# causewise's ASCM fit (augsynth code built into causewise, not exported)
fit_att <- function(df, t_int, t_end) {
  m <- suppressMessages(causewise:::augsynth(
    Y ~ D, unit = location, time = time, data = df, t_int = t_int,
    progfunc = "Ridge", scm = TRUE, fixedeff = TRUE
  ))
  mean(predict(m, att = TRUE)[t_int:t_end])
}

start_time <- proc.time()
result_json <- tryCatch({
  panel <- read.csv(input_file, stringsAsFactors = FALSE)
  panel <- panel[panel$date <= treatment_end, ]
  ts <- treatment_start
  te <- treatment_end
  L <- te - ts + 1
  t0 <- ts - 1
  df_t <- floor(t0 / L) - 1
  if (df_t < 2) {
    stop(sprintf(paste0("block placebo needs at least 3 test-length stretches ",
                        "in the pre-period (%d pre days, L = %d, df = %d)"),
                 t0, L, df_t))
  }

  df <- data.frame(location = panel$geo, time = as.integer(panel$date),
                   Y = panel$Y, tr = panel$geo %in% locations)
  df$D <- as.integer(df$tr & df$time >= ts)
  att <- fit_att(df[, c("location", "time", "Y", "D")], ts, te)

  # Placebo effects: hold out each test-length block of the pre-period
  pre <- df[df$time <= t0, ]
  e <- vapply(seq_len(t0 - L + 1), function(s) {
    blk <- s:(s + L - 1)
    ord <- c(setdiff(seq_len(t0), blk), blk)   # held-out block moved to the end
    p <- pre
    p$time <- match(p$time, ord)
    p$D <- as.integer(p$tr & p$time > t0 - L)
    fit_att(p[, c("location", "time", "Y", "D")], t0 - L + 1, t0)
  }, numeric(1))

  rms <- sqrt(mean(e^2))
  half <- qt(1 - alpha / 2, df_t) * rms
  lo <- att - half
  hi <- att + half
  p_value <- 2 * (1 - pt(abs(att) / rms, df_t))

  post <- df$tr & df$time >= ts
  avg_cf <- mean(df$Y[post]) - att

  list(
    status = "success",
    att_level = att, att_pct = att / avg_cf,
    ci_lower = lo / avg_cf, ci_upper = hi / avg_cf,
    ci_lower_level = lo, ci_upper_level = hi,
    p_value = p_value,
    significant = (lo > 0) || (hi < 0),
    diagnostics = list(ci_method = "block_placebo", B = length(e), df = df_t,
                       placebo_rms = rms, placebo_mean = mean(e),
                       avg_counterfactual = avg_cf,
                       package_version = as.character(packageVersion("causewise"))),
    runtime_seconds = as.numeric((proc.time() - start_time)["elapsed"])
  )
}, error = function(e) {
  list(status = "error", error_message = conditionMessage(e),
       att_level = NA, att_pct = NA, ci_lower = NA, ci_upper = NA,
       significant = FALSE, diagnostics = list(),
       runtime_seconds = as.numeric((proc.time() - start_time)["elapsed"]))
})

write(toJSON(result_json, auto_unbox = TRUE, pretty = TRUE, na = "null", digits = NA),
      output_file)
cat("Block placebo result written to", output_file, "\n")
