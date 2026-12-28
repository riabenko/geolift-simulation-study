#!/usr/bin/env Rscript
# GeoLift with rescaled controls and a block placebo interval (tool: geolift_block_placebo_ar)
#
# CLI interface:
#   Rscript run_block_placebo.R --input panel.csv --output result.json \
#     --locations "City 3" --treatment_start 91 --treatment_end 105 \
#     --alpha 0.05 [--lib <R library>] [--seed N]
#
# Input CSV: long panel with columns geo, date (integer day), Y.
#
# GeoLift(method = "block_placebo") of the geoliftlocal package.
# Point estimate: the ASCM fit of the other GeoLift methods (Ridge, scm = TRUE,
# fixedeff = TRUE), after multiplying each control market so that its pre-period
# average equals the treated markets' (scale_controls). The treated markets stay
# as they are, so results keep their units. ATT = mean effect over the test days
# (per treated geo, per day).
# Interval: blocks of pre-period days are held out in turn (treated as a fake
# test period) and the model is refitted. Its daily errors on them, averaged per
# day over the blocks that contain the day, get an AR(1) model with an unknown
# level. That gives the standard error of the ATT for each autocorrelation from 0
# to 0.99; the interval averages over them, weighted by restricted likelihood,
# with a t distribution on pre-period days - 1.
# A block is as long as the test, but at most a sixth of the pre-period: 15
# days, and 5 in scenario A4 (30 pre-period days).
# Significance: CI excludes 0 (same rule as the other tools). The p-value is
# the matching one.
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
  library(geoliftlocal)
  library(jsonlite)
})

start_time <- proc.time()
result_json <- tryCatch({
  panel <- read.csv(input_file, stringsAsFactors = FALSE)
  panel <- panel[panel$date <= treatment_end, ]
  df <- data.frame(location = panel$geo, time = as.integer(panel$date), Y = panel$Y)
  gl <- suppressMessages(GeoLift(
    Y_id = "Y", data = df, locations = locations,
    treatment_start_time = treatment_start, treatment_end_time = treatment_end,
    alpha = alpha, model = "Ridge", ConfidenceIntervals = TRUE,
    method = "block_placebo", conformal_type = "block", stat_test = "Total",
    DailyConfidenceIntervals = FALSE, scale_controls = TRUE
  ))
  bp <- gl$block_placebo
  lo <- gl$inference$Lower.Conf.Int
  hi <- gl$inference$Upper.Conf.Int
  att <- gl$inference$ATT
  p_value <- gl$inference$pvalue

  post <- df$location %in% locations & df$time >= treatment_start
  avg_cf <- mean(df$Y[post]) - att

  list(
    status = "success",
    att_level = att, att_pct = att / avg_cf,
    ci_lower = lo / avg_cf, ci_upper = hi / avg_cf,
    ci_lower_level = lo, ci_upper_level = hi,
    p_value = p_value,
    significant = (lo > 0) || (hi < 0),
    diagnostics = list(ci_method = "block_placebo_ar1", block_length = bp$block_length,
                       autocorrelation = bp$autocorrelation,
                       avg_counterfactual = avg_cf,
                       package_version = as.character(packageVersion("geoliftlocal"))),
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
