#!/usr/bin/env Rscript
# Runs a method wrapper unchanged and adds its interval at other alphas
#
#   Rscript with_alpha_grid.R 0.005,0.01,... src/R/run_geolift.R <wrapper arguments>
#
# Everything a method needs for its interval at any alpha is computed anyway:
# the conformal p-values per effect value, the jackknife+ leave-one-day-out
# values, CausalImpact's posterior draws. This driver keeps them (with trace(),
# so the packages and the wrapper run as they are), applies the method's own
# rule at each alpha, and adds to the wrapper's output JSON
#   alpha_grid = list(alpha, lower, upper, significant)   (level scale)
# The wrapper's own result, at its --alpha, is not changed.

cli <- commandArgs(trailingOnly = TRUE)
grid_alphas <- as.numeric(strsplit(cli[1], ",")[[1]])
grid_wrapper <- cli[2]
grid_kept <- new.env()

grid_trace <- function(what, pkg, exit) {
  suppressMessages(trace(what, exit = exit, print = FALSE, where = asNamespace(pkg)))
}
if (basename(grid_wrapper) == "run_geolift.R") {
  # ConfIntervals(): `grid` = effect values tried, `pvalues` = their p-values
  invisible(grid_trace("ConfIntervals", "causewise", quote({
    k <- get("grid_kept", envir = globalenv())
    k$ascm <- augsynth
    if (method != "jackknife+") { k$effects <- grid; k$pvalues <- pvalues }
  })))
  # jack_dist[1:2, last, ] = leave-one-day-out estimates of the mean
  # counterfactual, plus and minus the held-out error; y1 = observed
  invisible(grid_trace("time_jackknife_plus", "causewise", quote({
    k <- get("grid_kept", envir = globalenv())
    k$plus <- jack_dist[1, dim(jack_dist)[2], ]; k$minus <- jack_dist[2, dim(jack_dist)[2], ]
    k$observed <- y1[length(y1)]
  })))
} else if (basename(grid_wrapper) == "run_causalimpact.R") {
  invisible(grid_trace("CompileSummaryTable", "CausalImpact", quote(
    assign("draws", rowMeans(y.repmat.post - y.samples.post), envir = get("grid_kept", envir = globalenv())))))
} else {
  stop("no alpha grid for ", grid_wrapper)
}

source(grid_wrapper, local = globalenv())

# ── Intervals at each alpha, by the rule the package uses ────
jackknife_ci <- function(a) {
  if (is.null(grid_kept$plus)) causewise:::time_jackknife_plus(grid_kept$ascm)   # the trace keeps its values
  c(grid_kept$observed - quantile(grid_kept$plus, 1 - a / 2, names = FALSE),
    grid_kept$observed - quantile(grid_kept$minus, a / 2, names = FALSE))
}
grid_ci <- function(a) {
  if (!is.null(grid_kept$draws)) return(quantile(grid_kept$draws, c(a / 2, 1 - a / 2), names = FALSE))
  if (is.null(grid_kept$pvalues)) return(jackknife_ci(a))
  keep <- grid_kept$effects[grid_kept$pvalues >= a]
  if (length(keep)) range(keep) else jackknife_ci(a)   # GeoLift's own fallback
}
# A problem here must not lose the wrapper's own result
tryCatch({
  grid_out <- fromJSON(output_file, simplifyVector = FALSE)
  if (identical(grid_out$status, "success")) {
    grid_bounds <- vapply(grid_alphas, grid_ci, numeric(2))
    grid_out$alpha_grid <- list(
      alpha = grid_alphas, lower = grid_bounds[1, ], upper = grid_bounds[2, ],
      significant = as.integer(grid_bounds[1, ] > 0 | grid_bounds[2, ] < 0))
    # The bounds are rounded like the wrapper's own; the rest is kept as read
    grid_out$alpha_grid$lower <- round(grid_out$alpha_grid$lower, 4)
    grid_out$alpha_grid$upper <- round(grid_out$alpha_grid$upper, 4)
    write(toJSON(grid_out, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), output_file)
  }
}, error = function(e) message("No alpha grid: ", conditionMessage(e)))
