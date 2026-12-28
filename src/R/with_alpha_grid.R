#!/usr/bin/env Rscript
# Runs a method wrapper unchanged and adds its interval at other alphas
#
#   Rscript with_alpha_grid.R 0.005,0.01,... src/R/run_geolift.R <wrapper arguments>
#
# Everything a method needs for its interval at any alpha is computed anyway:
# the conformal p-values per effect value, the jackknife+ leave-one-day-out
# values, CausalImpact's posterior draws, block placebo's error model. This driver keeps them (with trace(),
# so the packages and the wrapper run as they are), applies the method's own
# rule at each alpha, and adds to the wrapper's output JSON
#   alpha_grid = list(alpha, lower, upper, significant)   (level scale)
# The wrapper's own result, at its --alpha, is not changed.

cli <- commandArgs(trailingOnly = TRUE)
grid_alphas <- as.numeric(strsplit(cli[1], ",")[[1]])
grid_wrapper <- cli[2]
grid_kept <- new.env()

WIDE_LIMIT <- 50   # as in geoliftlocal: EXTENDED_SEARCH_LIMIT

# The search for the interval's ends beyond GeoLift's grid of effects, 6 RMS (root
# mean square of the daily effects) around the estimate. On a side where the
# outermost effect is not rejected at some alpha, it goes on until an effect is.
# The steps keep the resolution that the grid has at its edge. An end is -Inf or
# Inf if an effect WIDE_LIMIT RMS away is still not rejected.
# effects, pvalues: GeoLift's 0 and its increasing grid; p_at(): p-value of an effect
wide_search <- function(effects, pvalues, centre, rms, alphas, p_at) {
  # The iid p-values are random: leave the random numbers as GeoLift would
  if (exists(".Random.seed", globalenv())) {
    seed <- get(".Random.seed", globalenv())
    on.exit(assign(".Random.seed", seed, globalenv()))
  }
  n <- length(effects)
  growth <- 1 + (effects[3] - effects[2]) / (6 * rms)
  for (side in c(-1, 1)) {
    last <- pvalues[if (side < 0) 2 else n]     # smallest p-value from GeoLift's edge outwards
    if (!any(alphas <= last)) next
    limit <- p_at(centre + side * WIDE_LIMIT * rms)
    # Alphas with an end between GeoLift's edge and the limit
    ends <- alphas[alphas <= last & alphas > limit]
    distance <- 6 * growth
    while (length(ends) && last >= min(ends) && distance < WIDE_LIMIT) {
      # An effect beyond a rejected one doesn't count, hence the running minimum
      last <- min(last, p_at(centre + side * distance * rms))
      effects <- c(effects, centre + side * distance * rms)
      pvalues <- c(pvalues, last)
      distance <- distance * growth
    }
    effects <- c(effects, side * Inf)
    pvalues <- c(pvalues, min(last, limit))
  }
  list(effects = effects, pvalues = pvalues)
}

grid_trace <- function(what, pkg, exit) {
  suppressMessages(trace(what, exit = exit, print = FALSE, where = asNamespace(pkg)))
}
if (basename(grid_wrapper) == "run_geolift.R") {
  # geoliftlocal goes on searching for an end of the interval at the wrapper's
  # alpha only. Here it goes on for every alpha, in one search.
  local({
    lib <- cli[which(cli == "--lib") + 1]
    ns <- loadNamespace("geoliftlocal", lib.loc = if (length(lib)) lib)
    stopifnot(identical(names(formals(get("extend_search", ns))),
                        c("effects", "pvalues", "centre", "rms", "alpha", "p_at", "sides")))
    f <- function(effects, pvalues, centre, rms, alpha, p_at, sides) {
      get("wide_search", globalenv())(effects, pvalues, centre, rms, c(alpha, get("grid_alphas", globalenv())), p_at)
    }
    unlockBinding("extend_search", ns)
    assign("extend_search", f, envir = ns)
    lockBinding("extend_search", ns)
  })
  # ConfIntervals(): `grid` = effect values tried, `pvalues` = their p-values
  invisible(grid_trace("ConfIntervals", "geoliftlocal", quote({
    k <- get("grid_kept", envir = globalenv())
    k$ascm <- augsynth
    if (method != "jackknife+") { k$effects <- grid; k$pvalues <- pvalues }
  })))
  # jack_dist[1:2, last, ] = leave-one-day-out estimates of the mean
  # counterfactual, plus and minus the held-out error; y1 = observed
  invisible(grid_trace("time_jackknife_plus", "geoliftlocal", quote({
    k <- get("grid_kept", envir = globalenv())
    k$plus <- jack_dist[1, dim(jack_dist)[2], ]; k$minus <- jack_dist[2, dim(jack_dist)[2], ]
    k$observed <- y1[length(y1)]
  })))
} else if (basename(grid_wrapper) == "run_causalimpact.R") {
  invisible(grid_trace("CompileSummaryTable", "CausalImpact", quote(
    assign("draws", rowMeans(y.repmat.post - y.samples.post), envir = get("grid_kept", envir = globalenv())))))
} else if (basename(grid_wrapper) != "run_block_placebo.R") {   # that one returns its error model
  stop("no alpha grid for ", grid_wrapper)
}

source(grid_wrapper, local = globalenv())

# ── Intervals at each alpha, by the rule the package uses ────
jackknife_ci <- function(a) {
  if (is.null(grid_kept$plus)) geoliftlocal:::time_jackknife_plus(grid_kept$ascm)   # the trace keeps its values
  c(grid_kept$observed - quantile(grid_kept$plus, 1 - a / 2, names = FALSE),
    grid_kept$observed - quantile(grid_kept$minus, a / 2, names = FALSE))
}
grid_ci <- function(a) {
  if (basename(grid_wrapper) == "run_block_placebo.R") return(att + c(-1, 1) * geoliftlocal:::ar1_half_width(bp, a / 2))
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
    # An end the data don't limit (-Inf or Inf): JSON has no infinity
    open_as_text <- function(x) lapply(x, function(v) if (is.infinite(v)) as.character(v) else v)
    grid_out$alpha_grid$lower <- open_as_text(grid_out$alpha_grid$lower)
    grid_out$alpha_grid$upper <- open_as_text(grid_out$alpha_grid$upper)
    write(toJSON(grid_out, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), output_file)
  }
}, error = function(e) message("No alpha grid: ", conditionMessage(e)))
