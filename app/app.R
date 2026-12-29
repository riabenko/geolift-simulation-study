# GeoLift simulation study: Shiny app
#
# Start from the study root:   Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'
#
# Generates panels with src/R/generate_panels.R, runs the methods with
# src/python/run_tools.py, shows progress, then power curves (share of datasets
# with a significant effect at each lift), coverage and interval widths.
#
# Lifts. Each scenario has N datasets at every lift of the chosen range. The
# dataset of iteration i is the same at every lift apart from the lift itself.
# Lift 0 has the label "null" in the files, any other lift "effect".
#
# Storage. The folders depend on the parameter values, so each set of settings
# keeps its own runs and going back to earlier settings finds them again:
#   data/<scenario>_<hash of its data settings>/   params.json
#     null/panels/...              datasets at lift 0
#     lift_<percent>/panels/...    datasets at another lift
#     <either>/results/<method>_<hash of its settings>.jsonl  + params.json
# Every panel and fit is seeded by its scenario and iteration only, so the
# number of datasets N is not part of the path: the app uses iterations 1..N,
# and a larger N adds only the missing ones.
#
# Alpha. Results are fitted at the alpha in config/tools.yaml (0.05). TBR
# and synthdid intervals are estimate +/- quantile * scale, so any other alpha
# is computed from those results. For the other methods every fit
# also stores its interval at 60 alphas (0.005 to 0.3) in
#   <either>/results/<method>_<hash>_alphas.csv
# so a fit is needed at most once more, whatever alpha is chosen later.

suppressPackageStartupMessages({
  library(shiny)
  library(processx)
  library(jsonlite)
  library(ggplot2)
})

# ── Paths ──────────────────────────────────────────────────────────────
ROOT <- Sys.getenv("GEOSIM_ROOT", "")
if (!nzchar(ROOT)) {
  ROOT <- if (file.exists("../src/R/generate_panels.R")) ".." else "."
}
ROOT <- normalizePath(ROOT)
stopifnot(file.exists(file.path(ROOT, "src/R/generate_panels.R")))
PYTHON <- Sys.getenv("GEOSIM_PYTHON", file.path(ROOT, ".venv/bin/python"))
if (!file.exists(PYTHON)) PYTHON <- Sys.which("python3")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
# Optional project R library, used by the
# Rscript processes that run_tools.py starts.
if (dir.exists(file.path(ROOT, ".r-lib")))
  Sys.setenv(R_LIBS = paste(c(normalizePath(file.path(ROOT, ".r-lib")),
                              Sys.getenv("R_LIBS")[nzchar(Sys.getenv("R_LIBS"))]), collapse = .Platform$path.sep))
# Import src.python from this checkout, even when .venv is shared with another
# one that was installed into it with `pip install -e .`
Sys.setenv(PYTHONPATH = paste(c(ROOT, Sys.getenv("PYTHONPATH")[nzchar(Sys.getenv("PYTHONPATH"))]),
                              collapse = .Platform$path.sep))
DATA <- Sys.getenv("GEOSIM_DATA", file.path(ROOT, "data"))
# Where "Save to results folder" puts the charts and tables
RESULTS <- Sys.getenv("GEOSIM_RESULTS", file.path(ROOT, "results"))
CONFIG <- Sys.getenv("GEOSIM_CONFIG", file.path(ROOT, "config/tools.yaml"))
EQUIVALENT <- file.path(ROOT, "app/equivalent_settings.json")
# Seeds are master + scenario * 10000 + iteration: beyond this, one scenario
# would reuse the next one's seeds.
MAX_N <- 9999L

# ── Study constants ────────────────────────────────────────────────────
SCEN <- data.frame(
  id = c("A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9"),
  label = c("A1 · Textbook", "A2 · Outlier (5x)", "A3 · Small donor pool",
            "A4 · Short pre-period", "A5 · Varying trends", "A6 · Strong autocorrelation",
            "A7 · 5 test, 20 control", "A8 · 20 test, 20 control", "A9 · 20 test, 5 control"),
  short = c("A1 · Textbook", "A2 · Outlier", "A3 · Small pool",
            "A4 · Short pre", "A5 · Varying trends", "A6 · Autocorrelation",
            "A7 · 5 test, 20 control", "A8 · 20 test, 20 control", "A9 · 20 test, 5 control"),
  treated = c(1, 1, 1, 1, 1, 1, 5, 20, 20), controls = c(20, 20, 9, 20, 20, 20, 20, 20, 5),
  pre = c(90, 90, 90, 30, 90, 90, 90, 90, 90), post = 15,
  stringsAsFactors = FALSE)

# key = checkbox value, tool = "tool" field in results.jsonl (and the name
# run_tools.py --tools takes), short = name in the stored-results dialog
METH <- data.frame(
  key = c("bc", "iid", "jk", "bpa", "ci", "cpy", "tbr", "sdid"),
  label = c("GeoLift · block conformal", "GeoLift · iid conformal",
            "GeoLift · jackknife+", "GeoLift · block placebo",
            "CausalImpact", "CausalPy", "TBR (Matched Markets)", "Synthetic difference-in-differences"),
  short = c("block conformal", "iid conformal", "jackknife+", "block placebo",
            "CausalImpact", "CausalPy", "TBR", "synthetic difference-in-differences"),
  tool = c("geolift", "geolift_iid", "geolift_jackknife", "geolift_block_placebo_ar",
           "causalimpact", "causalpy", "google_mm", "synthdid"),
  stringsAsFactors = FALSE)

# Colours in the charts
METHOD_COLOURS <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"), METH$label)

# The GeoLift methods need the R package geoliftlocal. Without it they are left
# out, and the Methods panel says why. Checked by loading it in a new R process,
# which finds the same libraries as the fits.
GEOLIFT_MISSING <- processx::run(RSCRIPT, c("-e", "quit(status = !requireNamespace('geoliftlocal', quietly = TRUE))"),
                                 wd = ROOT, error_on_status = FALSE)$status != 0
if (GEOLIFT_MISSING) METH <- METH[!startsWith(METH$tool, "geolift"), ]

# Mean seconds per dataset with 9 workers on a 10-core Mac. GeoLift
# methods and CausalImpact: in R sessions that stay open (2026-12-28); A2 and A3
# are scaled from earlier timings. CausalPy: observed in app runs (2026-12-27).
# TBR: observed in full study runs.
# Synthetic difference-in-differences: 200 fits with 9 workers (2026-12-28).
# A5 and A6 have the same size as A1 and use its times. A7 and A9: 45 to 500
# fits per method with 9 workers (2026-12-29).
SEC <- rbind(   # A1, A2, A3, A4, A7, A8, A9
  bc   = c(1.9, 2.0, 1.8, 1.1, 1.8, 2.7, 1.6),
  iid  = c(4.0, 4.0, 3.7, 2.8, 3.9, 4.5, 4.0),
  jk   = c(0.9, 0.9, 0.8, 0.5, 0.8, 1.2, 0.7),
  bpa  = c(0.33, 0.33, 0.26, 0.17, 0.33, 0.40, 0.26),
  ci   = c(1.5, 1.5, 1.2, 0.8, 1.5, 1.5, 1.3),
  cpy  = c(13, 13, 9.5, 11.5, 23, 53, 27),
  tbr  = c(0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01),
  sdid = c(0.32, 0.32, 0.23, 0.23, 1.0, NA, NA))
SEC <- cbind(SEC[, 1:4], SEC[, 1], SEC[, 1], SEC[, 5:7])
colnames(SEC) <- SCEN$id
# With one worker, CausalPy runs its 4 chains side by side instead
CPY_ONE_WORKER <- setNames(c(3.73, 3.70, 2.42, 2.89, 3.73, 3.73, 7, 22.56, 8), SCEN$id)

# n/a cells: the placebo standard error of synthetic difference-in-differences
# needs more control than treated geos (not in A8 and A9)
not_applicable <- function(key, sc) key == "sdid" && with(SCEN[SCEN$id == sc, ], treated >= controls)

# Alphas the app offers: the ones run_tools.py stores (ALPHA_GRID)
ALPHAS <- seq(5, 300, by = 5) / 1000
# Critical value of the methods whose interval is estimate +/- value * scale,
# as their wrappers compute it; NULL for the others.
critical_value <- function(key, sc, alpha) {
  s <- SCEN[SCEN$id == sc, ]
  switch(key,
    sdid = qnorm(1 - alpha / 2),
    tbr = qt(1 - alpha / 2, s$pre - 2))                       # OLS residual df
}
# Conformal methods: GeoLift silently gives the jackknife+ interval if its test
# rejects every effect, so that there is no conformal interval
CONFORMAL <- c("bc", "iid")
can_rescale <- function(key) key %in% c("sdid", "tbr")
fmt_alpha <- function(a) format(a, scientific = FALSE, trim = TRUE)
fmt_level <- function(a) paste0(format(100 * (1 - a), trim = TRUE), "%")

fmt_dur <- function(sec) {
  if (!is.finite(sec) || sec <= 0) return("under a minute")
  h <- floor(sec / 3600); m <- round((sec %% 3600) / 60)
  if (m == 60) { h <- h + 1; m <- 0 }
  if (h > 0) sprintf("%d h %d min", h, m) else sprintf("%d min", max(1, m))
}
fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
effect_tag <- function(pct) sub("\\.?0+$", "", formatC(pct, format = "f", digits = 3))

# Lifts are in percent
lift_label <- function(lift) ifelse(lift == 0, "null", "effect")   # as in panel folders and results
fmt_lift <- function(lift) paste0(vapply(lift, effect_tag, ""), "%")
MAX_LIFTS <- 50
# The chosen lifts, sorted: the range plus any extra ones. list(lifts = , error = )
parse_lifts <- function(from, to, step, extra = "") {
  bad <- function(msg) list(lifts = NULL, error = msg)
  num <- function(x) length(x) == 1 && is.numeric(x) && is.finite(x)
  if (!num(from) || !num(to) || !num(step)) return(bad("Enter a number for From, To and Step."))
  if (from < 0 || to > 100 || to < from) return(bad("Lifts must go from 0 or more up to 100% at most."))
  if (to > from && step < 0.001) return(bad("The step must be at least 0.001."))
  if (to > from && (to - from) / step > MAX_LIFTS) return(bad(sprintf("At most %d lifts: choose a larger step.", MAX_LIFTS)))
  x <- if (to > from) seq(from, to + 1e-9, by = step) else from
  words <- strsplit(gsub("%", "", if (is.null(extra)) "" else extra), "[,; ]+")[[1]]
  more <- suppressWarnings(as.numeric(words[nzchar(words)]))
  if (anyNA(more) || any(more < 0 | more > 100)) return(bad("Other lifts must be numbers from 0 to 100, separated by commas."))
  x <- sort(unique(round(c(x, more), 3)))
  if (length(x) > MAX_LIFTS) return(bad(sprintf("At most %d lifts.", MAX_LIFTS)))
  list(lifts = x, error = NULL)
}
# 95% confidence limits (Wilson) of a share: x of n
wilson <- function(x, n) {
  z <- qnorm(0.975); p <- x / n
  mid <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  list(lo = mid - half, hi = mid + half)
}
# Share of TRUE in `hit` over several lifts, with 95% limits. The fits of one
# dataset at different lifts are related, so the limits are Wilson limits for the
# number of independent fits with the same standard error (clustered by dataset):
# the number of datasets if a dataset gives the same answer at every lift.
wilson_clustered <- function(hit, dataset) {
  p <- mean(hit); m <- length(hit); d <- length(unique(dataset))
  v <- if (d > 1) d / (d - 1) * sum(tapply(hit - p, dataset, sum)^2) / m^2 else 0
  n <- if (v > 0) min(m, max(d, p * (1 - p) / v)) else d
  c(list(share = p), wilson(p * n, n))
}
stamp <- function() format(Sys.time(), "%Y%m%d-%H%M%S")
write_atomic <- function(lines, path) {
  tmp <- paste0(path, ".tmp"); writeLines(lines, tmp); file.rename(tmp, path)
}

# ── Settings behind the folder names ───────────────────────────────────
# Data: hash of the scenario's data-generating settings, as generate_panels.R
# writes them to metadata.json. The master seed never changes, so it is not
# part of the hash; params.json lists it for reference only.
# Methods: hash of the method's config/tools.yaml section (without comments)
# and of its wrapper script (without comment lines). Settings checked to give
# the same results as earlier ones (equivalent_settings.json) keep the earlier
# hash, so their results share one file.
md5_text <- function(x) {
  f <- tempfile(); on.exit(unlink(f)); writeLines(x, f, useBytes = TRUE); substr(unname(tools::md5sum(f)), 1, 8)
}
memo <- new.env()
memoised <- function(name, files, fun) {   # recomputed when one of the files changes
  key <- paste(tools::md5sum(files), collapse = "")
  if (!identical(memo[[name]]$key, key)) memo[[name]] <- list(key = key, value = fun())
  memo[[name]]$value
}
# list(hash = , params = ) per scenario
data_settings <- function() memoised("data", file.path(ROOT, "src/R/generate_panels.R"), function() {
  out <- tempfile("probe"); on.exit(unlink(out, recursive = TRUE))
  p <- processx::run(RSCRIPT, c("src/R/generate_panels.R", "--n_iterations", 1, "--effect_labels", "null", "--output_base", out,
                                "--scenarios", paste(SCEN$id, collapse = ",")),
                     wd = ROOT, error_on_status = FALSE)
  if (p$status != 0) stop("generate_panels.R failed: ", p$stderr)
  sapply(SCEN$id, function(s) {
    m <- fromJSON(file.path(out, s, "metadata.json"))
    params <- m[setdiff(names(m), c("effect_sizes", "n_iterations"))]
    list(hash = md5_text(toJSON(params[setdiff(names(params), c("scenario", "master_seed", "scenario_index"))],
                                auto_unbox = TRUE, digits = NA)), params = params)
  }, simplify = FALSE)
})
# list(hash = , params = ) per tool
method_settings <- function() {
  cfg <- memoised("config", CONFIG, function() {
    code <- paste("import json, sys, yaml",
                  "c = yaml.safe_load(open(sys.argv[1]))",
                  "files = {'google_mm': 'tbr', 'synthdid': 'sdid'}   # wrappers named differently from their section",
                  "print(json.dumps({k: [json.dumps(v, sort_keys=True), v.get('script') or 'src/python/run_%s.py' % files.get(k, k)] for k, v in c.items()}))",
                  sep = "\n")
    fromJSON(processx::run(PYTHON, c("-c", code, CONFIG), wd = ROOT)$stdout)[METH$tool]
  })
  scripts <- vapply(cfg, `[`, "", 2)
  memoised("methods", c(CONFIG, file.path(ROOT, scripts), EQUIVALENT), function() Map(function(x, script, tool) {
    code <- readLines(file.path(ROOT, script))
    code_hash <- md5_text(code[!grepl("^\\s*(#|$)", code)])
    hash <- md5_text(c(x[1], code_hash))
    earlier <- fromJSON(EQUIVALENT)$methods[[tool]][[hash]]
    list(hash = if (is.null(earlier)) hash else earlier,
         params = list(config = fromJSON(x[1], simplifyVector = FALSE), script = script, script_hash = code_hash))
  }, cfg, scripts, names(cfg)))
}

scenario_dir <- function(sc) file.path(DATA, paste0(sc, "_", data_settings()[[sc]]$hash))
store_name <- function(lift) if (lift == 0) "null" else paste0("lift_", effect_tag(lift))
store_dir <- function(sc, lift) file.path(scenario_dir(sc), store_name(lift))
panels_dir <- function(d) file.path(d, "panels")
results_file <- function(d, tool) file.path(d, "results", paste0(tool, "_", method_settings()[[tool]]$hash, ".jsonl"))
alphas_file <- function(rf) sub("\\.jsonl$", "_alphas.csv", rf)
# The alpha a method's results are fitted at, from its tools.yaml section
base_alpha <- function(tool) {
  cfg <- method_settings()[[tool]]$params$config
  round(if (!is.null(cfg$alpha)) cfg$alpha else 1 - (if (!is.null(cfg$confidence_level)) cfg$confidence_level else cfg$inference$hdi_prob), 6)
}
at_base <- function(tool, alpha) abs(alpha - base_alpha(tool)) < 1e-9
# TRUE if this alpha has to come from the method's alphas file
needs_alphas <- function(key, alpha) !can_rescale(key) && !at_base(METH$tool[METH$key == key], alpha)
to_params <- function(x) toJSON(x, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)

# Create a store's folders and write down the settings behind the hashes
prepare_store <- function(sc, lift, tools = character(0)) {
  d <- store_dir(sc, lift)
  for (sub in c("logs", "results")) dir.create(file.path(d, sub), recursive = TRUE, showWarnings = FALSE)
  f <- file.path(scenario_dir(sc), "params.json")
  if (!file.exists(f)) write_atomic(to_params(data_settings()[[sc]]$params), f)
  f <- file.path(d, "results", "params.json")
  known <- if (file.exists(f)) fromJSON(f, simplifyVector = FALSE) else list()
  add <- setNames(lapply(tools, function(t) method_settings()[[t]]$params),
                  sub("\\.jsonl$", "", basename(vapply(tools, results_file, "", d = d))))
  add <- add[!names(add) %in% names(known)]
  if (length(add)) write_atomic(to_params(c(known, add)), f)
  d
}

# Logs are written to a temporary file and copied to `log` when the process has
# ended: a long-open log in a synced folder (Google Drive) can fail on exit.
start_process <- function(cmd, args, log) {
  tmp <- tempfile(fileext = ".log")
  list(p = process$new(cmd, unname(args), wd = ROOT, stdout = tmp, stderr = "2>&1", cleanup_tree = TRUE), tmp = tmp, log = log)
}
save_log <- function(x) invisible(file.copy(x$tmp, x$log, overwrite = TRUE))

# How many of panels 1..n are stored
stored_panels <- function(sc, lift, n) {
  d <- file.path(panels_dir(store_dir(sc, lift)), sc)
  if (!file.exists(file.path(d, "metadata.json"))) return(0)
  f <- list.files(file.path(d, lift_label(lift)), pattern = "^panel_\\d+\\.parquet$")
  sum(as.integer(gsub("\\D", "", f)) <= n)
}

# ── Incremental results counter ────────────────────────────────────────
# Reads only the bytes appended since the last call, so polling large results
# files every few seconds stays cheap. Returns the finished iterations.
counters <- new.env()
finished_iterations <- function(path) {
  st <- counters[[path]]
  if (is.null(st)) st <- list(offset = 0, rest = "", its = integer(0))
  size <- if (file.exists(path)) file.size(path) else 0
  if (size < st$offset) st <- list(offset = 0, rest = "", its = integer(0))
  if (size > st$offset) {
    con <- file(path, "rb"); on.exit(close(con))
    seek(con, st$offset)
    txt <- paste0(st$rest, rawToChar(readBin(con, "raw", size - st$offset)))
    lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
    complete <- endsWith(txt, "\n")
    st$rest <- if (complete || length(lines) == 0) "" else lines[length(lines)]
    if (!complete && length(lines) > 0) lines <- lines[-length(lines)]
    st$its <- unique(c(st$its, line_iteration(lines[grepl('"iteration"|^A[0-9]+,', lines)])))
    st$offset <- size
  }
  counters[[path]] <- st
  st$its
}
# Iteration of a results line (JSON) or an alphas line (CSV: scenario,label,iteration,...)
line_iteration <- function(lines) as.integer(sub('^(.*"iteration": ?|[^,{]*,[^,]*,)([0-9]+).*', "\\2", lines))

# One row per stored fit of a results file at the given alpha, NA where the fit failed
results_at <- function(rf, key, sc, alpha) {
  r <- stream_in(file(rf), verbose = FALSE, pagesize = 5000)
  r <- r[!duplicated(r$iteration), ]
  tool <- METH$tool[METH$key == key]
  out <- data.frame(scenario = sc, tool = tool, iteration = r$iteration, coverage = r$coverage, significant = r$significant, ok = !is.na(r$att_level))
  # Intervals without a limit on a side (ci_open_lower, ci_open_upper)
  # Interval width as % of what the treated geos would have had without the lift
  base <- ifelse(r$true_att_level != 0, r$true_att_level / r$true_att_pct, r$att_level / r$att_pct)
  # Estimated minus true effect, in sales per day per treated market, and what a
  # treated market sold per day without the effect
  out$error <- as.numeric(r$att_level) - r$true_att_level
  out$sales <- base
  marked <- function(col) if (is.null(r[[col]])) rep(FALSE, nrow(r)) else r[[col]] %in% TRUE
  out$open <- marked("ci_open_lower") | marked("ci_open_upper")
  out$width <- ifelse(out$open, Inf, 100 * (r$ci_upper_level - r$ci_lower_level) / base)
  # Limits as stored, on the level scale
  out$lo <- ifelse(marked("ci_open_lower"), -Inf, as.numeric(r$ci_lower_level))
  out$hi <- ifelse(marked("ci_open_upper"), Inf, as.numeric(r$ci_upper_level))
  # Significant = the level interval excludes 0, also for CausalPy. Its wrapper
  # stores significance from its percent interval, which can disagree: both are
  # highest-density intervals, and those depend on the scale.
  if (key == "cpy") out$significant <- out$lo > 0 | out$hi < 0
  if (at_base(tool, alpha)) return(out)
  if (can_rescale(key)) {
    mid <- (r$ci_lower_level + r$ci_upper_level) / 2
    half <- (r$ci_upper_level - r$ci_lower_level) / 2 * critical_value(key, sc, alpha) / critical_value(key, sc, base_alpha(tool))
    lo <- mid - half; hi <- mid + half; sig <- lo > 0 | hi < 0
  } else {
    f <- alphas_file(rf)
    if (!file.exists(f)) return(out[0, ])
    cols <- paste0(c("lower_", "upper_", "sig_"), fmt_alpha(alpha))
    head <- strsplit(readLines(f, 1), ",")[[1]]
    stopifnot(cols %in% head)
    a <- read.csv(f, check.names = FALSE, colClasses = ifelse(head %in% c("iteration", cols), "numeric", "NULL"))
    a <- a[match(r$iteration, a$iteration), ]
    lo <- a[[cols[1]]]; hi <- a[[cols[2]]]; sig <- if (key == "cpy") lo > 0 | hi < 0 else a[[cols[3]]] == 1
  }
  out$coverage <- lo <= r$true_att_level & r$true_att_level <= hi
  out$significant <- sig; out$ok <- !is.na(lo); out$open <- is.infinite(lo) | is.infinite(hi)
  out$width <- 100 * (hi - lo) / base
  out$lo <- lo; out$hi <- hi
  out
}
# Mean error (bias) of the estimated effects with its 95% limits, and their root mean
# squared error. The limits are a t interval over datasets, on each dataset's
# mean, because its errors at different lifts are the same up to rounding.
bias_stats <- function(error, iteration) {
  keep <- is.finite(error); error <- error[keep]
  if (length(error) == 0) return(list(bias = NA_real_, bias_lo = NA_real_, bias_hi = NA_real_, rmse = NA_real_))
  e <- as.numeric(tapply(error, iteration[keep], mean)); n <- length(e)
  half <- if (n > 1) qt(0.975, n - 1) * sd(e) / sqrt(n) else NA_real_
  list(bias = mean(e), bias_lo = mean(e) - half, bias_hi = mean(e) + half, rmse = sqrt(mean(error^2)))
}
# Which conformal fits have the jackknife+ interval instead (see CONFORMAL). All
# GeoLift methods share one model fit, so that interval equals the one stored for
# the jackknife+ method and the same dataset. NA for datasets without the latter.
# fits, plus: results_at() of a conformal method and of jackknife+
switched_to_jackknife <- function(fits, plus) {
  i <- match(fits$iteration, plus$iteration)
  abs(fits$lo - plus$lo[i]) < 1e-3 & abs(fits$hi - plus$hi[i]) < 1e-3   # stored with 4 decimals
}
# The same, kept in memory until the stored results change
cached <- new.env()
results_cached <- function(rf, key, sc, alpha) {
  info <- file.info(c(rf, alphas_file(rf)))
  now <- paste(c(info$size, as.numeric(info$mtime), alpha), collapse = " ")
  if (!identical(cached[[rf]]$now, now)) cached[[rf]] <- list(now = now, value = results_at(rf, key, sc, alpha))
  cached[[rf]]$value
}
done_count <- function(counts, sc, tool) {
  v <- counts[[paste(sc, tool)]]
  if (is.null(v)) 0 else v
}

# Re-evaluate: move the results for iterations 1..n into a dated archive next
# to the file; results stored for a larger N stay.
archive_results <- function(rf, n) {
  if (!file.exists(rf)) return(0)
  lines <- readLines(rf)
  header <- if (endsWith(rf, ".csv")) lines[1]
  lines <- lines[seq_along(lines) > length(header)]
  drop <- line_iteration(lines) <= n
  if (!any(drop)) return(0)
  # Archive first, then swap in the shortened file, so nothing is lost if this
  # is interrupted. Append, in case two archives fall in the same second.
  to <- file.path(dirname(rf), paste0("archived_", stamp(), "_", basename(rf)))
  first <- if (!file.exists(to)) header   # before cat() creates the file
  cat(c(first, lines[drop]), file = to, sep = "\n", append = TRUE)
  write_atomic(c(header, lines[!drop]), rf)
  if (!is.null(counters[[rf]])) rm(list = rf, envir = counters)
  sum(drop)
}

# ── UI ─────────────────────────────────────────────────────────────────
css <- "
body { background:#F6F7F9; color:#1B1F24; font-family: -apple-system, 'Inter', 'Segoe UI', sans-serif; }
.topbar { background:#1B1F24; color:#F6F7F9; padding:14px 24px; display:flex; justify-content:space-between; align-items:center; margin:0 -15px 20px; }
.topbar h1 { font-size:17px; font-weight:600; margin:0; }
.pill { font-size:12px; font-weight:600; padding:4px 10px; border-radius:999px; }
.well { background:#FFFFFF; border:1px solid #DDE1E7; box-shadow:none; }
details.method { border-top:1px solid #DDE1E7; padding:10px 0; }
details.method summary { font-weight:600; cursor:pointer; }
details.method p { margin:10px 0; }
details.method table.pg td:first-child { width:190px; vertical-align:top; background:#F3F5F8; }
.sec { font-size:12px; font-weight:700; letter-spacing:.04em; text-transform:uppercase; color:#4A5360; margin:4px 0 8px; }
.note { font-size:12px; color:#5A6472; }
.warnnote { font-size:12px; color:#9A4A0B; }
.rtbox { background:#F3F5F8; border:1px solid #DDE1E7; border-radius:8px; padding:12px 14px; margin:12px 0; }
.rtbox .big { font-size:24px; font-weight:700; }
.card { background:#FFFFFF; border:1px solid #DDE1E7; border-radius:8px; padding:16px 20px; margin-bottom:20px; }
table.pg { width:100%; border-collapse:separate; border-spacing:0; border:1px solid #DDE1E7; border-radius:8px; overflow:hidden; background:#FFF; font-size:13px; }
table.pg th { background:#F3F5F8; color:#4A5360; font-weight:600; padding:9px 12px; border-bottom:1px solid #DDE1E7; text-align:left; }
table.pg td, table.pg tbody th { padding:9px 12px; border-bottom:1px solid #EBEEF2; text-align:left; font-weight:500; }
table.pg tbody tr:last-child td, table.pg tbody tr:last-child th { border-bottom:none; }
td.done { color:#1D6B3A; font-weight:600; }
td.stored { color:#4A5360; }
td.prog { background:#F5F8FE; color:#1B3F8F; font-weight:600; }
td.todo { color:#7A838F; }
td.na { color:#5A6472; background:repeating-linear-gradient(135deg,#F3F5F8 0 6px,#E9ECF1 6px 12px); }
.bar { height:5px; background:#DCE5F7; border-radius:3px; margin-top:4px; }
.bar > span { display:block; height:5px; background:#2563EB; border-radius:3px; }
.btn-primary { background:#2563EB; border-color:#2563EB; }
.sqs { display:flex; gap:4px; width:100%; margin-top:6px; }
.sq { flex:1 1 0; min-width:4px; height:10px; border-radius:3px; background:#DCE1E8; overflow:hidden; }
.sq > span { display:block; height:100%; background:#2563EB; }
.sq.full > span { background:#1D6B3A; }
table.cells th:first-child { width:1%; white-space:nowrap; }   /* as wide as the longest name */
table.num td { text-align:right; font-variant-numeric:tabular-nums; }
table.num th.r { text-align:right; }
details summary { cursor:pointer; font-size:13px; color:#1B3F8F; margin-top:10px; }
.lifts .form-group { margin-bottom:8px; }
.empty { border:1.5px dashed #C9CFD8; border-radius:8px; padding:40px; text-align:center; color:#4A5360; }
"

ui <- fluidPage(
  tags$head(tags$style(HTML(css)), tags$script(HTML("
    Shiny.addCustomMessageHandler('lock', function(x) {
      $('#controls').find('input, button').not('#stop, #meth_details').prop('disabled', x);
    });"))),
  div(class = "topbar", h1("GeoLift simulation study"), uiOutput("state_pill", inline = TRUE)),
  sidebarLayout(
    sidebarPanel(width = 4, id = "controls",
      div(class = "sec", "1 · Scenarios"),
      checkboxGroupInput("scen", NULL, choiceNames = SCEN$label, choiceValues = SCEN$id, selected = SCEN$id),
      div(class = "sec", "Lifts (%)"),
      fluidRow(class = "lifts",
        column(4, numericInput("lift_from", "From", value = 0, min = 0, step = 1)),
        column(4, numericInput("lift_to", "To", value = 7.5, min = 0, step = 1)),
        column(4, numericInput("lift_step", "Step", value = 2.5, min = 0.001, step = 0.5))),
      textInput("lift_extra", "Other lifts (optional)", placeholder = "for example 1, 15"),
      uiOutput("lift_note", style = "margin-bottom:12px"),
      numericInput("n_iter", "Datasets per lift", value = 200, min = 2, max = MAX_N, step = 100),
      actionButton("generate", "Generate panels", width = "100%"),
      div(class = "note", style = "margin-top:6px", textOutput("panel_status")),
      hr(),
      div(class = "sec", style = "display:flex;justify-content:space-between;align-items:center", "2 · Methods",
          actionButton("meth_details", "Details", class = "btn-xs")),
      checkboxGroupInput("meth", NULL, choiceNames = METH$label, choiceValues = METH$key, selected = METH$key),
      uiOutput("na_notes", style = "margin-bottom:12px"),
      numericInput("alpha", "Alpha (1 − confidence level)", value = 0.1, min = min(ALPHAS), max = max(ALPHAS), step = 0.005),
      uiOutput("alpha_note"),
      numericInput("workers", "Parallel workers (CPU cores)", value = max(1, parallel::detectCores() - 1), min = 1, step = 1),
      uiOutput("runtime_box"),
      uiOutput("eval_button")
    ),
    mainPanel(width = 8, uiOutput("main"))
  )
)

# METHODS.md for the "Details" pop-up: the introduction, then one block per
# "## " heading that opens on a click
method_details_ui <- function() {
  html <- commonmark::markdown_html(readLines(file.path(ROOT, "METHODS.md"), encoding = "UTF-8"), extensions = TRUE)
  html <- sub("^\\s*<h1>.*?</h1>", "", html, perl = TRUE)   # the pop-up has a title
  html <- gsub("<table>", "<table class=\"pg\">", gsub("<a ", "<a target=\"_blank\" ", html, fixed = TRUE), fixed = TRUE)
  parts <- strsplit(html, "<h2>", fixed = TRUE)[[1]]
  sections <- sub("^(.*?)</h2>", "<details class=\"method\"><summary>\\1</summary>", parts[-1], perl = TRUE)
  HTML(parts[1], paste0(sections, "</details>", collapse = ""))
}

# ── Server ─────────────────────────────────────────────────────────────
server <- function(input, output, session) {
  rv <- reactiveValues(state = "setup", proc = NULL, job = NULL, queue = list(),
                       gen = NULL, started = NULL, errors = character(0),
                       run_scen = NULL, run_meth = NULL, run_lifts = NULL, run_n = NULL, run_alpha = NULL,
                       finished_in = NULL, panels_tick = 0, results_tick = 0)

  n_sel <- reactive({ req(input$n_iter); as.integer(input$n_iter) })
  lifts_in <- reactive(parse_lifts(input$lift_from, input$lift_to, input$lift_step, input$lift_extra))
  lifts <- reactive({ req(is.null(lifts_in()$error)); lifts_in()$lifts })
  n_all <- reactive(length(lifts()) * n_sel())   # datasets per scenario, all lifts
  output$lift_note <- renderUI({
    if (!is.null(lifts_in()$error)) return(div(class = "warnnote", lifts_in()$error))
    div(class = "note", paste0(if (length(lifts()) == 1) "1 lift: " else sprintf("%d lifts: ", length(lifts())), paste(fmt_lift(lifts()), collapse = ", "), "."),
        if (lifts()[1] == 0) "At 0% every significant result is a false positive." else "Add 0% to see the false positive rate.")
  })
  # The chosen alpha, or NA if it is not one of ALPHAS
  alpha_in <- reactive({
    a <- input$alpha
    i <- if (length(a) == 1 && is.numeric(a) && !is.na(a)) which(abs(ALPHAS - a) < 1e-9)
    if (length(i)) ALPHAS[i] else NA
  })
  a_sel <- reactive({ req(!is.na(alpha_in())); alpha_in() })
  output$alpha_note <- renderUI({
    if (is.na(alpha_in())) div(class = "warnnote", sprintf("Alpha must be a multiple of 0.005 between %s and %s.", fmt_alpha(min(ALPHAS)), fmt_alpha(max(ALPHAS))))
    else div(class = "note", style = "margin-bottom:12px", sprintf("%s intervals. An effect is significant when the interval excludes zero.", fmt_level(a_sel())))
  })
  n_valid <- function() {
    if (!is.null(lifts_in()$error)) { showNotification(lifts_in()$error, type = "error"); return(FALSE) }
    ok <- isTRUE(n_sel() >= 1 && n_sel() <= MAX_N)
    if (!ok) showNotification(sprintf("Datasets per lift must be between 1 and %s.", fmt_n(MAX_N)), type = "error")
    ok
  }

  # Changes when the generator, tools.yaml or a wrapper script changes on disk
  settings <- reactivePoll(5000, session, function() paste(unlist(lapply(c(data_settings(), method_settings()), `[[`, "hash")), collapse = " "),
                           function() TRUE)

  # Stored panels per scenario and lift
  panels <- reactive({
    rv$panels_tick; settings()
    x <- expand.grid(lift = lifts(), scenario = SCEN$id, stringsAsFactors = FALSE)
    x$have <- mapply(stored_panels, x$scenario, x$lift, MoreArgs = list(n = n_sel()))
    x
  })
  panels_have <- reactive(tapply(panels()$have, factor(panels()$scenario, SCEN$id), sum))   # of n_all()
  panels_ok <- reactive(panels_have() >= n_all())

  # Finished fits among iterations 1..N per lift, scenario and method, for the
  # current settings: `fitted` = with a stored result, `done` = usable at the
  # chosen alpha
  stored <- reactive({
    rv$results_tick; settings()
    x <- expand.grid(lift = lifts(), scenario = SCEN$id, tool = METH$tool, stringsAsFactors = FALSE)
    x$key <- METH$key[match(x$tool, METH$tool)]; x$cell <- paste(x$scenario, x$tool)
    x <- x[!mapply(not_applicable, x$key, x$scenario), ]
    # Look the folders and hashes up once, not once per file
    dirs <- vapply(SCEN$id, scenario_dir, ""); names_ <- vapply(METH$tool, function(t) basename(results_file("", t)), "")
    x$file <- file.path(dirs[x$scenario], vapply(x$lift, store_name, ""), "results", names_[x$tool])
    its <- lapply(x$file, function(f) { i <- finished_iterations(f); i[i <= n_sel()] })
    x$fitted <- lengths(its)
    x$from_grid <- unname(vapply(METH$key, needs_alphas, NA, alpha = a_sel())[x$key])
    x$done <- mapply(function(f, i, g) if (g) sum(i %in% finished_iterations(alphas_file(f))) else length(i), x$file, its, x$from_grid)
    x
  })
  # Finished fits per "scenario tool", all lifts together (at most n_all())
  all_counts <- reactive(as.list(tapply(stored()$done, stored()$cell, sum)))
  selected <- function(x) x[x$scenario %in% input$scen & x$key %in% input$meth, ]

  # Back to setup when settings change after a finished run
  observeEvent(list(input$scen, input$meth, lifts_in(), input$n_iter, input$workers, input$alpha), {
    if (rv$state == "done") rv$state <- "setup"
  }, ignoreInit = TRUE)

  output$state_pill <- renderUI({
    switch(rv$state,
      setup = span(class = "pill", style = "background:#2E3540;color:#DDE3EA", "Setup"),
      running = span(class = "pill", style = "background:#2563EB;color:#FFF", "Running"),
      done = span(class = "pill", style = "background:#1D6B3A;color:#FFF", "Finished"))
  })

  output$panel_status <- renderText({
    if (!is.null(rv$gen)) return(sprintf("Generating panels… %d of %d done", rv$gen$total - length(rv$gen$todo) - length(rv$gen$running), rv$gen$total))
    ok <- panels_ok()[input$scen]
    if (length(ok) == 0) return("No scenarios selected")
    sprintf("%d of %d selected scenarios have stored panels", sum(ok), length(ok))
  })

  output$na_notes <- renderUI({
    notes <- if (GEOLIFT_MISSING) list(div(class = "warnnote", "The four GeoLift methods (block conformal, iid conformal, jackknife+ and block placebo) are unavailable: they need the R package geoliftlocal, which isn't installed. Install it with environment/install_packages.R and restart the app."))
    no_sdid <- Filter(function(s) not_applicable("sdid", s), input$scen)
    if ("sdid" %in% input$meth && length(no_sdid))
      notes <- c(notes, list(div(class = "warnnote", sprintf("Synthetic difference-in-differences is not run in %s: it needs more control than test markets.", paste(no_sdid, collapse = " and ")))))
    tagList(notes)
  })

  # ── Runtime estimate ──
  estimate <- reactive({
    req(input$n_iter, input$workers)
    n2 <- n_all(); w <- max(1, input$workers)
    counts <- all_counts()
    total <- 0; fits <- 0; reused <- 0; by <- setNames(numeric(nrow(METH)), METH$key)
    for (k in input$meth) for (s in input$scen) {
      if (not_applicable(k, s)) next
      tool <- METH$tool[METH$key == k]
      done <- min(n2, done_count(counts, s, tool))
      left <- n2 - done
      reused <- reused + done
      fits <- fits + left
      # expected seconds on the clock
      t <- left * (if (k == "cpy" && w == 1) CPY_ONE_WORKER[[s]] else SEC[k, s] / w)
      total <- total + t
      by[k] <- by[k] + t
    }
    list(wall = total, fits = fits, reused = reused, by = by, total = total)
  })

  # For example "A1, A2: block conformal, CausalPy; A8: CausalPy"
  cells_text <- function(x) {
    x <- unique(x[c("scenario", "key")])
    x <- x[order(match(x$scenario, SCEN$id), match(x$key, METH$key)), ]
    m <- tapply(METH$short[match(x$key, METH$key)], factor(x$scenario, unique(x$scenario)), paste, collapse = ", ")
    paste(vapply(unique(m), function(k) paste0(paste(names(m)[m == k], collapse = ", "), ": ", k), ""), collapse = "; ")
  }
  # What the chosen alpha takes from stored results and what it needs to run,
  # NULL if every selected result is fitted at that alpha
  alpha_lines <- function() {
    x <- selected(stored()); a <- fmt_alpha(a_sel())
    x <- x[!vapply(x$tool, at_base, NA, alpha = a_sel()), ]
    if (nrow(x) == 0) return(NULL)
    have <- x[x$done > 0, ]; redo <- x[x$fitted > x$done, ]
    c(if (nrow(have)) sprintf("Alpha %s is computed from the stored fits of %s.", a, cells_text(have)),
      if (nrow(redo)) sprintf("%s fits are stored only at alpha %s and have to run once more: %s. After that, any alpha works without new fits.",
                              fmt_n(sum(redo$fitted - redo$done)), paste(unique(vapply(redo$tool, function(t) fmt_alpha(base_alpha(t)), "")), collapse = " or "), cells_text(redo)))
  }

  output$runtime_box <- renderUI({
    if (rv$state != "setup") return(NULL)
    e <- estimate()
    top <- if (e$total > 0) {
      b <- sort(e$by[e$by > 0], decreasing = TRUE)[1:min(3, sum(e$by > 0))]
      paste("Most time:", paste(sprintf("%s %d%%", METH$label[match(names(b), METH$key)], round(100 * b / e$total)), collapse = " · "))
    } else if (e$reused > 0) "All selected results are stored: charts show at once" else "Select at least one scenario and method"
    div(class = "rtbox",
      div(class = "sec", style = "margin:0 0 4px", "Estimated runtime"),
      div(class = "big", if (e$fits == 0) (if (e$reused > 0) "Nothing to run" else "—") else paste("≈", fmt_dur(e$wall))),
      div(class = "note", sprintf("%s new fits on %d workers · %s reused from stored results",
                                  fmt_n(e$fits), as.integer(input$workers), fmt_n(e$reused))),
      div(class = "note", top),
      lapply(alpha_lines(), function(l) div(class = "note", style = "margin-top:6px", l)))
  })

  output$eval_button <- renderUI({
    if (rv$state == "running") return(actionButton("stop", "Running… stop", width = "100%", style = "background:#9A4A0B;color:#FFF;border-color:#9A4A0B"))
    if (rv$state == "done") return(NULL)
    actionButton("evaluate", "Evaluate methods", class = "btn-primary", width = "100%")
  })

  observe({ session$sendCustomMessage("lock", rv$state == "running" || !is.null(rv$gen)) })

  # ── Generate panels ──
  # skip = TRUE adds only the missing panels, FALSE writes 1..N again
  start_generation <- function(scs, skip = TRUE) {
    x <- panels()[panels()$scenario %in% scs, ]
    if (skip) x <- x[x$have < n_sel(), ]
    if (nrow(x) == 0) { showNotification("All selected panels are stored: nothing to generate."); return() }
    x <- x[order(x$lift, match(x$scenario, SCEN$id)), ]
    # One process per scenario and lift, as many at a time as there are workers
    todo <- Map(function(s, l) {
      d <- prepare_store(s, l)
      list(args = c("src/R/generate_panels.R", "--n_iterations", n_sel(), "--scenarios", s,
                    "--output_base", panels_dir(d), "--effect_labels", lift_label(l), "--effect", l / 100,
                    if (skip) "--skip_existing"), log = file.path(d, "logs", "generate_panels.log"))
    }, x$scenario, x$lift)
    rv$gen <- list(todo = todo, running = list(), ok = TRUE, total = length(todo), scs = unique(x$scenario),
                   slots = max(1, as.integer(input$workers)), t0 = Sys.time())
  }
  # Called every second: start waiting generation processes, collect finished ones
  poll_generation <- function() {
    g <- rv$gen
    alive <- vapply(g$running, function(x) x$p$is_alive(), NA)
    for (x in g$running[!alive]) { save_log(x); g$ok <- g$ok && identical(x$p$get_exit_status(), 0L) }
    g$running <- g$running[alive]
    while (length(g$todo) && length(g$running) < g$slots) {
      g$running <- c(g$running, list(start_process(RSCRIPT, g$todo[[1]]$args, g$todo[[1]]$log))); g$todo <- g$todo[-1]
    }
    if (length(g$todo) + length(g$running) > 0) { rv$gen <- g; return() }
    if (!g$ok) showNotification("Panel generation failed: see logs/generate_panels.log", type = "error", duration = NULL)
    else showNotification(sprintf("Panels ready for %s (%.0f s).", paste(g$scs, collapse = ", "), as.numeric(difftime(Sys.time(), g$t0, units = "secs"))))
    rv$gen <- NULL; rv$panels_tick <- rv$panels_tick + 1
  }

  observeEvent(input$generate, {
    scs <- input$scen
    if (length(scs) == 0) { showNotification("Select at least one scenario.", type = "warning"); return() }
    if (!n_valid()) return()
    have <- panels_have()[scs]; n2 <- n_all()
    if (all(have == 0)) { start_generation(scs); return() }
    showModal(modalDialog(
      title = "Some panels are already stored",
      p(sprintf("Stored panels were found for %s. %s", paste(sprintf("%s (%s of %s)", scs[have > 0], vapply(have[have > 0], fmt_n, ""), fmt_n(n2)), collapse = ", "),
                if (sum(n2 - have) == 0) "Nothing is missing." else sprintf("%s panels are missing.", fmt_n(sum(n2 - have))))),
      radioButtons("reuse", NULL, selected = "reuse", choiceNames = list(
        HTML("<b>Reuse the stored panels (default)</b><br><span class='note'>Generates only the missing ones.</span>"),
        HTML("<b>Regenerate the panels</b><br><span class='note'>Writes all of them again. Seeds are fixed, so they come out the same and stored results stay valid.</span>")),
        choiceValues = c("reuse", "regen")),
      footer = tagList(modalButton("Cancel"), actionButton("gen_continue", "Continue", class = "btn-primary"))))
  })

  observeEvent(input$gen_continue, {
    removeModal()
    if (rv$state == "running" || !is.null(rv$gen)) return()
    start_generation(input$scen, skip = !identical(input$reuse, "regen"))
  })

  observeEvent(input$meth_details, showModal(modalDialog(
    title = "Methods", size = "l", easyClose = TRUE, method_details_ui(), footer = modalButton("Close"))))

  # ── Evaluate ──
  # Selected method x scenario cells that already have stored results
  stored_cells <- reactive({
    x <- selected(stored())
    x <- aggregate(done ~ key + scenario + cell, x, sum)
    x <- x[x$done > 0, ]
    x[order(match(x$scenario, SCEN$id), match(x$key, METH$key)), ]
  })

  # For example "A1: block conformal, CausalPy (2,000 each); A8: TBR (1,312 of 2,000)"
  stored_text <- function(cells) {
    n2 <- n_all()
    paste(vapply(unique(cells$scenario), function(s) {
      x <- cells[cells$scenario == s, ]
      nm <- METH$short[match(x$key, METH$key)]
      full <- x$done >= n2
      parts <- c(if (any(full)) sprintf("%s (%s%s)", paste(nm[full], collapse = ", "), fmt_n(n2), if (sum(full) > 1) " each" else ""),
                 sprintf("%s (%s of %s)", nm[!full], vapply(x$done[!full], fmt_n, ""), fmt_n(n2)))
      sprintf("%s: %s", s, paste(parts, collapse = ", "))
    }, ""), collapse = "; ")
  }

  start_evaluation <- function() {
    w <- max(1, as.integer(input$workers))
    x <- selected(stored()); x <- x[x$done < n_sel(), ]
    # One job per lift, scenario and method. The jobs run one after another:
    # every method in the first scenario at the lowest lift, then the next
    # scenario, then the next lift. No loop over alpha: a fit covers them all.
    x <- x[order(x$lift, match(x$scenario, SCEN$id), match(x$key, METH$key)), ]
    rv$queue <- lapply(seq_len(nrow(x)), function(i) {
      d <- prepare_store(x$scenario[i], x$lift[i], x$tool[i])
      list(name = sprintf("%s in %s at %s lift", METH$short[match(x$key[i], METH$key)], x$scenario[i], fmt_lift(x$lift[i])),
           file = x$file[i], current = function() results_file(store_dir(x$scenario[i], x$lift[i]), x$tool[i]),
           cmd = PYTHON,
           args = c("src/python/run_tools.py", "--tools", x$tool[i], "--config", CONFIG,
                    if (!can_rescale(x$key[i])) c("--alpha-grid-file", alphas_file(x$file[i])),
                    if (x$from_grid[i]) "--require-alpha-grid",
                    "--workers", w, "--panels-dir", panels_dir(d),
                    "--max-iteration", n_sel(), "--results-file", x$file[i]),
           log = file.path(d, "logs", paste0("run_", x$tool[i], ".log")))
    })
    rv$job <- NULL; rv$errors <- character(0)
    rv$run_scen <- input$scen; rv$run_meth <- input$meth; rv$run_n <- n_sel(); rv$run_lifts <- lifts(); rv$run_alpha <- a_sel()
    rv$started <- Sys.time(); rv$start_est <- estimate()
    rv$state <- "running"
  }

  observeEvent(input$evaluate, {
    scs <- input$scen; ms <- input$meth
    if (length(scs) == 0 || length(ms) == 0) { showNotification("Select scenarios and methods first.", type = "warning"); return() }
    if (!n_valid()) return()
    if (is.na(alpha_in())) { showNotification("Choose a valid alpha first.", type = "error"); return() }
    missing <- scs[!panels_ok()[scs]]
    if (length(missing) > 0) { showNotification(paste("Generate panels first for", paste(missing, collapse = ", ")), type = "error"); return() }
    cells <- stored_cells()
    if (nrow(cells) == 0) { start_evaluation(); return() }
    e <- estimate()
    showModal(modalDialog(
      title = "Some results are already stored",
      p(sprintf("Stored results were found for %s.", stored_text(cells))),
      lapply(alpha_lines(), p),
      p(if (e$fits == 0) "Nothing is missing: there are no new fits to run."
        else sprintf("%s of the %s selected fits are new and run either way.", fmt_n(e$fits), fmt_n(e$fits + e$reused))),
      radioButtons("reuse_results", NULL, selected = "reuse", choiceNames = list(
        HTML("<b>Reuse the stored results (default)</b><br><span class='note'>Runs only the missing fits.</span>"),
        HTML(sprintf("<b>Re-evaluate</b><br><span class='note'>For example after a package update. Archives the stored results listed above and runs them again: %s fits in total.</span>",
                     fmt_n(e$fits + e$reused)))),
        choiceValues = c("reuse", "rerun")),
      footer = tagList(modalButton("Cancel"), actionButton("eval_continue", "Continue", class = "btn-primary"))))
  })

  observeEvent(input$eval_continue, {
    removeModal()
    if (rv$state == "running") return()
    if (identical(input$reuse_results, "rerun")) {
      cells <- stored_cells()
      x <- stored()
      for (f in x$file[x$cell %in% cells$cell]) { archive_results(f, n_sel()); archive_results(alphas_file(f), n_sel()) }
      rv$results_tick <- rv$results_tick + 1
    }
    start_evaluation()
  })

  observeEvent(input$stop, {
    if (!is.null(rv$proc)) { if (rv$proc$p$is_alive()) rv$proc$p$kill_tree(); save_log(rv$proc) }
    rv$proc <- NULL; rv$queue <- list(); rv$state <- "setup"
    rv$results_tick <- rv$results_tick + 1
    showNotification("Stopped. Finished results are stored, so the next run picks up from here.", duration = 8)
  })

  # ── Polling loop: generation, job queue, progress ──
  # The job queue is checked every second, the counts and charts every 5 s.
  observe({
    invalidateLater(if (rv$state == "running") 5000 else 60000)
    if (rv$state == "running") isolate(rv$results_tick <- rv$results_tick + 1)
  })
  observe({
    invalidateLater(if (rv$state == "running" || !is.null(rv$gen)) 1000 else 60000)
    isolate({
      if (!is.null(rv$gen)) poll_generation()
      if (rv$state != "running") return()
      if (!is.null(rv$proc) && !rv$proc$p$is_alive()) {
        save_log(rv$proc)
        if (!identical(rv$proc$p$get_exit_status(), 0L)) rv$errors <- c(rv$errors, sprintf("%s failed (exit status %s): see %s", rv$job$name, format(rv$proc$p$get_exit_status()), short_path(rv$job$log)))
        rv$proc <- NULL
      }
      if (is.null(rv$proc)) {
        if (length(rv$queue) > 0) {
          job <- rv$queue[[1]]; rv$queue <- rv$queue[-1]; rv$job <- job
          # Never mix settings in one file: the names depend on them
          if (!identical(job$current(), job$file)) {
            rv$errors <- c(rv$errors, sprintf("%s skipped: its settings changed during the run. Press Evaluate methods again.", job$name))
            return()
          }
          rv$proc <- start_process(job$cmd, job$args, job$log)
        } else {
          rv$finished_in <- as.numeric(difftime(Sys.time(), rv$started, units = "secs"))
          rv$results_tick <- rv$results_tick + 1
          rv$state <- "done"
        }
      }
    })
  })

  session$onSessionEnded(function() {
    for (x in isolate(rv$gen)$running) if (x$p$is_alive()) x$p$kill_tree()
    x <- isolate(rv$proc); if (!is.null(x) && x$p$is_alive()) x$p$kill_tree()
  })

  # ── Main panel ──
  output$main <- renderUI({
    if (rv$state == "running") return(progress_ui())
    if (rv$state == "done") return(results_ui())
    setup_ui()
  })

  short_path <- function(p) sub(paste0(ROOT, "/"), "", p, fixed = TRUE)

  # One bar per lift, side by side over the full width of the cell, filled up to
  # the share of datasets that are stored or finished
  lift_bars <- function(lift, have, n) div(class = "sqs", lapply(seq_along(lift), function(i)
    div(class = if (have[i] >= n) "sq full" else "sq", title = sprintf("%s lift: %s of %s", fmt_lift(lift[i]), fmt_n(have[i]), fmt_n(n)),
        span(style = sprintf("width:%.0f%%", if (have[i] == 0) 0 else max(8, min(100, 100 * have[i] / n)))))))

  setup_ui <- function() {
    ok <- panels_ok(); have <- panels_have(); n <- n_sel(); n2 <- n_all(); pn <- panels()
    any_stored <- names(have)[have > 0]
    rows <- lapply(seq_len(nrow(SCEN)), function(i) {
      s <- SCEN$id[i]
      tags$tr(tags$th(SCEN$label[i]), tags$td(sprintf("%d / %d", SCEN$treated[i], SCEN$controls[i])),
              tags$td(sprintf("%d / %d", SCEN$pre[i], SCEN$post[i])),
              tags$td(sprintf("%d %s × %s", length(lifts()), if (length(lifts()) == 1) "lift" else "lifts", fmt_n(n))),
              tags$td(lift_bars(pn$lift[pn$scenario == s], pn$have[pn$scenario == s], n)),
              if (ok[[s]]) tags$td(class = "done", "Stored")
              else if (have[[s]] > 0) tags$td(class = "prog", sprintf("%s of %s stored", fmt_n(have[[s]]), fmt_n(n2)))
              else tags$td(class = "todo", "Not generated"))
    })
    tagList(
      div(class = "card",
        h4("Panels", style = "margin-top:0"),
        tags$table(class = "pg", tags$thead(tags$tr(tags$th("Scenario"), tags$th("Treated / controls"),
          tags$th("Pre / post days"), tags$th("Datasets"), tags$th(style = "width:24%", sprintf("Lifts (%s)", paste(unique(fmt_lift(range(lifts()))), collapse = " to "))), tags$th("Status"))), tags$tbody(rows)),
        p(class = "note", style = "margin-top:8px", sprintf("One bar per lift: green is stored, blue partly, grey missing. A dataset is the same at every lift, apart from the lift itself. Stored in %s/<scenario>_<data settings>/, under null for 0%% and lift_<percent> for the others.", short_path(DATA)))),
      if (length(any_stored)) div(class = "card",
        h4("Example panel (iteration 1)", style = "margin-top:0"),
        fluidRow(column(6, selectInput("ex_sc", "Scenario", choices = setNames(any_stored, SCEN$label[match(any_stored, SCEN$id)]), selected = isolate(input$ex_sc))),
                 column(6, selectInput("ex_lift", "Lift", choices = setNames(lifts(), ifelse(lifts() == 0, "0% (no lift)", fmt_lift(lifts()))), selected = if (isTRUE(isolate(input$ex_lift) %in% lifts())) isolate(input$ex_lift) else max(lifts())))),
        plotOutput("example_plot", height = "260px")),
      div(class = "empty", tags$b("No results yet"), br(),
          span(class = "note", "Pick the methods on the left and press Evaluate methods.")))
  }

  output$example_plot <- renderPlot({
    req(input$ex_sc, input$ex_lift); rv$panels_tick
    lift <- as.numeric(input$ex_lift); d <- panels_dir(store_dir(input$ex_sc, lift))
    f <- file.path(d, input$ex_sc, lift_label(lift), "panel_0001.parquet")
    shiny::validate(need(file.exists(f), "This panel isn't generated yet. Press Generate panels."))
    df <- as.data.frame(arrow::read_parquet(f))
    tr <- df[df$treated, ]
    many <- length(unique(tr$geo)) > 1   # A7 to A9: one thin line per treated geo
    meta <- fromJSON(file.path(d, input$ex_sc, "metadata.json"))
    ggplot() +
      annotate("rect", xmin = meta$treatment_start - 0.5, xmax = meta$treatment_end + 0.5, ymin = -Inf, ymax = Inf, fill = "#EEF2F8") +
      geom_line(data = df[!df$treated, ], aes(date, Y, group = geo), colour = "#C9CFD8", linewidth = 0.3) +
      geom_line(data = tr, aes(date, Y, group = geo), colour = "#2563EB", linewidth = if (many) 0.35 else 0.9, alpha = if (many) 0.6 else 1) +
      labs(x = "Day", y = "Y", caption = "Blue: treated geos. Grey: control geos. Shaded: test period.") +
      theme_minimal(base_size = 13)
  })

  progress_ui <- function() {
    counts <- all_counts(); st <- stored(); n2 <- length(rv$run_lifts) * rv$run_n
    elapsed <- as.numeric(difftime(Sys.time(), rv$started, units = "secs"))
    e0 <- rv$start_est; e <- estimate()
    frac <- if (e0$total > 0) max(0, min(1, 1 - e$total / e0$total)) else 1
    left <- if (frac > 0.02) elapsed * (1 - frac) / frac else e$wall
    new_done <- e0$fits - e$fits
    hdr <- tags$tr(tags$th("Method"),
                   lapply(rv$run_scen, function(s) tags$th(style = sprintf("width:%.2f%%", 99 / length(rv$run_scen)), SCEN$short[SCEN$id == s])))
    rows <- lapply(rv$run_meth, function(k) {
      tool <- METH$tool[METH$key == k]
      # A note in brackets goes on a second line, to keep the column narrow
      name <- strsplit(METH$label[METH$key == k], " (?=\\(rescaled|difference-in)", perl = TRUE)[[1]]
      tags$tr(tags$th(name[1], if (length(name) > 1) tagList(br(), name[2])), lapply(rv$run_scen, function(s) {
        if (not_applicable(k, s)) return(tags$td(class = "na", "n/a"))
        v <- min(n2, done_count(counts, s, tool))
        x <- st[st$cell == paste(s, tool), ]
        tags$td(class = if (v >= n2) "done" else if (v == 0) "todo" else "prog",
                if (v >= n2) paste("✓", fmt_n(v)) else sprintf("%s / %s", fmt_n(v), fmt_n(n2)),
                lift_bars(x$lift, x$done, rv$run_n))
      }))
    })
    tagList(
      div(class = "card",
        div(style = "display:flex;justify-content:space-between;flex-wrap:wrap;gap:12px",
          tags$b(sprintf("%s of %s new datasets evaluated · %s reused", fmt_n(new_done), fmt_n(e0$fits), fmt_n(e0$reused))),
          span(class = "note", sprintf("Elapsed %s · about %s left · now: %s", fmt_dur(elapsed), fmt_dur(left),
                                       if (is.null(rv$job)) "starting" else rv$job$name))),
        div(class = "bar", style = "height:10px;margin-top:10px", span(style = sprintf("width:%d%%;height:10px", round(100 * frac)))),
        div(class = "note", style = "margin-top:6px", "Updates every 5 s. The bar is weighted by expected run time.")),
      h4("Finished datasets by method and scenario"),
      tags$table(class = "pg cells", tags$thead(hdr), tags$tbody(rows)),
      p(class = "note", style = "margin-top:8px", sprintf("Each cell counts %s datasets at each of %d lifts, one bar per lift (%s): green is finished, blue is filled as far as it has got. Results are stored as they finish, so a stopped run resumes where it left off.", fmt_n(rv$run_n), length(rv$run_lifts), paste(fmt_lift(rv$run_lifts), collapse = ", "))),
      if (length(rv$errors)) div(class = "warnnote", lapply(rv$errors, div)))
  }

  # ── Results ──
  # One row per method, scenario and lift. rejected = share of datasets with a
  # significant effect: the power at a lift, the false positive rate at 0.
  metrics <- reactive({
    req(rv$state == "done")
    x <- isolate(stored())
    x <- x[x$scenario %in% rv$run_scen & x$key %in% rv$run_meth & x$done > 0, ]
    agg <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
      r <- usable_fits(x[i, ])
      if (nrow(r) == 0) return(NULL)
      ci <- wilson(sum(r$significant), nrow(r)); cc <- wilson(sum(r$coverage), nrow(r)); e <- bias_stats(r$error, r$iteration)
      data.frame(scenario = x$scenario[i], tool = x$tool[i], lift = x$lift[i], n = nrow(r),
                 rejected = mean(r$significant), rejected_lo = ci$lo, rejected_hi = ci$hi,
                 coverage = mean(r$coverage), coverage_lo = cc$lo, coverage_hi = cc$hi,
                 width = median(r$width), open = sum(r$open), e, sales = mean(r$sales, na.rm = TRUE))
    }))
    if (is.null(agg)) agg <- data.frame(scenario = character(0), tool = character(0), lift = numeric(0), n = integer(0), rejected = numeric(0), rejected_lo = numeric(0), rejected_hi = numeric(0),
                                        coverage = numeric(0), coverage_lo = numeric(0), coverage_hi = numeric(0), width = numeric(0), open = integer(0),
                                        bias = numeric(0), bias_lo = numeric(0), bias_hi = numeric(0), rmse = numeric(0), sales = numeric(0))
    grid <- expand.grid(lift = rv$run_lifts, key = rv$run_meth, scenario = rv$run_scen, stringsAsFactors = FALSE)
    grid$tool <- METH$tool[match(grid$key, METH$key)]
    grid$method <- factor(METH$label[match(grid$key, METH$key)], levels = METH$label)
    grid$scen_label <- factor(SCEN$short[match(grid$scenario, SCEN$id)], levels = SCEN$short)
    out <- merge(grid, agg, by = c("scenario", "tool", "lift"), all.x = TRUE)
    out$na <- mapply(not_applicable, out$key, out$scenario)
    out[order(match(out$scenario, SCEN$id), match(out$key, METH$key), out$lift), ]
  })
  # The stored fits behind one row of stored(), without failed ones, which
  # run_tools.py stores as rows without an estimate
  usable_fits <- function(x) {
    r <- results_cached(x$file, x$key, x$scenario, rv$run_alpha)
    r[r$ok & !is.na(r$significant) & !is.na(r$coverage) & r$iteration <= rv$run_n, ]
  }
  # How often GeoLift switched from conformal to jackknife+, per scenario and lift
  # and (lift NA) over all lifts of a scenario. n = datasets that can be checked.
  switches <- reactive({
    m <- metrics(); st <- isolate(stored())
    m <- unique(m[m$key %in% CONFORMAL, c("scenario", "key", "tool", "method", "scen_label", "na")])
    do.call(rbind, lapply(seq_len(nrow(m)), function(i) {
      x <- st[st$scenario == m$scenario[i] & st$key == m$key[i] & st$done > 0, ]
      f <- do.call(rbind, lapply(seq_len(nrow(x)), function(j) {
        jk <- results_file(store_dir(x$scenario[j], x$lift[j]), "geolift_jackknife")
        r <- usable_fits(x[j, ])
        if (!file.exists(jk) || nrow(r) == 0) return(NULL)
        data.frame(lift = x$lift[j], iteration = r$iteration, hit = switched_to_jackknife(r, results_cached(jk, "jk", x$scenario[j], rv$run_alpha)))
      }))
      f <- f[!is.na(f$hit), ]
      do.call(rbind, lapply(c(rv$run_lifts, NA), function(l) {
        g <- if (is.na(l)) f else f[f$lift == l, ]
        w <- if (is.null(g) || nrow(g) == 0) list(share = NA_real_, lo = NA_real_, hi = NA_real_) else wilson_clustered(g$hit, g$iteration)
        cbind(m[i, ], lift = l, switched = w$share, switched_lo = w$lo, switched_hi = w$hi, n = if (is.null(g)) 0L else nrow(g), row.names = NULL)
      }))
    }))
  })
  shown_switches <- reactive({ m <- switches(); if (is.null(input$show_meth)) m else m[m$key %in% input$show_meth, ] })
  # One row per method and scenario: coverage and bias over all lifts together, and
  # the false positive rate (share of significant effects at 0% lift, NA without it)
  summaries <- reactive({
    m <- metrics(); st <- isolate(stored())
    out <- unique(m[c("scenario", "key", "tool", "method", "scen_label", "na")])
    vals <- lapply(seq_len(nrow(out)), function(i) {
      x <- st[st$scenario == out$scenario[i] & st$key == out$key[i] & st$done > 0, ]
      f <- do.call(rbind, lapply(seq_len(nrow(x)), function(j) usable_fits(x[j, ])[c("iteration", "coverage", "error", "sales")]))
      w <- if (is.null(f) || nrow(f) == 0) list(share = NA, lo = NA, hi = NA) else wilson_clustered(f$coverage, f$iteration)
      e <- if (is.null(f)) bias_stats(numeric(0), integer(0)) else bias_stats(f$error, f$iteration)
      z <- m[m$scenario == out$scenario[i] & m$key == out$key[i] & m$lift == 0, ]
      data.frame(coverage = w$share, coverage_lo = w$lo, coverage_hi = w$hi, n_coverage = if (is.null(f)) 0 else nrow(f),
                 fpr = c(z$rejected, NA)[1], fpr_lo = c(z$rejected_lo, NA)[1], fpr_hi = c(z$rejected_hi, NA)[1],
                 e, sales = if (is.null(f)) NA_real_ else mean(f$sales, na.rm = TRUE))
    })
    cbind(out, do.call(rbind, vals))
  })
  shown_bars <- reactive({ m <- summaries(); if (is.null(input$show_meth)) m else m[m$key %in% input$show_meth, ] })
  shown <- reactive({ m <- metrics(); if (is.null(input$show_meth)) m else m[m$key %in% input$show_meth, ] })

  # One panel per scenario, one line per method against the lift. Values in %.
  curve_chart <- function(m, col, ylab, limits = NULL) {
    m <- m[!m$na & is.finite(m[[col]]), ]
    shiny::validate(need(nrow(m) > 0, "Nothing to show for these methods."))
    m$val <- 100 * m[[col]]
    ls <- sort(unique(m$lift)); gap <- if (length(ls) > 1) min(diff(ls), diff(range(ls)) / 5) else 1
    # Methods side by side at each lift, so that error bars don't hide each other
    keys <- METH$key[METH$key %in% m$key]
    m$x <- m$lift + (match(m$key, keys) - (length(keys) + 1) / 2) * 0.35 * gap / max(length(keys), 4)
    g <- ggplot(m, aes(x, val, colour = method, group = method))
    if (paste0(col, "_lo") %in% names(m)) g <- g +
      geom_linerange(aes(ymin = 100 * .data[[paste0(col, "_lo")]], ymax = 100 * .data[[paste0(col, "_hi")]]), linewidth = 0.5, alpha = 0.45, show.legend = FALSE)
    # A line needs two lifts; a method with only one gets a short horizontal mark
    n_lifts <- ave(m$val, m$key, m$scenario, FUN = length); half <- 0.12 * gap / max(length(keys), 4)
    g + geom_line(data = m[n_lifts > 1, ], linewidth = 0.7) +
      geom_segment(data = m[n_lifts == 1, ], aes(x = x - half, xend = x + half, yend = val), linewidth = 1.1, show.legend = !any(n_lifts > 1)) +
      facet_wrap(~scen_label, ncol = 3, axes = "all") +
      scale_colour_manual(values = METHOD_COLOURS, breaks = METH$label[METH$key %in% keys], name = NULL) +
      scale_x_continuous(breaks = if (length(ls) <= 11) ls else waiver(), labels = function(x) paste0(x, "%")) +
      scale_y_continuous(labels = function(x) paste0(x, "%")) + coord_cartesian(ylim = limits) +
      labs(x = "Lift", y = ylab) + theme_minimal(base_size = 13) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), legend.position = "top", legend.justification = "left", legend.key.width = unit(26, "pt"),
            strip.text = element_text(face = "bold", hjust = 0), panel.spacing = unit(16, "pt"))
  }
  power_chart <- function() curve_chart(shown(), "rejected", "Significant", limits = c(0, 100))
  # One panel per scenario, one bar per method, with its 95% limits
  bar_chart <- function(m, col, ref) {
    shiny::validate(need(nrow(m) > 0, "Nothing to show for these methods."))
    m$val <- 100 * m[[col]]; m$lo <- 100 * m[[paste0(col, "_lo")]]; m$hi <- 100 * m[[paste0(col, "_hi")]]
    m$lab <- ifelse(m$na, "n/a", ifelse(is.na(m$val), "–", sprintf("%.0f%%", m$val)))
    m$at <- ifelse(is.na(m$hi), 0, m$hi)
    m$row <- factor(m$method, levels = rev(METH$label))
    ggplot(m, aes(val, row)) +
      geom_col(aes(fill = method), width = 0.68, na.rm = TRUE) +
      geom_vline(xintercept = ref, linetype = "dashed", colour = "#1B1F24", linewidth = 0.4) +
      geom_linerange(aes(xmin = lo, xmax = hi), colour = "#1B1F24", linewidth = 0.5, na.rm = TRUE) +
      geom_label(aes(x = at + 1, label = lab), hjust = 0, size = 3.3, colour = "#1B1F24", fill = "white", border.colour = NA, label.padding = unit(1.5, "pt")) +
      facet_wrap(~scen_label, ncol = 3, axes = "all_x") +
      scale_fill_manual(values = METHOD_COLOURS, guide = "none") +
      scale_x_continuous(limits = c(0, 116), breaks = c(0, 25, 50, 75, 100), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
      labs(x = NULL, y = NULL) + theme_minimal(base_size = 13) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", hjust = 0), panel.spacing = unit(16, "pt"))
  }
  # Estimated minus true effect of every dataset, per method and scenario. It is
  # the same at every lift up to rounding, so a dataset counts once, with its mean
  # over the lifts. spread = the largest difference between two lifts.
  errors <- reactive({
    m <- metrics(); st <- isolate(stored())
    x <- st[paste(st$scenario, st$key) %in% paste(m$scenario, m$key) & st$done > 0, ]
    f <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
      r <- usable_fits(x[i, ]); r <- r[is.finite(r$error), ]
      if (nrow(r)) data.frame(scenario = x$scenario[i], key = x$key[i], iteration = r$iteration, error = r$error)
    }))
    if (is.null(f)) return(NULL)
    by <- f[c("scenario", "key", "iteration")]
    f <- merge(aggregate(f["error"], by, mean), aggregate(list(spread = f$error), by, function(e) diff(range(e))))
    f$method <- factor(METH$label[match(f$key, METH$key)], levels = METH$label)
    f$scen_label <- factor(SCEN$short[match(f$scenario, SCEN$id)], levels = SCEN$short)
    f
  })
  # One panel per scenario, one box per method. Whiskers reach the
  # furthest dataset within 1.5 box heights; those beyond are drawn as points.
  signed <- function(v) paste0(ifelse(round(v) < 0, "-", "+"), format(abs(round(v)), big.mark = ",", trim = TRUE, scientific = FALSE))
  bias_chart <- function() {
    f <- errors(); if (!is.null(input$show_meth)) f <- f[f$key %in% input$show_meth, ]
    shiny::validate(need(!is.null(f) && nrow(f) > 0, "Nothing to show for these methods."))
    # Laid out like bar_chart(): methods in rows, one panel per scenario
    na <- shown_bars(); na <- na[na$na, ]
    lev <- rev(METH$label[METH$key %in% c(f$key, na$key)])
    ggplot(f, aes(error, factor(method, levels = lev))) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "#1B1F24", linewidth = 0.4) +
      geom_boxplot(aes(fill = method), orientation = "y", width = 0.68, linewidth = 0.3, outlier.size = 0.6, colour = "#1B1F24") +
      (if (nrow(na)) geom_label(data = na, aes(x = 0, y = method, label = "n/a"), size = 3.3, colour = "#1B1F24", fill = "white", border.colour = NA, label.padding = unit(1.5, "pt"))) +
      facet_wrap(~scen_label, ncol = 3, scales = "free_x", axes = "all_x") +
      scale_fill_manual(values = METHOD_COLOURS, guide = "none") + scale_y_discrete(limits = lev) +
      scale_x_continuous(n.breaks = 6, guide = guide_axis(check.overlap = TRUE), labels = function(v) ifelse(is.na(v) | v == 0, "0", signed(v))) +
      labs(x = "Estimated minus true effect, sales per day", y = NULL) + theme_minimal(base_size = 13) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", hjust = 0), panel.spacing = unit(16, "pt"))
  }
  output$bias_plot <- renderPlot(bias_chart(), res = 84)
  coverage_chart <- function() bar_chart(shown_bars(), "coverage", 100 * (1 - rv$run_alpha))
  fpr_chart <- function() bar_chart(shown_bars(), "fpr", 100 * rv$run_alpha)
  output$fpr_plot <- renderPlot(fpr_chart(), res = 84)
  output$pow_plot <- renderPlot(power_chart(), res = 84)
  output$cov_plot <- renderPlot(coverage_chart(), res = 84)

  # The numbers behind a chart: methods and scenarios in rows, lifts in columns
  value_table <- function(m, col, fmt, title = "Show the numbers") {
    cells <- unique(m[!m$na, c("scenario", "key")])
    tags$details(tags$summary(title),
      tags$table(class = "pg num", style = "margin-top:8px",
        tags$thead(tags$tr(tags$th("Scenario"), tags$th("Method"), lapply(rv$run_lifts, function(l) tags$th(class = "r", fmt_lift(l))))),
        tags$tbody(lapply(seq_len(nrow(cells)), function(i) {
          v <- m[m$scenario == cells$scenario[i] & m$key == cells$key[i], ]
          tags$tr(tags$th(cells$scenario[i]), tags$th(METH$label[METH$key == cells$key[i]]),
                  lapply(v[[col]], function(z) tags$td(if (is.na(z)) "–" else if (is.infinite(z)) "no limit" else fmt(z))))
        }))))
  }
  output$pow_table <- renderUI(value_table(shown(), "rejected", function(z) sprintf("%.1f%%", 100 * z)))
  # Methods in rows, scenarios in columns
  plain_table <- function(m, cell, extra = NULL) {
    value <- function(k, s) { v <- m[m$key == k & m$scenario == s, ]; if (v$na) "n/a" else cell(v) }
    tags$table(class = "pg num", style = "margin-top:8px",
      tags$thead(tags$tr(tags$th("Method"), lapply(rv$run_scen, function(s) tags$th(class = "r", s)))),
      tags$tbody(lapply(unique(m$key), function(k) tags$tr(tags$th(METH$label[METH$key == k]), lapply(rv$run_scen, function(s) tags$td(value(k, s)))))), extra)
  }
  # The same with a share and its limits, folded away under a chart
  share_table <- function(m, col, fmt = function(v) sprintf("%.1f%% (%.1f–%.1f)", 100 * v[[col]], 100 * v[[paste0(col, "_lo")]], 100 * v[[paste0(col, "_hi")]]), extra = NULL) {
    tags$details(tags$summary("Show the numbers"), plain_table(m, function(v) if (is.na(v[[col]])) "–" else fmt(v), extra))
  }
  output$cov_table <- renderUI(share_table(shown_bars(), "coverage"))
  output$bias_table <- renderUI({
    m <- shown_bars(); n <- function(v) format(round(v), big.mark = ",", trim = TRUE)
    # Methods with the same datasets have the same average sales: take the fullest
    sales <- lapply(rv$run_scen, function(s) { z <- m[m$scenario == s & is.finite(m$sales), ]; tags$td(if (nrow(z)) n(z$sales[which.max(z$n_coverage)]) else "–") })
    share_table(m, "bias", function(v) tagList(
      if (is.na(v$bias_lo)) signed(v$bias) else sprintf("%s (%s to %s)", signed(v$bias), signed(v$bias_lo), signed(v$bias_hi)), tags$br(), span(class = "note", paste("RMSE", n(v$rmse)))),
      extra = tags$tfoot(tags$tr(tags$th("Average sales per day of a treated market, without the lift"), sales)))
  })
  output$fpr_table <- renderUI(share_table(shown_bars(), "fpr"))
  output$jk_table <- renderUI({
    m <- shown_switches(); m <- m[is.na(m$lift), ]
    shiny::validate(need(nrow(m) > 0, "Nothing to show for these methods."))
    plain_table(m, function(v) if (is.na(v$switched)) "–" else sprintf("%.1f%%", 100 * v$switched))
  })
  output$wid_table <- renderUI(value_table(shown(), "width", function(z) sprintf("%.1f%%", z),
    "Show the median interval widths, in % of what the treated geos would have had without the lift"))

  # Every number behind the charts, one row per scenario, method and lift
  results_csv <- function(m, file) {
    out <- data.frame(scenario = m$scenario, method = m$method, lift_pct = m$lift, alpha = rv$run_alpha, n = m$n,
                      rejection_rate = m$rejected, rejection_rate_ci95_low = m$rejected_lo, rejection_rate_ci95_high = m$rejected_hi,
                      coverage = m$coverage, coverage_ci95_low = m$coverage_lo, coverage_ci95_high = m$coverage_hi,
                      median_width_pct = m$width, open_ended = m$open,
                      bias_sales_per_day = m$bias, bias_ci95_low = m$bias_lo, bias_ci95_high = m$bias_hi, rmse_sales_per_day = m$rmse, treated_sales_per_day = m$sales)
    # The same on every row of a method and scenario
    b <- summaries(); b <- b[match(paste(m$scenario, m$key), paste(b$scenario, b$key)), ]
    out <- cbind(out, coverage_all_lifts = b$coverage, coverage_all_lifts_ci95_low = b$coverage_lo, coverage_all_lifts_ci95_high = b$coverage_hi,
                 false_positive_rate = b$fpr, false_positive_rate_ci95_low = b$fpr_lo, false_positive_rate_ci95_high = b$fpr_hi)
    if (any(m$key %in% CONFORMAL)) {   # empty for the other methods
      s <- switches(); id <- paste(m$scenario, m$key)
      at <- s[match(paste(id, m$lift), paste(s$scenario, s$key, s$lift)), ]
      s <- s[is.na(s$lift), ]; all <- s[match(id, paste(s$scenario, s$key)), ]
      out <- cbind(out, switched_to_jackknife = at$switched, switched_ci95_low = at$switched_lo, switched_ci95_high = at$switched_hi, switched_n_checked = at$n, switched_all_lifts = all$switched)
    }
    write.csv(out[!m$na, ], file, row.names = FALSE)
  }
  output$dl_csv <- downloadHandler(
    filename = function() sprintf("power_curves_lift_%s_to_%s_alpha_%s.csv", effect_tag(min(rv$run_lifts)), effect_tag(max(rv$run_lifts)), fmt_alpha(rv$run_alpha)),
    content = function(file) results_csv(metrics(), file))

  # Chart heights in pixels, for n methods in rows (bars, boxes) or as lines
  scen_rows <- function() ceiling(length(rv$run_scen) / 3)
  bars_px <- function(n) scen_rows() * (70 + 26 * n) + 20
  lines_px <- function() 90 + 270 * scen_rows()

  # Save to results folder: the charts as images and the numbers as CSV, for the
  # methods shown. The names hold the design, so another design gets its own files
  # and the same one replaces its earlier files.
  design_tag <- function(keys) {
    l <- rv$run_lifts; steps <- unique(round(diff(l), 6))
    paste(c(if (length(steps) == 1) sprintf("lift_%s_to_%s_by_%s", effect_tag(min(l)), effect_tag(max(l)), effect_tag(steps))
            else paste(c("lift", effect_tag(l)), collapse = "_"),
            sprintf("n%d_alpha_%s", rv$run_n, fmt_alpha(rv$run_alpha)),
            if (!setequal(rv$run_scen, SCEN$id)) paste(rv$run_scen, collapse = "-"),
            if (!setequal(keys, METH$key)) paste(keys, collapse = "-")), collapse = "_")
  }
  save_results <- function() {
    m <- shown(); keys <- METH$key[METH$key %in% m$key]
    dir.create(RESULTS, recursive = TRUE, showWarnings = FALSE)
    tag <- design_tag(keys); saved <- character(0)
    path <- function(name, ext) { f <- sprintf("%s_%s.%s", name, tag, ext); saved <<- c(saved, f); file.path(RESULTS, f) }
    design <- sprintf("Lifts %s. %s datasets per lift. Alpha %s.", paste(fmt_lift(rv$run_lifts), collapse = ", "), fmt_n(rv$run_n), fmt_alpha(rv$run_alpha))
    chart <- function(name, plot, px, title, note) ggsave(path(name, "png"),
      plot + labs(title = title, subtitle = paste0(design, "\n", note)) +
        theme(plot.title = element_text(face = "bold"), plot.title.position = "plot", plot.subtitle = element_text(colour = "#5B6470", margin = margin(b = 12)), plot.margin = margin(8, 26, 8, 8)),
      width = 1250 / 84, height = (px + 70) / 84, dpi = 168, bg = "white")
    bars <- bars_px(length(keys)); limits <- "Black lines: 95% confidence limits."
    chart("bias", bias_chart(), bars, "Bias of the estimated lift", "Estimated minus true effect per dataset, in sales per day per treated market, all lifts together. The scale differs between scenarios.")
    if (0 %in% rv$run_lifts) chart("false_positive_rate", fpr_chart(), bars, "False positive rate", paste("Share of datasets without a lift where the method still finds an effect. Dashed line: alpha.", limits))
    chart("coverage", coverage_chart(), bars, sprintf("Coverage of the %s interval, all lifts together", fmt_level(rv$run_alpha)), paste("Share of intervals that contain the true lift. Dashed line: nominal.", limits))
    chart("power", power_chart(), lines_px(), "Power by lift", "Share of datasets where the interval excludes zero. Vertical bars: 95% confidence limits.")
    if (any(keys %in% CONFORMAL)) {
      s <- shown_switches(); s <- s[is.na(s$lift) & !s$na, ]
      write.csv(data.frame(scenario = s$scenario, method = s$method, switched_to_jackknife = s$switched, ci95_low = s$switched_lo, ci95_high = s$switched_hi, n_checked = s$n),
                path("jackknife_switches", "csv"), row.names = FALSE)
    }
    results_csv(m, path("results", "csv"))
    saved
  }
  observeEvent(input$save_results, {
    if (nrow(shown()) == 0) { showNotification("Show at least one method first.", type = "warning"); return() }
    saved <- tryCatch(withProgress(save_results(), message = "Saving charts and tables"), error = function(e) e)
    if (inherits(saved, "error")) showNotification(paste("Saving failed:", conditionMessage(saved)), type = "error", duration = NULL)
    else showNotification(tagList(sprintf("Saved %d files in %s:", length(saved), short_path(RESULTS)), tags$ul(lapply(saved, tags$li))), duration = 12)
  })

  # Totals over the lifts of a column, per method and scenario, where above zero:
  # "block conformal in A4 (12 of 1,200)"
  totals_text <- function(m, value, of) {
    t <- aggregate(cbind(value, of) ~ key + scenario, data.frame(m[c("key", "scenario")], value = value, of = of), sum)
    t <- t[t$value > 0, ]; t <- t[order(match(t$key, METH$key), match(t$scenario, SCEN$id)), ]
    paste(sprintf("%s in %s (%s of %s)", METH$short[match(t$key, METH$key)], t$scenario, vapply(t$value, fmt_n, ""), vapply(t$of, fmt_n, "")), collapse = ", ")
  }

  results_ui <- function() {
    m <- metrics(); m <- m[!m$na, ]
    m$n[is.na(m$n)] <- 0; m$open[is.na(m$open)] <- 0
    h <- paste0(lines_px(), "px"); hb <- paste0(bars_px(length(rv$run_meth)), "px")
    na_text <- unlist(lapply(rv$run_meth, function(k) lapply(rv$run_scen, function(s) if (not_applicable(k, s)) sprintf("%s in %s", METH$short[METH$key == k], s))))
    level <- fmt_level(rv$run_alpha); a <- fmt_alpha(rv$run_alpha)
    tagList(
      div(style = "display:flex;justify-content:space-between;align-items:baseline;flex-wrap:wrap",
        h3(sprintf("Results · %s datasets per lift", fmt_n(rv$run_n)), style = "margin-top:0"),
        div(actionButton("save_results", "Save to results folder", icon = icon("floppy-disk"), title = "Saves the charts (PNG) and the numbers (CSV) in the repository's results folder"),
            downloadButton("dl_csv", "Download results (CSV)"))),
      p(class = "note", sprintf("%s reused from stored results, %s new in %s. All stored in %s.",
                                fmt_n(rv$start_est$reused), fmt_n(rv$start_est$fits), fmt_dur(rv$finished_in),
                                short_path(DATA))),
      if (length(rv$errors)) div(class = "warnnote", lapply(rv$errors, div)),
      if (any(m$n < rv$run_n)) div(class = "warnnote", sprintf(
        "Some fits gave no estimate and are left out of the charts: %s. Re-evaluate them to try again.", totals_text(m, rv$run_n - m$n, rv$run_n))),
      if (length(na_text)) div(class = "note", sprintf("Not available: %s.", paste(na_text, collapse = ", "))),
      if (length(rv$run_meth) > 1) checkboxGroupInput("show_meth", "Methods shown", inline = TRUE, selected = rv$run_meth,
        choiceNames = METH$label[METH$key %in% rv$run_meth], choiceValues = METH$key[METH$key %in% rv$run_meth]),
      div(class = "card", h4("Bias of the estimated lift", style = "margin-top:0",
            # Only where it holds: up to rounding, checked on the fits shown
            if (length(rv$run_lifts) > 1 && isTRUE(max(errors()$spread) < 0.01))
              span(style = "font-weight:400", " · It doesn't depend on the size of the lift, so all lifts are combined.")),
          span(class = "note", "Estimated minus true effect of every dataset, in sales per day per treated market: a box to the right of the dashed line means that the method tends to overestimate. Line in the box: median. Box: middle half of the datasets. Whiskers: up to 1.5 box heights further. Dots: datasets beyond them. The scale differs between scenarios, and so do the markets' sales (last row of the numbers). Each dataset counts once. The numbers give the average with its 95% confidence limits, and the root mean squared error (RMSE)."),
          plotOutput("bias_plot", height = hb), uiOutput("bias_table")),
      div(class = "card", h4("False positive rate", style = "margin-top:0"),
          if (0 %in% rv$run_lifts) tagList(
            span(class = "note", sprintf("Share of datasets without a lift where the method still finds an effect. Dashed line: alpha (%s). Black lines: 95%% confidence limits of the share.", a)),
            plotOutput("fpr_plot", height = hb), uiOutput("fpr_table"))
          else span(class = "note", "Needs the datasets at 0% lift: add 0 to the lifts.")),
      div(class = "card", h4(sprintf("Coverage of the %s interval, all lifts together", level), style = "margin-top:0"),
          span(class = "note", sprintf("Share of intervals that contain the true lift, over all datasets and lifts (%s). Dashed line: nominal %s. Black lines: 95%% confidence limits, which allow for the lifts sharing the same datasets.", paste(fmt_lift(rv$run_lifts), collapse = ", "), level)),
          if (sum(m$open) > 0) div(class = "note", sprintf(
            "Some intervals have no limit on one or both sides, because the test can't reject any effect there. They count as covering everything on that side: %s.", totals_text(m, m$open, m$n))),
          plotOutput("cov_plot", height = hb), uiOutput("cov_table"), uiOutput("wid_table")),
      div(class = "card", h4("Power by lift", style = "margin-top:0"),
          span(class = "note", sprintf("Share of datasets where the %s interval excludes zero (alpha %s).%s Vertical bars: 95%% confidence limits of the share.", level, a,
                                       if (min(rv$run_lifts) == 0) " At 0% lift this is the false positive rate." else "")),
          plotOutput("pow_plot", height = h), uiOutput("pow_table")),
      if (any(rv$run_meth %in% CONFORMAL)) {
        s <- switches(); s <- s[is.na(s$lift) & !s$na, ]
        of <- sum(m$n[m$key %in% CONFORMAL])
        div(class = "card", h4("How often GeoLift switched to jackknife+", style = "margin-top:0"),
          uiOutput("jk_table"),
          div(class = "note", style = "margin-top:8px", sprintf("Share of fits whose %s interval is a jackknife+ interval, because the conformal test rejected every effect. All lifts together.", level)),
          if (sum(s$n) < of) div(class = "note", sprintf(
            "Based on %s of %s fits. The switch shows when the interval is compared with the stored jackknife+ result for the same dataset, and the other fits have none at this alpha: evaluate GeoLift · jackknife+ as well to include them.", fmt_n(sum(s$n)), fmt_n(of))))
      })
  }
}

shinyApp(ui, server)
