# GeoLift simulation study: Shiny app
#
# Start from the study root:   Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'
#
# Generates panels with src/R/generate_panels.R, runs the methods with
# src/python/run_tools.py, shows progress, then coverage and power charts.
#
# Storage. The folders depend on the parameter values, so each set of settings
# keeps its own runs and going back to earlier settings finds them again:
#   data/<scenario>_<hash of its data settings>/   params.json
#     lift_<effect>/panels/...     lift datasets
#     null/panels/...              null datasets, shared by all effect sizes
#     <either>/results/<method>_<hash of its settings>.jsonl  + params.json
# Every panel and fit is seeded by its scenario and iteration only, so the
# number of datasets N is not part of the path: the app uses iterations 1..N,
# and a larger N adds only the missing ones.
#
# Alpha. Results are fitted at the alpha in config/tools.yaml (0.05). Block
# placebo, TBR and synthdid intervals are estimate +/- quantile * scale, so any
# other alpha is computed from those results. For the other methods every fit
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
# The study's .Rprofile sources renv/activate.R, which halts every Rscript
# started in ROOT when renv/ is absent. Child processes inherit this.
if (!file.exists(file.path(ROOT, "renv/activate.R")) && !nzchar(Sys.getenv("R_PROFILE_USER")))
  Sys.setenv(R_PROFILE_USER = nullfile())
# Optional project R library (e.g. for causewise and synthdid), used by the
# Rscript processes that run_tools.py starts.
if (dir.exists(file.path(ROOT, ".r-lib")))
  Sys.setenv(R_LIBS = paste(c(normalizePath(file.path(ROOT, ".r-lib")),
                              Sys.getenv("R_LIBS")[nzchar(Sys.getenv("R_LIBS"))]), collapse = .Platform$path.sep))
# Import src.python from this checkout, even when .venv is shared with another
# one that was installed into it with `pip install -e .`
Sys.setenv(PYTHONPATH = paste(c(ROOT, Sys.getenv("PYTHONPATH")[nzchar(Sys.getenv("PYTHONPATH"))]),
                              collapse = .Platform$path.sep))
DATA <- Sys.getenv("GEOSIM_DATA", file.path(ROOT, "data"))
STUDY_RESULTS <- Sys.getenv("GEOSIM_STUDY_RESULTS", file.path(ROOT, "results/raw/results.jsonl"))
CONFIG <- Sys.getenv("GEOSIM_CONFIG", file.path(ROOT, "config/tools.yaml"))
# Settings the study results were made with; they are reused only on a match.
STUDY_FINGERPRINTS <- file.path(ROOT, "app/study_fingerprints.json")
# Seeds are master + scenario * 10000 + iteration: beyond this, one scenario
# would reuse the next one's seeds.
MAX_N <- 9999L

# ── Study constants ────────────────────────────────────────────────────
SCEN <- data.frame(
  id = c("A1", "A2", "A3", "A4", "A5"),
  label = c("A1 · Textbook", "A2 · Outlier (5x)", "A3 · Small donor pool",
            "A4 · Short pre-period", "A5 · 50:50 test:control"),
  short = c("A1 · Textbook", "A2 · Outlier", "A3 · Small pool",
            "A4 · Short pre", "A5 · 50:50 test:control"),
  treated = c(1, 1, 1, 1, 20), controls = c(20, 20, 9, 20, 20),
  pre = c(90, 90, 90, 30, 90), post = 15,
  stringsAsFactors = FALSE)

# key = checkbox value, tool = "tool" field in results.jsonl (and the name
# run_tools.py --tools takes), short = name in the stored-results dialog
METH <- data.frame(
  key = c("bc", "iid", "jk", "bp", "ci", "cpy", "tbr", "sdid"),
  label = c("GeoLift · block conformal", "GeoLift · iid conformal",
            "GeoLift · jackknife+", "GeoLift · block placebo",
            "CausalImpact", "CausalPy", "TBR (Matched Markets)", "synthdid"),
  short = c("block conformal", "iid conformal", "jackknife+", "block placebo",
            "CausalImpact", "CausalPy", "TBR", "synthdid"),
  tool = c("geolift", "geolift_iid", "geolift_jackknife", "geolift_block_placebo",
           "causalimpact", "causalpy", "google_mm", "synthdid"),
  stringsAsFactors = FALSE)

# Mean seconds per dataset, A1-A5. CausalImpact, CausalPy, TBR and synthdid:
# observed in full study runs. GeoLift variants and block placebo: causewise
# 3.0.1, measured with 8 fits at a time on a 10-core Mac (2026-12-25).
SEC <- rbind(
  bc   = c(6.7, 6.8, 6.4, 3.0, 6.6),
  iid  = c(13.8, 13.9, 13.3, 8.3, 13.5),
  jk   = c(5.7, 5.9, 5.4, 2.5, 5.6),
  bp   = c(55, 55, 50, NA, 52),
  ci   = c(1.06, 1.03, 0.80, 0.40, 1.27),
  cpy  = c(3.73, 3.70, 2.42, 2.89, 22.56),
  tbr  = c(0.01, 0.01, 0.01, 0.01, 0.01),
  sdid = c(23.37, 23.52, 2.06, 13.14, NA))
colnames(SEC) <- SCEN$id

# n/a cells: synthdid needs more controls than treated geos (A5); block
# placebo needs at least 3 test-length stretches before the test (not A4).
not_applicable <- function(key, sc) {
  (key == "sdid" && sc == "A5") || (key == "bp" && sc == "A4")
}

# Alphas the app offers: the ones run_tools.py stores (ALPHA_GRID)
ALPHAS <- seq(5, 300, by = 5) / 1000
# Critical value of the methods whose interval is estimate +/- value * scale,
# as their wrappers compute it; NULL for the others.
critical_value <- function(key, sc, alpha) {
  s <- SCEN[SCEN$id == sc, ]
  switch(key,
    sdid = qnorm(1 - alpha / 2),
    tbr = qt(1 - alpha / 2, s$pre - 2),                       # OLS residual df
    bp = qt(1 - alpha / 2, floor(s$pre / s$post) - 1))        # test-length stretches - 1
}
can_rescale <- function(key) key %in% c("sdid", "tbr", "bp")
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

LABELS <- c("effect", "null")   # lift first: the charts need only those
stamp <- function() format(Sys.time(), "%Y%m%d-%H%M%S")
write_atomic <- function(lines, path) {
  tmp <- paste0(path, ".tmp"); writeLines(lines, tmp); file.rename(tmp, path)
}

# ── Settings behind the folder names ───────────────────────────────────
# Data: hash of the scenario's data-generating settings, as generate_panels.R
# writes them to metadata.json. The master seed never changes, so it is not
# part of the hash; params.json lists it for reference only.
# Methods: hash of the method's config/tools.yaml section (without comments)
# and of its wrapper script (without comment lines).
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
                  "print(json.dumps({k: [json.dumps(v, sort_keys=True), v.get('script') or 'src/python/run_%s.py' % k] for k, v in c.items()}))",
                  sep = "\n")
    fromJSON(processx::run(PYTHON, c("-c", code, CONFIG), wd = ROOT)$stdout)[METH$tool]
  })
  scripts <- vapply(cfg, `[`, "", 2)
  memoised("methods", c(CONFIG, file.path(ROOT, scripts)), function() Map(function(x, script) {
    code <- readLines(file.path(ROOT, script))
    code_hash <- md5_text(code[!grepl("^\\s*(#|$)", code)])
    list(hash = md5_text(c(x[1], code_hash)),
         params = list(config = fromJSON(x[1], simplifyVector = FALSE), script = script, script_hash = code_hash))
  }, cfg, scripts))
}

scenario_dir <- function(sc) file.path(DATA, paste0(sc, "_", data_settings()[[sc]]$hash))
store_dir <- function(sc, label, pct) file.path(scenario_dir(sc), if (label == "null") "null" else paste0("lift_", effect_tag(pct)))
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
prepare_store <- function(sc, label, pct, tools = character(0)) {
  d <- store_dir(sc, label, pct)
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
stored_panels <- function(sc, label, pct, n) {
  d <- file.path(panels_dir(store_dir(sc, label, pct)), sc)
  if (!file.exists(file.path(d, "metadata.json"))) return(0)
  f <- list.files(file.path(d, label), pattern = "^panel_\\d+\\.parquet$")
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
    lo <- a[[cols[1]]]; hi <- a[[cols[2]]]; sig <- a[[cols[3]]] == 1
  }
  out$coverage <- lo <= r$true_att_level & r$true_att_level <= hi
  out$significant <- sig; out$ok <- !is.na(lo)
  out
}
done_count <- function(counts, sc, tool) {
  v <- counts[[paste(sc, tool)]]
  if (is.null(v)) 0 else v
}

# First use of a results file: copy the study's own results if they were made
# with the same settings. Null results serve every lift, lift results only 7.5%.
study_lines <- function() memoised("study", c(STUDY_RESULTS, STUDY_FINGERPRINTS), function() {
  lines <- readLines(STUDY_RESULTS)
  field <- function(f) sub(sprintf('.*"%s": ?"([^"]+)".*', f), "\\1", lines)
  split(lines, paste(field("scenario"), field("effect_label"), field("tool")))
})
seed_from_study <- function(sc, label, pct, tool) {
  rf <- results_file(store_dir(sc, label, pct), tool)
  if (file.exists(rf) || (label == "effect" && abs(pct - 7.5) > 1e-9)) return(0)
  if (!file.exists(STUDY_RESULTS) || !file.exists(STUDY_FINGERPRINTS)) return(0)
  fp <- memoised("study_fp", STUDY_FINGERPRINTS, function() fromJSON(STUDY_FINGERPRINTS))
  if (!identical(fp$data[[sc]], data_settings()[[sc]]$hash) || !identical(fp$methods[[tool]], method_settings()[[tool]]$hash)) return(0)
  lines <- study_lines()[[paste(sc, label, tool)]]
  if (is.null(lines)) return(0)
  prepare_store(sc, label, pct, tool)
  write_atomic(lines, rf)
  length(lines)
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
.empty { border:1.5px dashed #C9CFD8; border-radius:8px; padding:40px; text-align:center; color:#4A5360; }
"

ui <- fluidPage(
  tags$head(tags$style(HTML(css)), tags$script(HTML("
    Shiny.addCustomMessageHandler('lock', function(x) {
      $('#controls').find('input, button').not('#stop').prop('disabled', x);
    });"))),
  div(class = "topbar", h1("GeoLift simulation study"), uiOutput("state_pill", inline = TRUE)),
  sidebarLayout(
    sidebarPanel(width = 4, id = "controls",
      div(class = "sec", "1 · Scenarios"),
      checkboxGroupInput("scen", NULL, choiceNames = SCEN$label, choiceValues = SCEN$id, selected = SCEN$id),
      numericInput("effect", "Effect size for power analysis (% lift)", value = 7.5, min = 0.1, step = 0.5),
      numericInput("n_iter", "Datasets per scenario (each no lift and lift)", value = 1000, min = 2, max = MAX_N, step = 100),
      actionButton("generate", "Generate panels", width = "100%"),
      div(class = "note", style = "margin-top:6px", textOutput("panel_status")),
      hr(),
      div(class = "sec", "2 · Methods"),
      checkboxGroupInput("meth", NULL, choiceNames = METH$label, choiceValues = METH$key, selected = METH$key),
      uiOutput("na_notes", style = "margin-bottom:12px"),
      numericInput("alpha", "Alpha (1 − confidence level)", value = 0.05, min = min(ALPHAS), max = max(ALPHAS), step = 0.005),
      uiOutput("alpha_note"),
      numericInput("workers", "Parallel workers (CPU cores)", value = max(1, parallel::detectCores() - 1), min = 1, step = 1),
      uiOutput("runtime_box"),
      uiOutput("eval_button")
    ),
    mainPanel(width = 8, uiOutput("main"))
  )
)

# ── Server ─────────────────────────────────────────────────────────────
server <- function(input, output, session) {
  rv <- reactiveValues(state = "setup", proc = NULL, job = NULL, queue = list(),
                       gen = NULL, started = NULL, errors = character(0),
                       run_scen = NULL, run_meth = NULL, run_n = NULL, run_alpha = NULL,
                       finished_in = NULL, panels_tick = 0, results_tick = 0)

  n_sel <- reactive({ req(input$n_iter, input$effect); as.integer(input$n_iter) })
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
    ok <- isTRUE(n_sel() >= 1 && n_sel() <= MAX_N)
    if (!ok) showNotification(sprintf("Datasets per scenario must be between 1 and %s.", fmt_n(MAX_N)), type = "error")
    ok
  }

  # Changes when the generator, tools.yaml or a wrapper script changes on disk
  settings <- reactivePoll(5000, session, function() paste(unlist(lapply(c(data_settings(), method_settings()), `[[`, "hash")), collapse = " "),
                           function() TRUE)

  # Stored panels per scenario and label
  panels <- reactive({
    rv$panels_tick; settings()
    x <- expand.grid(label = LABELS, scenario = SCEN$id, stringsAsFactors = FALSE)
    x$have <- mapply(stored_panels, x$scenario, x$label, MoreArgs = list(pct = input$effect, n = n_sel()))
    x
  })
  panels_have <- reactive(tapply(panels()$have, factor(panels()$scenario, SCEN$id), sum))   # of 2 * N
  panels_ok <- reactive(panels_have() >= 2 * n_sel())

  # Finished fits among iterations 1..N per label, scenario and method, for the
  # current settings: `fitted` = with a stored result, `done` = usable at the
  # chosen alpha
  stored <- reactive({
    rv$results_tick; settings()
    x <- expand.grid(label = LABELS, scenario = SCEN$id, tool = METH$tool, stringsAsFactors = FALSE)
    x$key <- METH$key[match(x$tool, METH$tool)]; x$cell <- paste(x$scenario, x$tool)
    x <- x[!mapply(not_applicable, x$key, x$scenario), ]
    nseed <- sum(mapply(seed_from_study, x$scenario, x$label, input$effect, x$tool))
    if (nseed > 0) showNotification(sprintf("Reusing %s stored results from the study.", fmt_n(nseed)), duration = 8)
    x$file <- unname(mapply(function(s, l, t) results_file(store_dir(s, l, input$effect), t), x$scenario, x$label, x$tool))
    its <- lapply(x$file, function(f) { i <- finished_iterations(f); i[i <= n_sel()] })
    x$fitted <- lengths(its)
    x$from_grid <- vapply(x$key, needs_alphas, NA, alpha = a_sel())
    x$done <- mapply(function(f, i, g) if (g) sum(i %in% finished_iterations(alphas_file(f))) else length(i), x$file, its, x$from_grid)
    x
  })
  # Finished fits per "scenario tool", null and lift together (at most 2 * N)
  all_counts <- reactive(as.list(tapply(stored()$done, stored()$cell, sum)))
  selected <- function(x) x[x$scenario %in% input$scen & x$key %in% input$meth, ]

  # Back to setup when settings change after a finished run
  observeEvent(list(input$scen, input$meth, input$effect, input$n_iter, input$workers, input$alpha), {
    if (rv$state == "done") rv$state <- "setup"
  }, ignoreInit = TRUE)

  output$state_pill <- renderUI({
    switch(rv$state,
      setup = span(class = "pill", style = "background:#2E3540;color:#DDE3EA", "Setup"),
      running = span(class = "pill", style = "background:#2563EB;color:#FFF", "Running"),
      done = span(class = "pill", style = "background:#1D6B3A;color:#FFF", "Finished"))
  })

  output$panel_status <- renderText({
    if (!is.null(rv$gen)) return("Generating panels…")
    ok <- panels_ok()[input$scen]
    if (length(ok) == 0) return("No scenarios selected")
    sprintf("%d of %d selected scenarios have stored panels", sum(ok), length(ok))
  })

  output$na_notes <- renderUI({
    notes <- list()
    if ("sdid" %in% input$meth && "A5" %in% input$scen)
      notes <- c(notes, list(div(class = "warnnote", "synthdid is not run in A5: it needs more controls than treated geos.")))
    if ("bp" %in% input$meth && "A4" %in% input$scen)
      notes <- c(notes, list(div(class = "warnnote", "Block placebo is not run in A4: 30 pre-period days are only two 15-day stretches.")))
    tagList(notes)
  })

  # ── Runtime estimate ──
  estimate <- reactive({
    req(input$n_iter, input$workers)
    n2 <- 2 * n_sel(); w <- max(1, input$workers)
    counts <- all_counts()
    total <- 0; fits <- 0; reused <- 0; by <- setNames(numeric(nrow(METH)), METH$key)
    for (k in input$meth) for (s in input$scen) {
      if (not_applicable(k, s)) next
      tool <- METH$tool[METH$key == k]
      done <- min(n2, done_count(counts, s, tool))
      left <- n2 - done
      reused <- reused + done
      fits <- fits + left
      # expected minutes on the clock: CausalPy runs one panel at a time
      t <- left * SEC[k, s] / (if (k == "cpy") 1 else w)
      total <- total + t
      by[k] <- by[k] + t
    }
    list(wall = total, fits = fits, reused = reused, by = by, total = total)
  })

  # For example "A1, A2: block conformal, CausalPy; A5: CausalPy"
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
    procs <- Map(function(s, l) {
      d <- prepare_store(s, l, input$effect)
      start_process(RSCRIPT, c("src/R/generate_panels.R", "--n_iterations", n_sel(), "--scenarios", s,
                               "--output_base", panels_dir(d), "--effect_labels", l, "--effect", input$effect / 100,
                               if (skip) "--skip_existing"), file.path(d, "logs", "generate_panels.log"))
    }, x$scenario, x$label)
    rv$gen <- list(p = procs, scs = unique(x$scenario), t0 = Sys.time())
  }

  observeEvent(input$generate, {
    scs <- input$scen
    if (length(scs) == 0) { showNotification("Select at least one scenario.", type = "warning"); return() }
    if (!n_valid()) return()
    have <- panels_have()[scs]; n2 <- 2 * n_sel()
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

  # ── Evaluate ──
  # Selected method x scenario cells that already have stored results
  stored_cells <- reactive({
    x <- selected(stored())
    x <- aggregate(done ~ key + scenario + cell, x, sum)
    x <- x[x$done > 0, ]
    x[order(match(x$scenario, SCEN$id), match(x$key, METH$key)), ]
  })

  # For example "A1: block conformal, CausalPy (2,000 each); A5: TBR (1,312 of 2,000)"
  stored_text <- function(cells) {
    n2 <- 2 * n_sel()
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
    # One job per scenario, label and method. CausalPy gets one worker: its
    # multiprocess MCMC chains deadlock when forked next to other worker
    # threads in run_tools.py. Lift datasets first (the charts need only
    # those), and within them the slow block placebo last.
    x <- x[order(match(x$label, LABELS), x$key == "bp", match(x$scenario, SCEN$id), match(x$key, METH$key)), ]
    rv$queue <- lapply(seq_len(nrow(x)), function(i) {
      d <- prepare_store(x$scenario[i], x$label[i], input$effect, x$tool[i])
      list(name = sprintf("%s in %s (%s)", METH$short[match(x$key[i], METH$key)], x$scenario[i], if (x$label[i] == "null") "no lift" else "lift"),
           file = x$file[i], current = function() results_file(store_dir(x$scenario[i], x$label[i], isolate(input$effect)), x$tool[i]),
           cmd = PYTHON,
           args = c("src/python/run_tools.py", "--tools", x$tool[i], "--config", CONFIG,
                    if (!can_rescale(x$key[i])) c("--alpha-grid-file", alphas_file(x$file[i])),
                    if (x$from_grid[i]) "--require-alpha-grid",
                    "--workers", if (x$key[i] == "cpy") 1 else w, "--panels-dir", panels_dir(d),
                    "--max-iteration", n_sel(), "--results-file", x$file[i]),
           log = file.path(d, "logs", paste0("run_", x$tool[i], ".log")))
    })
    rv$job <- NULL; rv$errors <- character(0)
    rv$run_scen <- input$scen; rv$run_meth <- input$meth; rv$run_n <- n_sel(); rv$run_alpha <- a_sel()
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
      if (!is.null(rv$gen) && !any(vapply(rv$gen$p, function(x) x$p$is_alive(), NA))) {
        lapply(rv$gen$p, save_log)
        ok <- all(vapply(rv$gen$p, function(x) identical(x$p$get_exit_status(), 0L), NA))
        if (!ok) showNotification("Panel generation failed: see logs/generate_panels.log", type = "error", duration = NULL)
        else showNotification(sprintf("Panels ready for %s (%.0f s).", paste(rv$gen$scs, collapse = ", "),
                                      as.numeric(difftime(Sys.time(), rv$gen$t0, units = "secs"))))
        rv$gen <- NULL; rv$panels_tick <- rv$panels_tick + 1
      }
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
    for (x in isolate(rv$gen)$p) if (x$p$is_alive()) x$p$kill_tree()
    x <- isolate(rv$proc); if (!is.null(x) && x$p$is_alive()) x$p$kill_tree()
  })

  # ── Main panel ──
  output$main <- renderUI({
    if (rv$state == "running") return(progress_ui())
    if (rv$state == "done") return(results_ui())
    setup_ui()
  })

  short_path <- function(p) sub(paste0(ROOT, "/"), "", p, fixed = TRUE)

  setup_ui <- function() {
    ok <- panels_ok(); have <- panels_have(); n <- n_sel()
    rows <- lapply(seq_len(nrow(SCEN)), function(i) {
      s <- SCEN$id[i]
      tags$tr(tags$th(SCEN$label[i]), tags$td(sprintf("%d / %d", SCEN$treated[i], SCEN$controls[i])),
              tags$td(sprintf("%d / %d", SCEN$pre[i], SCEN$post[i])),
              tags$td(sprintf("%s no lift + %s lift", fmt_n(n), fmt_n(n))),
              if (ok[[s]]) tags$td(class = "done", "Stored")
              else if (have[[s]] > 0) tags$td(class = "prog", sprintf("%s of %s stored", fmt_n(have[[s]]), fmt_n(2 * n)))
              else tags$td(class = "todo", "Not generated"))
    })
    tagList(
      div(class = "card",
        h4("Panels", style = "margin-top:0"),
        tags$table(class = "pg", tags$thead(tags$tr(tags$th("Scenario"), tags$th("Treated / controls"),
          tags$th("Pre / post days"), tags$th("Datasets"), tags$th("Status"))), tags$tbody(rows)),
        p(class = "note", style = "margin-top:8px", sprintf("Stored in %s/<scenario>_<data settings>/, under lift_%s and null (the no lift datasets, shared by all effect sizes). Other data settings get their own folders.", short_path(DATA), effect_tag(input$effect)))),
      if (any(ok)) div(class = "card",
        h4("Example panel (iteration 1)", style = "margin-top:0"),
        fluidRow(column(6, selectInput("ex_sc", "Scenario", choices = setNames(SCEN$id[ok], SCEN$label[ok]))),
                 column(6, selectInput("ex_lab", "Dataset", choices = c("Lift" = "effect", "No lift" = "null")))),
        plotOutput("example_plot", height = "260px")),
      div(class = "empty", tags$b("No results yet"), br(),
          span(class = "note", "Pick the methods on the left and press Evaluate methods.")))
  }

  output$example_plot <- renderPlot({
    req(input$ex_sc, input$ex_lab)
    d <- panels_dir(store_dir(input$ex_sc, input$ex_lab, input$effect))
    f <- list.files(file.path(d, input$ex_sc, input$ex_lab), pattern = "^panel_.*\\.parquet$", full.names = TRUE)
    req(length(f) > 0)
    df <- as.data.frame(arrow::read_parquet(sort(f)[1]))
    tr <- df[df$treated, ]
    many <- length(unique(tr$geo)) > 1   # A5: one thin line per treated geo
    meta <- fromJSON(file.path(d, input$ex_sc, "metadata.json"))
    ggplot() +
      annotate("rect", xmin = meta$treatment_start - 0.5, xmax = meta$treatment_end + 0.5, ymin = -Inf, ymax = Inf, fill = "#EEF2F8") +
      geom_line(data = df[!df$treated, ], aes(date, Y, group = geo), colour = "#C9CFD8", linewidth = 0.3) +
      geom_line(data = tr, aes(date, Y, group = geo), colour = "#2563EB", linewidth = if (many) 0.35 else 0.9, alpha = if (many) 0.6 else 1) +
      labs(x = "Day", y = "Y", caption = "Blue: treated geos. Grey: control geos. Shaded: test period.") +
      theme_minimal(base_size = 13)
  })

  progress_ui <- function() {
    counts <- all_counts(); n2 <- 2 * rv$run_n
    elapsed <- as.numeric(difftime(Sys.time(), rv$started, units = "secs"))
    e0 <- rv$start_est; e <- estimate()
    frac <- if (e0$total > 0) max(0, min(1, 1 - e$total / e0$total)) else 1
    left <- if (frac > 0.02) elapsed * (1 - frac) / frac else e$wall
    new_done <- e0$fits - e$fits
    hdr <- tags$tr(tags$th("Method", style = "width:25%"),
                   lapply(rv$run_scen, function(s) tags$th(SCEN$short[SCEN$id == s])))
    rows <- lapply(rv$run_meth, function(k) {
      tool <- METH$tool[METH$key == k]
      tags$tr(tags$th(METH$label[METH$key == k]), lapply(rv$run_scen, function(s) {
        if (not_applicable(k, s)) return(tags$td(class = "na", "n/a"))
        v <- min(n2, done_count(counts, s, tool))
        if (v >= n2) return(tags$td(class = "done", paste("✓", fmt_n(v))))
        if (v == 0) return(tags$td(class = "todo", sprintf("0 / %s", fmt_n(n2))))
        tags$td(class = "prog", sprintf("%s / %s", fmt_n(v), fmt_n(n2)),
                div(class = "bar", span(style = sprintf("width:%d%%", round(100 * v / n2)))))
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
      tags$table(class = "pg", tags$thead(hdr), tags$tbody(rows)),
      p(class = "note", style = "margin-top:8px", sprintf("Each cell counts %s no lift + %s lift datasets. Results are stored as they finish, so a stopped run resumes where it left off.", fmt_n(rv$run_n), fmt_n(rv$run_n))),
      if (length(rv$errors)) div(class = "warnnote", lapply(rv$errors, div)))
  }

  # ── Results ──
  metrics <- reactive({
    req(rv$state == "done")
    x <- isolate(stored())
    x <- x[x$label == "effect" & x$scenario %in% rv$run_scen & x$key %in% rv$run_meth & x$done > 0, ]
    res <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
      # run_tools.py stores a failed fit as a row without an estimate
      r <- results_at(x$file[i], x$key[i], x$scenario[i], rv$run_alpha)
      r[r$ok & r$iteration <= rv$run_n, ]
    }))
    if (is.null(res)) res <- data.frame(scenario = character(0), tool = character(0), iteration = integer(0), coverage = logical(0), significant = logical(0))
    agg <- do.call(rbind, lapply(split(res, list(res$scenario, res$tool), drop = TRUE), function(g)
      data.frame(scenario = g$scenario[1], tool = g$tool[1], n = nrow(g),
                 coverage = mean(g$coverage, na.rm = TRUE), power = mean(g$significant, na.rm = TRUE))))
    if (is.null(agg)) agg <- data.frame(scenario = character(0), tool = character(0), n = integer(0), coverage = numeric(0), power = numeric(0))
    grid <- expand.grid(key = rv$run_meth, scenario = rv$run_scen, stringsAsFactors = FALSE)
    grid$tool <- METH$tool[match(grid$key, METH$key)]
    grid$method <- factor(METH$label[match(grid$key, METH$key)], levels = rev(METH$label))
    grid$scen_label <- factor(SCEN$short[match(grid$scenario, SCEN$id)], levels = SCEN$short)
    out <- merge(grid, agg, by = c("scenario", "tool"), all.x = TRUE)
    out$na <- mapply(not_applicable, out$key, out$scenario)
    out
  })

  bar_chart <- function(m, col, fill, ref = NULL) {
    m$val <- 100 * m[[col]]
    m$lab <- ifelse(m$na, "n/a", ifelse(is.na(m$val), "–", sprintf("%.0f%%", m$val)))
    m$val[is.na(m$val)] <- 0
    g <- ggplot(m, aes(x = val, y = method)) +
      geom_col(fill = fill, width = 0.65) +
      geom_text(aes(label = lab), hjust = -0.15, size = 3.4) +
      facet_wrap(~scen_label, nrow = 1) +
      scale_x_continuous(limits = c(0, 125), breaks = c(0, 50, 100), labels = function(x) paste0(x, "%")) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 13) +
      theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
            strip.text = element_text(face = "bold", hjust = 0))
    if (!is.null(ref)) g <- g + geom_vline(xintercept = ref, linetype = "dashed", colour = "#1B1F24")
    g
  }

  output$cov_plot <- renderPlot(bar_chart(metrics(), "coverage", "#2563EB", 100 * (1 - rv$run_alpha)))
  output$pow_plot <- renderPlot(bar_chart(metrics(), "power", "#C2410C"))

  output$dl_csv <- downloadHandler(
    filename = function() sprintf("coverage_power_lift_%s_alpha_%s.csv", effect_tag(input$effect), fmt_alpha(rv$run_alpha)),
    content = function(file) {
      m <- metrics(); m$alpha <- rv$run_alpha
      write.csv(m[, c("scenario", "method", "n", "alpha", "coverage", "power")], file, row.names = FALSE)
    })

  results_ui <- function() {
    h <- 70 + 34 * length(rv$run_meth)
    failed <- metrics(); failed$n[is.na(failed$n)] <- 0
    failed <- failed[!failed$na & failed$n < rv$run_n, ]
    tagList(
      div(style = "display:flex;justify-content:space-between;align-items:baseline;flex-wrap:wrap",
        h3(sprintf("Results · %s datasets per cell", fmt_n(rv$run_n)), style = "margin-top:0"),
        downloadButton("dl_csv", "Download results (CSV)")),
      p(class = "note", sprintf("%s reused from stored results, %s new in %s. All stored in %s.",
                                fmt_n(rv$start_est$reused), fmt_n(rv$start_est$fits), fmt_dur(rv$finished_in),
                                short_path(DATA))),
      if (length(rv$errors)) div(class = "warnnote", lapply(rv$errors, div)),
      if (nrow(failed)) div(class = "warnnote", sprintf(
        "Some lift fits gave no estimate and are left out of the charts: %s. Re-evaluate them to try again.",
        paste(sprintf("%s in %s (%s of %s)", METH$short[match(failed$key, METH$key)], failed$scenario,
                      vapply(rv$run_n - failed$n, fmt_n, ""), fmt_n(rv$run_n)), collapse = ", "))),
      div(class = "card", h4(sprintf("Coverage of the %s interval", fmt_level(rv$run_alpha)), style = "margin-top:0"),
          span(class = "note", sprintf("Lift datasets. Dashed line: nominal %s.", fmt_level(rv$run_alpha))),
          plotOutput("cov_plot", height = paste0(h, "px"))),
      div(class = "card", h4(sprintf("Power at a %s%% lift", effect_tag(input$effect)), style = "margin-top:0"),
          span(class = "note", sprintf("Share of lift datasets where the %s interval excludes zero (alpha %s).", fmt_level(rv$run_alpha), fmt_alpha(rv$run_alpha))),
          plotOutput("pow_plot", height = paste0(h, "px"))))
  }
}

shinyApp(ui, server)
