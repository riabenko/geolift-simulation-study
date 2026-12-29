# End-to-end test of app/app.R with shiny::testServer.
# Run from the study root:  Rscript app/test_app.R [n_datasets] [workers] [methods]
# methods is an optional subset such as ci,tbr,sdid. Subsets use separate data
# folders, so they can run at the same time; the checks of the study results,
# re-evaluation and settings (steps 4-7) need ci and tbr.
# Runs the lifts 0 and 6.5% with 2 datasets each first, then raises to n_datasets (default 4).
# Uses its own data folder (data/app_test_*) and copy of tools.yaml, so stored
# runs and the study's files are untouched.
suppressPackageStartupMessages(library(shiny))
args <- commandArgs(trailingOnly = TRUE)
N1 <- 2
N2 <- max(N1 + 1, if (length(args) >= 1) as.integer(args[1]) else 4)
W <- if (length(args) >= 2) as.integer(args[2]) else 4
ALL <- c("bc", "iid", "jk", "bpa", "ci", "cpy", "tbr", "sdid")
all_meth <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else ALL
stopifnot(all(all_meth %in% ALL))
cheap <- all(c("ci", "tbr") %in% all_meth) && requireNamespace("geoliftlocal", quietly = TRUE)   # the study-result counts include the GeoLift methods
DATA <- file.path(normalizePath("."), "data", paste(c("app_test", if (length(all_meth) < length(ALL)) all_meth), collapse = "_"))
unlink(DATA, recursive = TRUE)
CFG <- tempfile(fileext = ".yaml"); invisible(file.copy("config/tools.yaml", CFG))
Sys.setenv(GEOSIM_ROOT = normalizePath("."), GEOSIM_DATA = DATA, GEOSIM_CONFIG = CFG)
scen <- c("A1", "A4", "A5", "A6", "A7", "A9")
CELLS <- length(all_meth) * length(scen) - ("sdid" %in% all_meth)   # synthdid in A9 is n/a
check <- function(ok, msg) { cat(if (isTRUE(ok)) "PASS" else "FAIL", "-", msg, "\n"); if (!isTRUE(ok)) quit(status = 1) }
rows <- function(f) jsonlite::stream_in(textConnection(readLines(f)), verbose = FALSE)

if (cheap) testServer(shinyAppDir("app"), {
  session$setInputs(scen = c("A1", "A2", "A3", "A4", "A8"), meth = ALL, lift_from = 0, lift_to = 7.5, lift_step = 7.5, lift_extra = "", n_iter = 1000, workers = 9, alpha = 0.05)
  cat("\n== Study results ==\n")
  app <- parent.env(environment(start_evaluation))
  check(identical(vapply(app$data_settings()[c(1:6, 8)], `[[`, "", "hash"), c(A1 = "f3c92e19", A2 = "80289d56", A3 = "c5624a52", A4 = "7782a2a2", A5 = "39545a0e", A6 = "47a20a30", A8 = "e6ee16dd")), "A1–A6 and A8 keep their data folders, so stored runs are found")
  check(identical(vapply(app$method_settings()[1:3], `[[`, "", "hash"), c(geolift = "03aaadd2", geolift_iid = "9e044f1a", geolift_jackknife = "aa388876")), "GeoLift methods on geoliftlocal use the results stored with causewise")
  d <- formals(geoliftlocal::GeoLift)
  doc <- readLines(file.path(app$ROOT, "METHODS.md"))
  check(any(grepl(sprintf("`iid`: %s random shuffles", app$fmt_n(d$ns)), doc, fixed = TRUE)) && any(grepl(sprintf("| %d within 6 RMS", d$grid_size), doc, fixed = TRUE)), "METHODS.md gives geoliftlocal's defaults")
  html <- as.character(app$method_details_ui())
  check(all(vapply(app$METH$label, function(x) grepl(paste0("<summary>", x, "</summary>"), html, fixed = TRUE), NA)) && length(html) == 1 && !grepl("c(\"", html, fixed = TRUE), "the Details pop-up describes every method")
  e <- estimate()
  cat(sprintf("  study setting: %s new fits, %s reused, ≈ %.1f h\n", e$fits, e$reused, e$wall / 3600))
  check(e$reused == 16000, "16,000 study results reused at 7.5% / 1,000 datasets (2 tools, A1–A4; not CausalPy and CausalImpact, whose settings changed)")
  check(e$fits == 62000, "62,000 fits left: A8, CausalPy, CausalImpact, the GeoLift variants and synthdid")
  session$setInputs(lift_to = 10, lift_step = 10)
  check(estimate()$reused == 8000, "at another lift the 8,000 null results are still reused")
  session$setInputs(lift_to = 7.5, lift_step = 7.5, alpha = 0.1)
  check(estimate()$reused == 8000 && estimate()$fits == 70000, "at alpha 0.1 the 8,000 TBR results are rescaled; the other study results need one more fit")
  session$setInputs(alpha = 0.05, n_iter = 100)
  check(estimate()$reused == 1600, "a smaller N counts only its own iterations")
  session$setInputs(lift_to = 5, lift_step = 1)
  check(identical(lifts(), c(0, 1, 2, 3, 4, 5)) && estimate()$reused == 800 && estimate()$fits == 6 * 100 * 39 - 800, "the range 0 to 5% reuses the study's results at 0")
  session$setInputs(lift_extra = "7.5, 10%")
  check(identical(lifts(), c(0, 1, 2, 3, 4, 5, 7.5, 10)) && estimate()$reused == 1600, "other lifts are added to the range, and 7.5 finds its results")
  session$setInputs(lift_to = 7.5, lift_step = 2.5, lift_extra = "")
  check(identical(vapply(lifts(), app$store_name, ""), c("null", "lift_2.5", "lift_5", "lift_7.5")) && estimate()$reused == 1600, "the default range, 0 to 7.5% by 2.5%, uses the folders null and lift_7.5")
  html <- as.character(app$ui); shows <- function(id, v) grepl(sprintf('id="%s"[^>]*value="%s"', id, v), html)
  check(shows("lift_from", 0) && shows("lift_to", 7.5) && shows("lift_step", 2.5) && shows("n_iter", 200) && shows("alpha", 0.1), "and it is what the app starts with")
  session$setInputs(lift_to = 0.3, lift_step = 0.1, lift_extra = "0.3 0.1")
  check(identical(vapply(lifts(), app$store_name, ""), c("null", "lift_0.1", "lift_0.2", "lift_0.3")), "small steps give clean, unique folder names")
  bad <- function(...) { session$setInputs(...); !is.null(lifts_in()$error) && grepl("warnnote", output$lift_note$html) }
  check(bad(lift_extra = "abc") && bad(lift_extra = "-1") && bad(lift_extra = "", lift_step = 0) && bad(lift_step = 0.001) && bad(lift_step = 1, lift_from = -1) &&
        bad(lift_from = 5, lift_to = 3) && bad(lift_to = NA) && !bad(lift_from = 0, lift_to = 5), "invalid ranges are refused with a message")
  session$setInputs(lift_from = 3, lift_to = 3)
  check(identical(lifts(), 3), "From = To gives a single lift")
})
unlink(DATA, recursive = TRUE)
Sys.setenv(GEOSIM_STUDY_RESULTS = "none")   # from here on start from nothing

testServer(shinyAppDir("app"), {
  app <- parent.env(environment(start_evaluation))   # top level of app.R
  # MockShinySession drops modals; keep them so their text can be checked
  modals <- list(); presses <- 0
  session$sendModal <- function(type, message) if (type == "show") modals[[length(modals) + 1]] <<- as.character(message$html)
  last_modal <- function() if (length(modals)) modals[[length(modals)]] else ""
  press <- function(id, ...) {
    presses <<- presses + 1
    do.call(session$setInputs, c(list(...), setNames(list(presses), id)))
  }
  wait_until <- function(cond, what, max_s = 4 * 3600) {
    t0 <- Sys.time()
    while (!cond()) {
      if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > max_s) check(FALSE, paste("timed out:", what))
      Sys.sleep(1); session$elapse(1000)
    }
    cat(sprintf("  %s after %.0f s\n", what, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  generated <- function() is.null(rv$gen)
  finished <- function() rv$state == "done"
  no_errors <- function() { if (length(rv$errors)) cat("  errors:", rv$errors, sep = "\n  "); length(rv$errors) == 0 }
  files <- function() { x <- selected(stored()); setNames(x$file, paste(x$cell, x$lift)) }
  panel_files <- function(its) list.files(DATA, pattern = sprintf("^panel_000[%s]\\.parquet$", its), recursive = TRUE, full.names = TRUE)
  archives <- function() list.files(DATA, pattern = "^archived_.*jsonl$", recursive = TRUE, full.names = TRUE)
  # every selected results file holds each of iterations 1..n once, with an estimate
  complete <- function(n) all(vapply(files(), function(f) { x <- rows(f); identical(sort(x$iteration), seq_len(n)) && !anyNA(x$att_level) }, NA))

  cat("\n== 1. Fresh run, N =", N1, "==\n")
  session$setInputs(scen = scen, meth = all_meth, lift_from = 0, lift_to = 6.5, lift_step = 6.5, lift_extra = "", n_iter = 10000, workers = W, alpha = 0.05)
  press("generate"); check(generated(), "more than 9,999 datasets are refused (seeds would overlap)")
  session$setInputs(n_iter = N1)
  e <- estimate()
  cat(sprintf("  %s fits, ≈ %.1f min\n", e$fits, e$wall / 60))
  check(e$reused == 0 && e$fits == 2 * N1 * CELLS, "fresh estimate counts every fit except n/a cells")
  press("generate")
  check(!generated() && length(modals) == 0, "Generate panels starts at once when nothing is stored")
  order_of <- vapply(rv$gen$todo, function(j) paste(j$args[which(j$args == "--effect_labels") + 1], j$args[which(j$args == "--scenarios") + 1]), "")
  started <- length(rv$gen$running)   # these have left the waiting list
  check(length(order_of) > length(scen) && identical(unname(order_of), c(paste("null", scen), paste("effect", scen))[-seq_len(started)]), "panels are generated by lift, then by scenario")
  wait_until(generated, "panels generated")
  check(all(panels_ok()[scen]), "panels stored for A1, A4, A5, A6, A7, A9")
  slopes <- app$data_settings()$A5$params$dgp
  check(slopes$trend_slope == 0 && slopes$trend_slope_range == 0.001 && is.null(app$data_settings()$A1$params$dgp$trend_slope_range), "A5 has a trend range around zero, A1 has none")
  ar <- app$data_settings()$A6$params$dgp
  check(ar$trend_slope == 0 && ar$autocorrelation == 0.9 && app$data_settings()$A1$params$dgp$autocorrelation == 0.3, "A6 has no trend and an autocorrelation of 0.9, A1 has 0.3")
  md <- jsonlite::fromJSON(file.path(app$store_dir("A1", 6.5), "panels/A1/metadata.json"))
  check(abs(md$effect_sizes$effect - 0.065) < 1e-9, "lift panels use the 6.5% effect")
  press("evaluate")
  check(rv$state == "running" && length(modals) == 0, "Evaluate methods starts at once when nothing is stored")

  check(length(rv$queue) + (!is.null(rv$job)) == 2 * CELLS, "one job per scenario, method and lift")
  jobs <- c(rv$job$name, vapply(rv$queue, `[[`, "", "name"))
  want <- unlist(lapply(c("0%", "6.5%"), function(l) lapply(scen, function(s) lapply(app$METH$key[app$METH$key %in% all_meth], function(k)
    if (!app$not_applicable(k, s)) sprintf("%s in %s at %s lift", app$METH$short[app$METH$key == k], s, l)))))
  check(identical(jobs, want), "jobs run by lift, then by scenario, then by method")
  html <- as.character(output$main$html)
  check(grepl("Finished datasets by method and scenario", html) && (CELLS == length(all_meth) * length(scen) || grepl("n/a", html)) && lengths(regmatches(html, gregexpr("class=\"sq( full)?\"", html))) == 2 * CELLS, "progress table with a bar per lift and n/a cells shown")
  check(is.null(output$runtime_box$html) || !nzchar(output$runtime_box$html), "runtime box hidden while running")
  wait_until(finished, "all methods finished")
  check(no_errors(), "no job failed")
  check(complete(N1), "every applicable cell has an estimate for every dataset")
  m <- metrics()
  check(all(m$n[!m$na] == N1) && all(is.na(m$n[m$na])), "charts have every applicable cell; n/a cells are empty")
  html <- as.character(output$main$html)
  check(grepl("Coverage of the 95% interval, all lifts together", html) && grepl("False positive rate", html) && grepl("Power by lift", html) && grepl("false positive rate", html), "charts shown after finish")
  check(!grepl("gave no estimate", html) && !grepl("Finished datasets by method", html), "no failed fits, progress table gone")
  check(is.null(output$eval_button$html) || !grepl("Evaluate", output$eval_button$html), "no evaluate-again button")

  cat("\n== 2. Raise to N =", N2, "==\n")
  old_panels <- panel_files("12"); old_mtime <- file.mtime(old_panels)
  old_files <- files(); old_lines <- lapply(old_files, readLines)
  session$setInputs(n_iter = N2)
  check(rv$state == "setup", "a new N returns to setup")
  e <- estimate()
  check(e$reused == 2 * N1 * CELLS && e$fits == 2 * (N2 - N1) * CELLS, "only the added datasets count as new fits")
  check(!any(panels_ok()[scen]) && all(panels_have()[scen] == 2 * N1), "the first panels count as stored")
  press("generate")
  check(generated() && grepl(sprintf("A1 (%d of %d)", 2 * N1, 2 * N2), last_modal(), fixed = TRUE), "Generate shows the dialog with the stored panels")
  press("gen_continue", reuse = "reuse")
  wait_until(generated, "missing panels generated")
  check(all(panels_ok()[scen]), "all panels stored")
  check(identical(old_mtime, file.mtime(old_panels)), "panels 1–2 were not generated again")
  ref <- tempfile("ref")
  processx::run(file.path(R.home("bin"), "Rscript"), c("src/R/generate_panels.R", "--n_iterations", N2, "--scenarios", paste(scen, collapse = ","),
                "--output_base", ref, "--effect", 0.065), wd = Sys.getenv("GEOSIM_ROOT"))
  a <- panel_files("1-9"); b <- file.path(ref, sub(".*/panels/", "", a))
  check(length(a) == 2 * N2 * length(scen) && identical(unname(tools::md5sum(a)), unname(tools::md5sum(b))),
        sprintf("panels added in two steps are byte-identical to %d generated at once", N2))
  press("evaluate")
  check(rv$state == "setup" && grepl("Some results are already stored", last_modal()), "Evaluate shows the dialog")
  check(grepl(stored_text(stored_cells()), last_modal(), fixed = TRUE) && grepl(sprintf("(%d of %d)", 2 * N1, 2 * N2), last_modal(), fixed = TRUE), "dialog lists the stored combinations")
  a9 <- grep("^A9:", strsplit(stored_text(stored_cells()), "; ")[[1]], value = TRUE)
  check(!any(grepl("synthetic", a9)), "n/a cells are not listed")
  check(grepl(sprintf("%d of the %d selected fits are new", 2 * (N2 - N1) * CELLS, 2 * N2 * CELLS), last_modal()), "dialog says how many fits are new")
  press("eval_continue", reuse_results = "reuse")
  wait_until(finished, "missing fits finished")
  check(no_errors() && complete(N2), sprintf("every cell has iterations 1–%d once, none twice", N2))
  check(identical(files(), old_files) && all(mapply(function(f, l) identical(readLines(f)[seq_along(l)], l), old_files, old_lines)), "results for iterations 1–2 were not run again")
  m <- metrics()
  print(m[c("scenario", "key", "lift", "n", "rejected", "coverage", "width", "na")], row.names = FALSE, digits = 3)
  check(all(m$n[!m$na] == N2), "charts use the bigger sample")
  check(nrow(m) == 2 * length(all_meth) * length(scen) && identical(sort(unique(m$lift)), c(0, 6.5)), "one row per scenario, method and lift")
  # Recompute one cell from the stored lines
  x <- selected(stored()); x <- x[x$key == all_meth[1] & x$scenario == "A1" & x$lift == 6.5, ]; f <- rows(x$file)
  if (all_meth[1] == "cpy") f$significant <- f$ci_lower_level > 0 | f$ci_upper_level < 0   # the app uses the level interval
  one <- m[m$key == all_meth[1] & m$scenario == "A1" & m$lift == 6.5, ]
  check(abs(one$rejected - mean(f$significant)) < 1e-9 && abs(one$coverage - mean(f$coverage)) < 1e-9 &&
        abs(one$width - median(100 * (f$ci_upper_level - f$ci_lower_level) / (f$true_att_level / 0.065))) < 1e-6, "rates and width match the stored fits")
  w <- app$wilson(20, 200)
  check(all(abs(c(w$lo, w$hi) - prop.test(20, 200, correct = FALSE)$conf.int) < 1e-9), "error bars are Wilson limits")
  b <- summaries(); one <- b[b$key == all_meth[1] & b$scenario == "A1", ]
  x <- selected(stored()); x <- x[x$key == all_meth[1] & x$scenario == "A1", ]; f <- do.call(rbind, lapply(x$file, function(p) rows(p)[c("iteration", "coverage", "significant", "ci_lower_level", "ci_upper_level")]))
  at0 <- rows(x$file[x$lift == 0]); if (all_meth[1] == "cpy") at0$significant <- at0$ci_lower_level > 0 | at0$ci_upper_level < 0
  check(nrow(b) == length(all_meth) * length(scen) && one$n_coverage == 2 * N2 && abs(one$coverage - mean(f$coverage)) < 1e-9 &&
        abs(one$fpr - mean(at0$significant)) < 1e-9, "coverage over all lifts and the false positive rate match the stored fits")
  one <- tempfile(fileext = ".jsonl")   # CausalPy: percent and level interval disagree
  writeLines('{"iteration": 1, "att_level": 5, "att_pct": 0.05, "ci_lower": -0.001, "ci_upper": 0.1, "ci_lower_level": 0.1, "ci_upper_level": 10, "true_att_pct": 0, "true_att_level": 0, "coverage": false, "significant": false}', one)
  check(app$results_at(one, "cpy", "A1", 0.05)$significant && !app$results_at(one, "ci", "A1", 0.05)$significant, "CausalPy's significance comes from its level interval")
  h <- rep(c(TRUE, FALSE), c(180, 20)); same <- app$wilson_clustered(rep(h, 5), rep(1:200, 5)); one <- app$wilson(180, 200)
  check(abs(same$lo - one$lo) < 1e-3 && abs(same$hi - one$hi) < 1e-3, "lifts that give the same answers don't narrow the limits")
  set.seed(1); h <- runif(1000) < 0.9; ind <- app$wilson_clustered(h, rep(1:200, 5)); one <- app$wilson(sum(h), 1000)
  check(abs((ind$hi - ind$lo) / (one$hi - one$lo) - 1) < 0.2 && app$wilson_clustered(rep(TRUE, 1000), rep(1:200, 5))$lo < 0.99, "independent lifts do, and a share of 100% keeps its limits")
  for (n in c("power", "coverage", "fpr", "bias")) { png(file.path(DATA, sprintf("test_%s.png", n)), 1100, 630, res = 84); print(get(paste0(n, "_chart"))()); dev.off() }
  csv <- read.csv(output$dl_csv)
  check(nrow(csv) == 2 * CELLS && all(csv$n == N2) && all(c("lift_pct", "rejection_rate", "coverage", "median_width_pct", "open_ended", "coverage_all_lifts", "false_positive_rate") %in% names(csv)), "the CSV has one row per scenario, method and lift")
  check(grepl("Show the numbers", output$pow_table$html), "the numbers are shown as a table too")
  shown_page <- as.character(output$main$html)
  if (any(c("bc", "iid") %in% all_meth)) {
    s <- switches()
    check(nrow(s) == 3 * sum(c("bc", "iid") %in% all_meth) * length(scen) && all(s$n[!is.na(s$lift)] == if ("jk" %in% all_meth) N2 else 0), "switches to jackknife+: one row per lift and one for all lifts, checked where jackknife+ is stored")
    check(grepl("How often GeoLift switched", shown_page) && grepl("Based on 0 of", shown_page) == !("jk" %in% all_meth), "the results page shows them, and says how many fits could be checked")
    tb <- output$jk_table$html; all_l <- s[is.na(s$lift), ]
    check(!grepl("jk_plot", shown_page) && lengths(regmatches(tb, gregexpr("<tr", tb))) == 1 + length(unique(s$key)) && lengths(regmatches(tb, gregexpr("<td", tb))) == nrow(all_l) &&
            all(vapply(all_l$switched, function(v) grepl(if (is.na(v)) "–" else sprintf("<td>%.1f%%</td>", 100 * v), tb, fixed = TRUE), NA)), "as a table: methods in rows, scenarios in columns, one percentage each")
    if ("iid" %in% all_meth && "jk" %in% all_meth) {   # iid conformal stores its own mark at alpha 0.05
      x <- selected(stored()); x <- x[x$key == "iid", ]; mark <- unlist(lapply(x$file, function(p) rows(p)$ci_fallback_jackknife))
      check(abs(sum(s$switched[s$key == "iid" & !is.na(s$lift)] * N2) - sum(mark)) < 1e-9, "and they match the marks that iid conformal stores")
      check("switched_to_jackknife" %in% names(csv), "the CSV has them")
    }
  } else check(!grepl("How often GeoLift switched", shown_page) && !"switched_to_jackknife" %in% names(csv), "no table of switches to jackknife+ without a conformal method")
  a <- data.frame(iteration = 1:4, lo = c(-1, -1, -Inf, -1), hi = c(2, 2, 3, 2)); b <- data.frame(iteration = 3:1, lo = c(-1, -1, -1), hi = c(3, 2.5, 2))
  bs <- app$bias_stats(c(-1, 3, -1, 3, NA), c(1, 2, 1, 2, 3))
  check(all(abs(c(bs$bias - 1, bs$bias_hi - 1 - 2 * qt(0.975, 1), bs$rmse - sqrt(5))) < 1e-9) && is.na(app$bias_stats(NA, 1)$bias), "bias and RMSE: datasets count once however many lifts they have, failed fits are left out")
  x <- selected(stored()); x <- x[x$key == all_meth[1] & x$scenario == "A1" & x$lift == 6.5, ]; f <- rows(x$file); v <- csv[csv$scenario == "A1" & csv$lift_pct == 6.5 & csv$method == app$METH$label[app$METH$key == all_meth[1]], ]
  check(abs(v$rmse_sales_per_day - sqrt(mean((f$att_level - f$true_att_level)^2))) < 1e-6 && abs(v$bias_sales_per_day - mean(f$att_level - f$true_att_level)) < 1e-6 && abs(v$treated_sales_per_day - mean(f$true_att_level / f$true_att_pct)) < 1e-6, "they come straight from the stored estimates")
  check(grepl("RMSE", output$bias_table$html) && grepl("Average sales per day", output$bias_table$html) && all(csv$rmse_sales_per_day >= abs(csv$bias_sales_per_day) - 1e-9), "the numbers under the bias chart and the CSV columns are there")
  er <- errors(); bx <- ggplot2::layer_data(bias_chart(), 2)
  check(nrow(er) == CELLS * N2 && nrow(bx) == CELLS && is.list(output$bias_plot), "the bias chart has one box per method and scenario, each dataset once")
  check(max(er$spread) < 0.01 && grepl("It doesn't depend on the size of the lift", shown_page, fixed = TRUE), "errors are the same at every lift, and the title says so")
  at <- vapply(c("Bias of the estimated lift", "<h4[^>]*>False positive rate", "Coverage of the", "Power by lift"), function(x) regexpr(x, shown_page)[[1]], 1)
  check(all(at > 0) && !is.unsorted(at) && !grepl("wid_plot", shown_page) && grepl("Show the median interval widths", output$wid_table$html), "charts in order: bias, false positives, coverage, power; widths as numbers only")
  check(length(bx$xmiddle) == CELLS && max(abs(sort(bx$xmiddle) - sort(as.numeric(tapply(er$error, paste(er$key, er$scenario), median))))) < 1e-9, "and the boxes show the medians")
  b1 <- csv[csv$lift_pct == 0, ]; b2 <- csv[csv$lift_pct == 6.5, ]
  check(identical(paste(b1$scenario, b1$method), paste(b2$scenario, b2$method)) && max(abs(b1$bias_sales_per_day - b2$bias_sales_per_day)) < 0.05, "a method's bias is the same at every lift")
  check(identical(app$switched_to_jackknife(a, b), c(TRUE, FALSE, FALSE, NA)), "a switch means both limits equal those of jackknife+")
  session$setInputs(ex_sc = "A1", ex_lift = "6.5"); check(is.list(output$example_plot), "the example panel is drawn at the chosen lift")
  session$setInputs(show_meth = all_meth[1]); check(all(shown()$key == all_meth[1]) && nrow(metrics()) == nrow(m), "methods can be hidden in the charts")
  session$setInputs(show_meth = all_meth)

  cat("\n== 3. Back to N =", N1, "==\n")
  md5 <- tools::md5sum(files())
  session$setInputs(n_iter = N1)
  check(all(panels_ok()[scen]) && estimate()$fits == 0 && estimate()$reused == 2 * N1 * CELLS, "nothing to generate or run")
  press("evaluate")
  check(rv$state == "setup" && grepl("no new fits to run", last_modal()) && grepl(sprintf(if (length(all_meth) > 1) "(%d each)" else "(%d)", 2 * N1), last_modal(), fixed = TRUE), "dialog says everything is stored")
  press("eval_continue", reuse_results = "reuse")
  wait_until(finished, "reuse finished", max_s = 30)
  check(is.null(rv$job) && identical(md5, tools::md5sum(files())) && length(archives()) == 0, "reuse runs nothing and leaves the results untouched")
  m <- metrics()
  check(all(m$n[!m$na] == N1) && grepl("Coverage of the 95% interval", as.character(output$main$html)), "charts show the first 2 datasets from stored results")

  cat("\n== 3b. Alpha 0.05 -> 0.10 -> 0.05, N =", N1, "==\n")
  grid_meth <- setdiff(all_meth, c("tbr", "sdid"))
  G <- sum(!vapply(seq_along(files()), function(i) app$can_rescale(selected(stored())$key[i]), NA))   # results files with an alphas file
  gfiles <- Filter(function(f) app$needs_alphas(app$METH$key[startsWith(basename(f), paste0(app$METH$tool, "_")) & nchar(app$METH$tool) == nchar(sub("_[0-9a-f]{8}\\.jsonl$", "", basename(f)))], 0.1), files())
  check(length(gfiles) == G && all(file.exists(app$alphas_file(gfiles))), "every fit of the other methods stored its interval at all alphas")
  if (G) check(identical(strsplit(readLines(app$alphas_file(gfiles[1]), 1), ",")[[1]][5:64], paste0("lower_", app$ALPHAS)), "the app and run_tools.py use the same alphas")
  m05 <- metrics()
  session$setInputs(alpha = 0.12)
  session$setInputs(alpha = 0.123)
  check(is.na(alpha_in()), "an alpha that is not stored is refused")
  session$setInputs(alpha = 0.1)
  check(rv$state == "setup" && estimate()$fits == 0 && estimate()$reused == 2 * N1 * CELLS, "alpha 0.1 comes from stored results: nothing to run")
  check(grepl("Nothing to run", output$runtime_box$html) && grepl("computed from the stored fits", output$runtime_box$html), "the runtime box says so")
  press("evaluate"); press("eval_continue", reuse_results = "reuse")
  wait_until(finished, "alpha 0.1 finished", max_s = 30)
  m10 <- metrics()   # conformal: its jackknife+ fallback is more frequent, and wider, at a larger alpha
  check(is.null(rv$job) && all(m10$n[!m10$na] == N1) && all((m10$rejected >= m05$rejected & m10$coverage <= m05$coverage)[!m10$key %in% c("bc", "iid")], na.rm = TRUE), "charts at alpha 0.1: power not lower, coverage not higher")
  html <- as.character(output$main$html)
  check(grepl("Coverage of the 90% interval", html) && grepl("nominal 90%", html) && grepl("alpha 0.1", html), "chart texts say 90%")
  check(is.null(output$main$html) || !grepl("no limit on one or both sides", html) || sum(m10$open, na.rm = TRUE) > 0, "the note on open-ended intervals only shows when there are some")
  if ("bc" %in% all_meth) {
    # Block p-values can't be below 1 / number of days, so nothing is rejected at 0.005
    session$setInputs(alpha = 0.005)
    press("evaluate"); press("eval_continue", reuse_results = "reuse")
    wait_until(finished, "alpha 0.005 finished", max_s = 30)
    m <- metrics(); m <- m[m$key == "bc", ]
    check(all(m$open == N1 & m$coverage == 1 & m$rejected == 0 & is.infinite(m$width)), "alpha 0.005: every block conformal interval has no limits, covers and shows no effect")
    check(grepl(sprintf("no limit on one or both sides.*block conformal in A1 \\(%d of %d\\)", 2 * N1, 2 * N1), as.character(output$main$html)), "the results page says so")
    check(all(read.csv(output$dl_csv)$open_ended >= 0), "the CSV counts them")
    # The same at the alpha of the fit: a null bound with its mark
    f <- files()[1]; x <- readLines(f); one <- tempfile(fileext = ".jsonl")
    writeLines(c(sub('"ci_lower_level": [-0-9.]+', '"ci_lower_level": null, "ci_open_lower": true', x[1]), x[2]), one)
    r <- app$results_at(one, "bc", "A1", 0.05)
    check(identical(r$open, c(TRUE, FALSE)) && all(r$ok), "a marked fit counts as open-ended, not as failed")
    session$setInputs(alpha = 0.1)
    press("evaluate"); press("eval_continue", reuse_results = "reuse")
    wait_until(finished, "alpha 0.1 again", max_s = 30)
  }
  # Results without an alphas file, like the ones imported from the study
  kept <- lapply(app$alphas_file(gfiles), readLines); md5 <- tools::md5sum(files())
  unlink(app$alphas_file(gfiles)); session$setInputs(alpha = 0.05); session$setInputs(alpha = 0.1); rv$results_tick <- rv$results_tick + 1; session$flushReact()
  e <- estimate()
  check(e$fits == G * N1 && e$reused == 2 * N1 * CELLS - G * N1, "without it, only the methods that cannot be rescaled need fits")
  if (G) {
    check(grepl("have to run once more", output$runtime_box$html) && !grepl("have to run once more.*(TBR|synthetic)", output$runtime_box$html), "the runtime box lists the methods to run")
    if (e$reused > 0) {
      press("evaluate")
      check(grepl("have to run once more", last_modal()), "the dialog lists them too")
      press("eval_continue", reuse_results = "reuse")
    } else press("evaluate")
    wait_until(finished, "missing alphas finished")
    check(no_errors() && identical(md5, tools::md5sum(files())), "the stored alpha 0.05 results are untouched")
    first <- function(l) sort(l[app$line_iteration(l) %in% seq_len(N1)])
    check(all(mapply(function(f, l) identical(sort(readLines(f)[-1]), first(l[-1])), app$alphas_file(gfiles), kept)), "the fits that ran again give the same intervals")
    check(isTRUE(all.equal(metrics(), m10)), "and the same charts")
    for (i in seq_along(kept)) writeLines(kept[[i]], app$alphas_file(gfiles[i]))
  }
  session$setInputs(alpha = 0.05)
  check(estimate()$fits == 0, "back at alpha 0.05 nothing has to run")
  press("evaluate"); press("eval_continue", reuse_results = "reuse")
  wait_until(finished, "alpha 0.05 finished", max_s = 30)
  check(isTRUE(all.equal(metrics(), m05)), "and the charts are as before")

  if (!cheap) { cat("ALL TESTS PASSED\n"); quit(status = 0) }

  cat("\n== 4. Re-evaluate TBR and CausalImpact in A1, N =", N1, "==\n")
  all_files <- files()
  session$setInputs(scen = "A1", meth = c("ci", "tbr"))
  mine <- files(); before <- lapply(mine, rows); others <- setdiff(all_files, mine); md5 <- tools::md5sum(others)
  press("evaluate")
  check(grepl(sprintf("A1: CausalImpact, TBR (%d each)", 2 * N1), last_modal(), fixed = TRUE), "dialog lists only the selected combinations")
  press("eval_continue", reuse_results = "rerun")
  check(rv$state == "running" && rv$start_est$fits == 2 * 2 * N1 && rv$start_est$reused == 0, "re-evaluate runs the chosen fits again")
  check(length(archives()) == 4 && all(vapply(archives(), function(f) identical(sort(rows(f)$iteration), seq_len(N1)), NA)), "the chosen results, iterations 1–2 only, are archived")
  arch <- list.files(DATA, pattern = "^archived_.*_alphas.csv$", recursive = TRUE, full.names = TRUE)
  check(length(arch) == 2 && all(vapply(arch, function(f) identical(sort(app$line_iteration(readLines(f)[-1])), seq_len(N1)), NA)), "and so are CausalImpact's intervals at the other alphas")
  wait_until(finished, "re-evaluation finished")
  est <- function(x) x$att_level[order(x$iteration)]
  check(no_errors() && complete(N2), "archived fits were run again; the larger sample is whole")
  check(isTRUE(all.equal(lapply(lapply(mine, rows), est), lapply(before, est))), "re-evaluated estimates match the archived ones")
  check(identical(md5, tools::md5sum(others)), "all other results are untouched")

  cat("\n== 5. Another range shares the datasets at lift 0 ==\n")
  session$setInputs(lift_to = 8, lift_step = 8)
  check(panels_have()[["A1"]] == N1 && estimate()$reused == 2 * N1, "panels and results at 0 are stored already, those at 8% are not")
  mt <- file.mtime(panel_files("12"))[grepl("/null/", panel_files("12"))]
  press("generate"); press("gen_continue", reuse = "reuse")
  wait_until(generated, "lift panels generated")
  check(panels_ok()[["A1"]] && identical(mt, file.mtime(panel_files("12"))[grepl("/null/", panel_files("12"))]), "only panels at 8% were generated")
  a <- as.data.frame(arrow::read_parquet(file.path(app$store_dir("A1", 0), "panels/A1/null/panel_0001.parquet")))
  b <- as.data.frame(arrow::read_parquet(file.path(app$store_dir("A1", 8), "panels/A1/effect/panel_0001.parquet")))
  k <- a$treated & a$date > 90
  check(identical(a[!k, ], b[!k, ]) && isTRUE(all.equal(b$Y[k], 1.08 * a$Y[k])), "a dataset is the same at every lift, apart from the lift itself")
  session$setInputs(lift_extra = "6.5")
  check(estimate()$fits == 2 * N1 && estimate()$reused == 4 * N1, "three lifts: only the one at 8% has to run")
  session$setInputs(lift_to = 6.5, lift_step = 6.5, lift_extra = "")
  check(panels_ok()[["A1"]] && estimate()$fits == 0, "going back to 6.5% finds its runs again")

  cat("\n== 6. Changing a method's settings and back ==\n")
  yaml <- readLines(CFG)
  old <- files(); md5 <- tools::md5sum(old)
  writeLines(sub("confidence_level: 0.95", "confidence_level: 0.80", yaml), CFG)
  session$elapse(5000)
  new <- files()
  changed <- old != new
  check(all(changed == grepl("google_mm", names(old))), "new TBR settings give TBR new results files; CausalImpact keeps its own")
  check(estimate()$fits == 2 * N1 && estimate()$reused == 2 * N1, "only TBR has to run")
  press("evaluate"); press("eval_continue", reuse_results = "reuse")
  wait_until(finished, "TBR with new settings finished")
  check(no_errors() && all(vapply(new[changed], function(f) nrow(rows(f)) == N1, NA)), "TBR ran with the new settings")
  width <- function(f) { x <- rows(f); x <- x[x$iteration <= N1, ]; x <- x[order(x$iteration), ]; x$ci_upper_level - x$ci_lower_level }
  check(all(unlist(lapply(new[changed], width)) < unlist(lapply(old[changed], width))), "the 80% intervals are narrower, so the new settings were used")
  check(identical(md5, tools::md5sum(old)), "the results for the old settings stay as they are")
  p <- jsonlite::fromJSON(file.path(dirname(new[changed][1]), "params.json"))
  k <- sub("\\.jsonl$", "", basename(c(old[changed][1], new[changed][1])))
  check(p[[k[1]]]$config$confidence_level == 0.95 && p[[k[2]]]$config$confidence_level == 0.8, "params.json lists the settings of both files")
  writeLines(sub("^google_mm:", "# a comment\ngoogle_mm:", yaml), CFG)
  session$setInputs(workers = W + 1); session$elapse(5000)
  check(identical(files(), old) && estimate()$fits == 0, "switching back (with a new comment) reuses the old results")

  cat("\n== 7. Changing the data settings and back ==\n")
  root <- app$ROOT; dirs <- vapply(scen, app$scenario_dir, "")
  alt <- tempfile("root"); dir.create(alt); file.copy(file.path(root, c("src", "config")), alt, recursive = TRUE)
  g <- file.path(alt, "src/R/generate_panels.R"); code <- readLines(g)
  writeLines(sub("^  A4 = list\\(total_days = 45, pre_days = 30\\)", "  A4 = list(total_days = 50, pre_days = 35)", code), g)
  app$ROOT <- alt; session$elapse(5000)
  check(identical(unname(dirs != vapply(scen, app$scenario_dir, "")), scen == "A4"), "a new A4 pre-period gives only A4 a new folder")
  writeLines(sub("trend_slope_range = 0.001)", "trend_slope_range = 0.002)", code, fixed = TRUE), g); session$elapse(5000)
  check(identical(unname(dirs != vapply(scen, app$scenario_dir, "")), scen == "A5"), "a new trend range gives only A5 a new folder")
  writeLines(sub("autocorrelation = 0.9)", "autocorrelation = 0.8)", code, fixed = TRUE), g); session$elapse(5000)
  check(identical(unname(dirs != vapply(scen, app$scenario_dir, "")), scen == "A6"), "a new autocorrelation gives only A6 a new folder")
  writeLines(sub("^master_seed <- 42", "master_seed <- 43", code), g); session$elapse(5000)
  check(identical(dirs, vapply(scen, app$scenario_dir, "")), "the master seed is not part of the folder names")
  check(jsonlite::fromJSON(file.path(dirs[1], "params.json"))$master_seed == 42, "params.json records the master seed")
  writeLines(sub("^noise_level <- [0-9.]+", "noise_level <- 0.123", code), g); session$elapse(5000)
  check(all(dirs != vapply(scen, app$scenario_dir, "")) && !any(panels_ok()[scen]) && estimate()$reused == 0, "a new noise level gives every scenario a new folder")
  app$ROOT <- root; session$elapse(5000)
  check(identical(dirs, vapply(scen, app$scenario_dir, "")) && all(panels_ok()["A1"]) && estimate()$fits == 0, "switching back finds the old runs")
  check(all(file.exists(file.path(dirs, "params.json"))), "params.json lists the data settings")
  cat("ALL TESTS PASSED\n")
})
