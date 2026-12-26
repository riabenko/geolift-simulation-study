# End-to-end test of app/app.R with shiny::testServer.
# Run from the study root:  Rscript app/test_app.R [n_datasets] [workers] [methods]
# methods is an optional subset such as ci,tbr,sdid. Subsets use separate data
# folders, so they can run at the same time; the checks of the study results,
# re-evaluation and settings (steps 4-7) need ci and tbr.
# Runs 2 datasets per scenario first, then raises to n_datasets (default 4).
# Uses its own data folder (data/app_test_*) and copy of tools.yaml, so stored
# runs and the study's files are untouched.
suppressPackageStartupMessages(library(shiny))
args <- commandArgs(trailingOnly = TRUE)
N1 <- 2
N2 <- max(N1 + 1, if (length(args) >= 1) as.integer(args[1]) else 4)
W <- if (length(args) >= 2) as.integer(args[2]) else 4
ALL <- c("bc", "iid", "jk", "bp", "ci", "cpy", "tbr", "sdid")
all_meth <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else ALL
stopifnot(all(all_meth %in% ALL))
cheap <- all(c("ci", "tbr") %in% all_meth)
DATA <- file.path(normalizePath("."), "data", paste(c("app_test", if (length(all_meth) < length(ALL)) all_meth), collapse = "_"))
unlink(DATA, recursive = TRUE)
CFG <- tempfile(fileext = ".yaml"); invisible(file.copy("config/tools.yaml", CFG))
Sys.setenv(GEOSIM_ROOT = normalizePath("."), GEOSIM_DATA = DATA, GEOSIM_CONFIG = CFG)
scen <- c("A1", "A4", "A5")
CELLS <- length(all_meth) * length(scen) - sum(c("sdid", "bp") %in% all_meth)   # synthdid in A5 and block placebo in A4 are n/a
check <- function(ok, msg) { cat(if (isTRUE(ok)) "PASS" else "FAIL", "-", msg, "\n"); if (!isTRUE(ok)) quit(status = 1) }
rows <- function(f) jsonlite::stream_in(textConnection(readLines(f)), verbose = FALSE)

if (cheap) testServer(shinyAppDir("app"), {
  session$setInputs(scen = c("A1", "A2", "A3", "A4", "A5"), meth = ALL, effect = 7.5, n_iter = 1000, workers = 9, alpha = 0.05)
  cat("\n== Study results ==\n")
  e <- estimate()
  cat(sprintf("  study setting: %s new fits, %s reused, ≈ %.1f h\n", e$fits, e$reused, e$wall / 3600))
  check(e$reused == 32000, "32,000 study results reused at 7.5% / 1,000 datasets (4 tools, A1–A4)")
  check(e$fits == 44000, "44,000 fits left: A5, the GeoLift variants and synthdid")
  session$setInputs(effect = 10)
  check(estimate()$reused == 16000, "at another lift the 16,000 null results are still reused")
  session$setInputs(effect = 7.5, alpha = 0.1)
  check(estimate()$reused == 8000 && estimate()$fits == 68000, "at alpha 0.1 the 8,000 TBR results are rescaled; the other study results need one more fit")
  session$setInputs(alpha = 0.05, n_iter = 100)
  check(estimate()$reused == 3200, "a smaller N counts only its own iterations")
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
  files <- function() { x <- selected(stored()); setNames(x$file, paste(x$cell, x$label)) }
  panel_files <- function(its) list.files(DATA, pattern = sprintf("^panel_000[%s]\\.parquet$", its), recursive = TRUE, full.names = TRUE)
  archives <- function() list.files(DATA, pattern = "^archived_.*jsonl$", recursive = TRUE, full.names = TRUE)
  # every selected results file holds each of iterations 1..n once, with an estimate
  complete <- function(n) all(vapply(files(), function(f) { x <- rows(f); identical(sort(x$iteration), seq_len(n)) && !anyNA(x$att_level) }, NA))

  cat("\n== 1. Fresh run, N =", N1, "==\n")
  session$setInputs(scen = scen, meth = all_meth, effect = 6.5, n_iter = 10000, workers = W, alpha = 0.05)
  press("generate"); check(generated(), "more than 9,999 datasets are refused (seeds would overlap)")
  session$setInputs(n_iter = N1)
  e <- estimate()
  cat(sprintf("  %s fits, ≈ %.1f min\n", e$fits, e$wall / 60))
  check(e$reused == 0 && e$fits == 2 * N1 * CELLS, "fresh estimate counts every fit except n/a cells")
  press("generate")
  check(!generated() && length(modals) == 0, "Generate panels starts at once when nothing is stored")
  wait_until(generated, "panels generated")
  check(all(panels_ok()[scen]), "panels stored for A1, A4, A5")
  md <- jsonlite::fromJSON(file.path(app$store_dir("A1", "effect", 6.5), "panels/A1/metadata.json"))
  check(abs(md$effect_sizes$effect - 0.065) < 1e-9, "lift panels use the 6.5% effect")
  press("evaluate")
  check(rv$state == "running" && length(modals) == 0, "Evaluate methods starts at once when nothing is stored")

  check(length(rv$queue) + (!is.null(rv$job)) == 2 * CELLS, "one job per scenario, method and null/lift")
  html <- as.character(output$main$html)
  check(grepl("Finished datasets by method and scenario", html) && (CELLS == length(all_meth) * length(scen) || grepl("n/a", html)), "progress table with n/a cells shown")
  check(is.null(output$runtime_box$html) || !nzchar(output$runtime_box$html), "runtime box hidden while running")
  wait_until(finished, "all methods finished")
  check(no_errors(), "no job failed")
  check(complete(N1), "every applicable cell has an estimate for every dataset")
  m <- metrics()
  check(all(m$n[!m$na] == N1) && all(is.na(m$n[m$na])), "charts have every applicable cell; n/a cells are empty")
  html <- as.character(output$main$html)
  check(grepl("Coverage of the 95% interval", html) && grepl("Power at a 6.5% lift", html), "charts shown after finish")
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
  check(!grepl("synthdid", sub(".*A5:", "", stored_text(stored_cells()))), "n/a cells are not listed")
  check(grepl(sprintf("%d of the %d selected fits are new", 2 * (N2 - N1) * CELLS, 2 * N2 * CELLS), last_modal()), "dialog says how many fits are new")
  press("eval_continue", reuse_results = "reuse")
  wait_until(finished, "missing fits finished")
  check(no_errors() && complete(N2), sprintf("every cell has iterations 1–%d once, none twice", N2))
  check(identical(files(), old_files) && all(mapply(function(f, l) identical(readLines(f)[seq_along(l)], l), old_files, old_lines)), "results for iterations 1–2 were not run again")
  m <- metrics()
  print(m[order(m$scenario, m$key), c("scenario", "key", "n", "coverage", "power", "na")], row.names = FALSE)
  check(all(m$n[!m$na] == N2), "charts use the bigger sample")
  png(file.path(DATA, "test_coverage.png"), 1200, 420); print(bar_chart(m, "coverage", "#2563EB", 95)); dev.off()
  png(file.path(DATA, "test_power.png"), 1200, 420); print(bar_chart(m, "power", "#C2410C")); dev.off()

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
  grid_meth <- setdiff(all_meth, c("bp", "tbr", "sdid"))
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
  check(is.null(rv$job) && all(m10$n[!m10$na] == N1) && all((m10$power >= m05$power & m10$coverage <= m05$coverage)[!m10$key %in% c("bc", "iid")], na.rm = TRUE), "charts at alpha 0.1: power not lower, coverage not higher")
  html <- as.character(output$main$html)
  check(grepl("Coverage of the 90% interval", html) && grepl("nominal 90%", html) && grepl("alpha 0.1", html), "chart texts say 90%")
  # Results without an alphas file, like the ones imported from the study
  kept <- lapply(app$alphas_file(gfiles), readLines); md5 <- tools::md5sum(files())
  unlink(app$alphas_file(gfiles)); session$setInputs(alpha = 0.05); session$setInputs(alpha = 0.1); rv$results_tick <- rv$results_tick + 1; session$flushReact()
  e <- estimate()
  check(e$fits == G * N1 && e$reused == 2 * N1 * CELLS - G * N1, "without it, only the methods that cannot be rescaled need fits")
  if (G) {
    check(grepl("have to run once more", output$runtime_box$html) && !grepl("have to run once more.*(TBR|synthdid|block placebo)", output$runtime_box$html), "the runtime box lists the methods to run")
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

  cat("\n== 5. Another effect size shares the null datasets ==\n")
  session$setInputs(effect = 8)
  check(panels_have()[["A1"]] == N1 && estimate()$reused == 2 * N1, "null panels and results are stored already, lift ones are not")
  mt <- file.mtime(panel_files("12"))[grepl("/null/", panel_files("12"))]
  press("generate"); press("gen_continue", reuse = "reuse")
  wait_until(generated, "lift panels generated")
  check(panels_ok()[["A1"]] && identical(mt, file.mtime(panel_files("12"))[grepl("/null/", panel_files("12"))]), "only lift panels were generated")
  session$setInputs(effect = 6.5)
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
