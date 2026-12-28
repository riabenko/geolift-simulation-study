#!/usr/bin/env Rscript
# Runs many wrapper calls in one R session, so that R and the packages are
# started and loaded only once. Used by run_tools.py.
#
# Each line on stdin is a JSON array: a script and its arguments, as they would
# follow `Rscript`. The scripts run unchanged. Before each one the workspace is
# emptied, the random number state included, as in a new session. After each one
# a line "WORKER_DONE ok" or "WORKER_DONE error" goes to stdout. Ends with stdin.

local({
  jobs <- file("stdin", "r")
  repeat {
    job <- readLines(jobs, n = 1)
    if (length(job) == 0) break
    job <- jsonlite::fromJSON(job)
    rm(list = ls(globalenv(), all.names = TRUE), envir = globalenv())
    # What the scripts read their arguments with
    assign("commandArgs", local({ given <- job[-1]; function(trailingOnly = FALSE) given }), envir = globalenv())
    done <- tryCatch({
      source(job[1], local = globalenv())
      "ok"
    }, error = function(e) { message(conditionMessage(e)); "error" })
    cat("\nWORKER_DONE ", done, "\n", sep = "")
    flush(stdout())
  }
})
