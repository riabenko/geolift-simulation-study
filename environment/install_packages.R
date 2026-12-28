#!/usr/bin/env Rscript
# Install R dependencies for geo-simulation-v2
# Pinned to commit SHAs used in the simulation for reproducibility.

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}

# geoliftlocal — a changed version of causewise 3.0.1 (GeoLift continued under a
# new name, same GeoLift() API, augsynth's ASCM code built in), pinned to a commit
# of https://github.com/riabenko/causewise. It has C++ code, so it needs a
# compiler: Xcode command line tools on macOS, Rtools on Windows, r-base-dev on
# Debian and Ubuntu. Only the four GeoLift methods need it, so a failure here
# doesn't stop the rest. To install it from a folder, set GEOLIFTLOCAL to it.
GEOLIFTLOCAL_COMMIT <- "4b96e37cdd038b5c8b7be6fe6e4cb9aaed3ad0f9"
tryCatch(
  if (nzchar(Sys.getenv("GEOLIFTLOCAL"))) {
    remotes::install_local(Sys.getenv("GEOLIFTLOCAL"), upgrade = "never", force = TRUE)
  } else {
    remotes::install_github(paste0("riabenko/causewise@", GEOLIFTLOCAL_COMMIT), upgrade = "never")
  },
  error = function(e) message("geoliftlocal was not installed: ", conditionMessage(e))
)

# CausalImpact 1.4.1 — pinned for reproducibility
# Note: originally specified as 1.2.4 but that version was archived from CRAN.
# 1.4.1 is the version installed and used for all results in this study.
remotes::install_version("CausalImpact", version = "1.4.1",
                         repos = "https://cloud.r-project.org", upgrade = "never")

# zoo — time series objects required by CausalImpact
if (!requireNamespace("zoo", quietly = TRUE)) {
  install.packages("zoo", repos = "https://cloud.r-project.org")
}

# arrow for parquet I/O (used by generate_panels.R)
if (!requireNamespace("arrow", quietly = TRUE)) {
  install.packages("arrow", repos = "https://cloud.r-project.org")
}

# jsonlite for R<->Python communication
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  install.packages("jsonlite", repos = "https://cloud.r-project.org")
}

# The Shiny app
for (pkg in c("shiny", "processx")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

# Additional R packages (plotting and data manipulation)
for (pkg in c("dplyr", "ggplot2", "ggtext", "patchwork", "labeling")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

if (requireNamespace("geoliftlocal", quietly = TRUE)) {
  cat("geoliftlocal version:", as.character(packageVersion("geoliftlocal")), "\n")
} else {
  cat("geoliftlocal is NOT installed: the app will run without the four GeoLift methods.\n")
}
cat("CausalImpact version:", as.character(packageVersion("CausalImpact")), "\n")
cat("bsts version:", as.character(packageVersion("bsts")), "\n")
cat("BoomSpikeSlab version:", as.character(packageVersion("BoomSpikeSlab")), "\n")
cat("zoo version:", as.character(packageVersion("zoo")), "\n")
