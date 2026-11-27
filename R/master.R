## =============================================================================
## MASTER.R
##
## Replication package for "The moment is here: a generalized class of
## estimators for fuzzy regression discontinuity designs", Lane (2025).
##
## Runs the R replication end to end:
##   1. Empirical application (application/run_application.R)
##      -> main table CSVs and the bandwidth-sensitivity figure
##   2. Monte Carlo simulations (simulations/run_simulations.R)
##      -> simulation summary and diagnostics CSVs
##   3. LaTeX simulation tables (simulations/make_sim_tables.py, needs Python)
##
## Run from RStudio (the working directory is set automatically), or from a
## terminal in this folder:   Rscript master.R
## =============================================================================


## ---- 1. SETTINGS ------------------------------------------------------------

RUN_APPLICATION <- TRUE
RUN_SIMULATIONS <- TRUE     # the long step: see README for runtimes
RUN_TABLES      <- TRUE     # needs Python with pandas
INSTALL_MISSING <- TRUE     # install missing R packages before running

## Simulation settings (number of replications, designs, cores, the AR block)
## are set in simulations/config.R, application settings
## at the top of application/run_application.R.


## ---- 2. WORKING DIRECTORY ---------------------------------------------------

## The first directory that contains simulations/run_simulations.R is used.
candidate_dirs <- function() {
  dirs <- character(0)
  # source("path/to/master.R"), including RStudio's Source button
  for (i in rev(seq_len(sys.nframe()))) {
    f <- sys.frame(i)$ofile
    if (!is.null(f)) { dirs <- c(dirs, dirname(normalizePath(f))); break }
  }
  # Rscript master.R
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirs <- c(dirs, dirname(normalizePath(f[1])))
  # master.R open in the RStudio editor
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(p) && basename(p) == "master.R") dirs <- c(dirs, dirname(p))
  }
  c(dirs, getwd())  # the current working directory
}
is_root <- function(d) file.exists(file.path(d, "simulations", "run_simulations.R"))

ROOT <- Filter(is_root, candidate_dirs())[1]
# ROOT <- "path/to/R/replication/folder"   # set by hand if the line above fails

if (is.na(ROOT))
  stop("Cannot locate the replication folder: setwd() to the folder containing ",
       "master.R and run source(\"master.R\"), or set ROOT by hand above.", call. = FALSE)
setwd(ROOT)

start_time <- Sys.time()


## ---- 3. PACKAGES ------------------------------------------------------------

cran_pkgs <- c("foreign", "rdrobust", "RhpcBLASctl", "remotes")
if (INSTALL_MISSING) {
  for (p in cran_pkgs) if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, repos = "https://cloud.r-project.org")
  if (!requireNamespace("RDHonest", quietly = TRUE))
    remotes::install_github("kolesarm/RDHonest")
  if (!requireNamespace("LambdaFRD", quietly = TRUE))
    remotes::install_github("stuart-lane/LambdaFRD", subdir = "R")
}
for (p in c("foreign", "rdrobust", "RDHonest", "LambdaFRD"))
  if (!requireNamespace(p, quietly = TRUE))
    stop("Package '", p, "' is not installed (set INSTALL_MISSING <- TRUE).", call. = FALSE)
cat("Package versions:\n")
for (p in c("LambdaFRD", "rdrobust", "RDHonest"))
  cat(sprintf("  %-10s %s\n", p, as.character(packageVersion(p))))


## ---- 4. HELPERS -------------------------------------------------------------

## Source a script from inside its own folder (the scripts use relative paths).
run_script <- function(folder, file) {
  cat("\n", strrep("=", 70), "\n Running ", file.path(folder, file), "\n",
      strrep("=", 70), "\n", sep = "")
  old <- setwd(file.path(ROOT, folder))
  on.exit(setwd(old))
  t0 <- Sys.time()
  source(file, echo = FALSE)
  as.numeric(difftime(Sys.time(), t0, units = "hours"))
}

format_hours <- function(hours) {
  m <- round(hours * 60)
  sprintf("%d hours %d minutes", m %/% 60, m %% 60)
}

find_python <- function() {
  for (cmd in c("python", "python3", "py")) {
    p <- Sys.which(cmd)
    if (nzchar(p)) return(p)
  }
  ""
}

timings <- c()


## ---- 5. EMPIRICAL APPLICATION -----------------------------------------------

if (RUN_APPLICATION)
  timings["Application"] <- run_script("application", "run_application.R")


## ---- 6. MONTE CARLO SIMULATIONS ---------------------------------------------

if (RUN_SIMULATIONS)
  timings["Simulations"] <- run_script("simulations", "run_simulations.R")


## ---- 7. LATEX SIMULATION TABLES ---------------------------------------------

if (RUN_TABLES) {
  py <- find_python()
  if (!nzchar(py)) {
    warning("Python not found on PATH: run 'python make_sim_tables.py' in ",
            "simulations/ by hand to build the LaTeX tables.", call. = FALSE)
  } else {
    cat("\nBuilding LaTeX simulation tables\n")
    status <- system2(py, c(shQuote(file.path(ROOT, "simulations", "make_sim_tables.py")),
                            shQuote(file.path(ROOT, "simulations", "output"))))
    if (status != 0L) warning("make_sim_tables.py failed (exit status ", status, ").", call. = FALSE)
  }
}


## ---- 8. SUMMARY -------------------------------------------------------------

setwd(ROOT)
total <- as.numeric(difftime(Sys.time(), start_time, units = "hours"))
capture.output(sessionInfo(), file = "sessionInfo.txt")

cat("\n", strrep("=", 60), "\n", sep = "")
cat("R replication finished\n")
cat(strrep("-", 60), "\n", sep = "")
cat("Start time:      ", format(start_time), "\n")
cat("End time:        ", format(Sys.time()), "\n")
cat("Total runtime:   ", format_hours(total), "\n")
for (nm in names(timings)) cat(sprintf("  %-15s %s\n", nm, format_hours(timings[[nm]])))
cat("Cores detected:  ", parallel::detectCores(), "\n")
cat("OS:              ", Sys.info()[["sysname"]], Sys.info()[["release"]], "\n")
cat("R version:       ", R.version.string, "\n")
cat("Outputs:          application/output/, simulations/output/\n")
cat(strrep("=", 60), "\n", sep = "")
