# Run from the repository root. See README.md for access and file names.
# Each entry opens a clean R process. The runner never downloads data.
if (!file.exists("config.R") || !file.exists("R/check_inputs.R")) {
  stop("Run Rscript --vanilla run_all.R from the repository root.")
}

stages <- list(
  nhanes = c("01_us", "01f_tables", "muscle/us", "muscle/dxa"),
  charls = c("02_charls", "muscle/grip", "muscle/chair", "muscle/chair_time",
             "muscle/paired_checks"),
  wave6 = "03_wave6"
)
dependencies <- list(
  nhanes = c("data.table", "haven", "readxl", "survey", "tidyselect"),
  charls = c("haven", "mice", "sandwich", "tidyselect"),
  wave6 = "data.table"
)

# Inspect the execution order or check just the inputs for one analysis.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[[1L]] else "all"
allowed <- c("all", "plan", "check", names(stages), "validate")
if (!mode %in% allowed || length(args) > 2L ||
    (length(args) == 2L && (mode != "check" || !args[2] %in% names(stages)))) {
  stop("Choose one of ", paste(allowed, collapse = ", "),
       ". Only check accepts a second argument (nhanes, charls or wave6).")
}
if (mode == "plan") {
  for (stage in names(stages)) {
    cat(stage, "\n")
    for (id in stages[[stage]]) {
      cat("  R/", id, ".R\n", sep = "")
      if (id == "01_us") {
        cat("    01b_models -> 01c_checks -> 01d_offsets -> 01e_stable_intake\n")
      }
    }
  }
  cat("validate\n  R/validate.R\n")
  quit(save = "no")
}
if (mode == "validate") {
  source("R/validate.R")
  quit(save = "no")
}

scope <- if (length(args) == 2L) args[2] else if (mode %in% names(stages)) mode else names(stages)
source("config.R")
source("R/check_inputs.R")
pkgs <- unique(unlist(dependencies[scope], use.names = FALSE))
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install the missing packages first: ", paste(missing_pkgs, collapse = ", "))
}
check_inputs(scope)
if (mode == "check") {
  message("Required packages and input files found.")
  quit(save = "no")
}

dir.create("logs", showWarnings = FALSE)
dir.create("results/muscle", recursive = TRUE, showWarnings = FALSE)
versions <- vapply(pkgs, function(x) as.character(packageVersion(x)), character(1))
writeLines(c(R.version.string, paste(names(versions), versions)),
           file.path("logs", paste0("versions_", mode, ".txt")))

run_script <- function(id) {
  script <- paste0("R/", id, ".R")
  log_file <- paste0("logs/", gsub("/", "_", id), ".log")
  message("  ", script)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script),
                    stdout = log_file, stderr = log_file)
  if (status != 0L) stop("Failed at ", script, ". See ", log_file)
}

for (stage in scope) {
  message("Running ", stage)
  for (id in stages[[stage]]) run_script(id)
}
if (mode == "all") source("R/validate.R")
message("Finished ", mode)
