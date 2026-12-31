# Input locations relative to the directory containing run_all.R.
# Set environment variables outside the repository to keep local paths private.
# The wave 6 directory follows CHARLS_ROOT unless CHARLS_W6 is set separately.
input_dir <- function(key, default) {
  value <- Sys.getenv(key, unset = default)
  if (!nzchar(trimws(value))) stop(key, " is empty. Supply a directory or unset it.")
  path.expand(value)
}

Sys.setenv(
  NHANES_DIR = input_dir("NHANES_DIR", "inputs/nhanes"),
  WWEIA_DIR = input_dir("WWEIA_DIR", "inputs/wweia"),
  CHARLS_ROOT = input_dir("CHARLS_ROOT", "inputs/charls")
)
Sys.setenv(
  CHARLS_W6 = input_dir("CHARLS_W6", file.path(Sys.getenv("CHARLS_ROOT"), "2021-2023"))
)
