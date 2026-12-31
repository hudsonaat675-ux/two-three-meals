check_inputs <- function(scope) {
  required <- character()
  if ("nhanes" %in% scope) {
    components <- function(files, cycles) {
      file.path(
        Sys.getenv("NHANES_DIR"),
        as.vector(outer(files, cycles, function(f, c) paste0(f, "_", c, ".XPT")))
      )
    }
    required <- c(
      required,
      components(c("DEMO", "DR1TOT", "DR2TOT", "DR1IFF", "DR2IFF", "DIQ", "GHB"), LETTERS[5:10]),
      components(c("BMX", "SMQ", "PAQ", "MCQ"), LETTERS[5:10]),
      components("DXX", LETTERS[7:10]),
      components("MGX", c("G", "H")),
      file.path(
        Sys.getenv("WWEIA_DIR"),
        paste0("WWEIA", c("0708", "0910", "1112", "1314", "1516", "1718"), "_foodcat_FNDDS.xlsx")
      )
    )
  }
  if ("charls" %in% scope) {
    required <- c(
      required,
      file.path(
        Sys.getenv("CHARLS_ROOT"),
        c(
          "harm/H_CHARLS_D_Data.dta",
          "2011/data/PSU.dta",
          "2011/data/health_status_and_functioning.dta",
          "2011/data/Blood_20140429.dta",
          "2011/data/biomarkers.dta",
          "2013/data/Health_Status_and_Functioning.dta",
          "2013/data/Biomarker.dta",
          "2015/data/Blood.dta",
          "2015/data/Biomarker.dta"
        )
      )
    )
  }
  if ("wave6" %in% scope) {
    required <- c(
      required,
      file.path(
        Sys.getenv("CHARLS_W6"),
        "data",
        c("Sample_Infor.tsv", "Health_Status_and_Functioning.tsv", "Weights.tsv")
      )
    )
  }
  info <- file.info(required)
  missing <- required[is.na(info$size) | info$isdir | info$size == 0 | file.access(required, 4) != 0]
  if (length(missing)) {
    stop("Missing, empty or unreadable inputs. See README.md and config.R.\n", paste(missing, collapse = "\n"))
  }
}
