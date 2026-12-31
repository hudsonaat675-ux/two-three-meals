# NHANES public-use files, 2007-2018. One row per person except in DR1IFF/DR2IFF.
# Use unmodified XPT files. Variable labels can change across releases. Read numeric codes.
data.table::setDTthreads(2)
key <- c("Year", "seqn")

checkkey <- function(x, y, k = key) {
  stopifnot(nrow(x) > 0, all(x$Year == y), !anyNA(x[k]), !anyDuplicated(x[k]))
}

codes <- function(y, file, vars) {
  suffix <- LETTERS[match(y, sprintf("%d-%d", seq(2007, 2017, 2), seq(2008, 2018, 2))) + 4L]
  stopifnot(!is.na(suffix))
  name <- paste0(toupper(file), "_", suffix, ".XPT")
  dir <- Sys.getenv("NHANES_DIR")
  if (!nzchar(dir)) {
    stop("Set NHANES_DIR to the directory containing the public XPT files.")
  }
  path <- file.path(dir, name)
  if (!file.exists(path)) {
    stop("Missing ", name, ". See the public file list in README.md.")
  }
  fields <- toupper(c("seqn", vars))
  raw <- haven::read_xpt(path, col_select = tidyselect::all_of(fields))
  # haven represents the time of an eating occasion as elapsed seconds since midnight.
  stopifnot(all(vapply(raw, function(x) is.numeric(x) || inherits(x, "difftime"), logical(1))))
  x <- as.data.frame(lapply(raw[fields], as.numeric))
  names(x) <- tolower(fields)
  data.frame(Year = y, x, check.names = FALSE)
}

demographics <- function(y) {
  x <- codes(y, "DEMO", c("ridageyr", "riagendr", "ridreth1", "dmdeduc2", "sdmvstra", "sdmvpsu"))
  stopifnot(
    all(na.omit(x$riagendr) %in% 1:2),
    all(na.omit(x$ridreth1) %in% 1:5),
    all(na.omit(x$dmdeduc2) %in% c(1:5, 7, 9))
  )
  # Adult education codes 7 and 9 are refusals and unknown responses.
  demo <- data.frame(
    x[key],
    age = x$ridageyr,
    sex = c("male", "female")[x$riagendr],
    race = c(
      "Mexican American",
      "Other Hispanic",
      "Non-Hispanic White",
      "Non-Hispanic Black",
      "Other or multiracial"
    )[x$ridreth1],
    education = c(
      "Below grade 9",
      "Grades 9 to 11",
      "High school or GED",
      "Some college or associate degree",
      "College or above"
    )[x$dmdeduc2],
    sdmvstra = x$sdmvstra,
    sdmvpsu = x$sdmvpsu
  )
  # Explicit reference categories keep dummy coding independent of system collation.
  demo$education <- factor(
    demo$education,
    levels = c(
      "Grades 9 to 11",
      "College or above",
      "High school or GED",
      "Below grade 9",
      "Some college or associate degree"
    )
  )
  demo$race <- factor(
    demo$race,
    levels = c(
      "Mexican American",
      "Non-Hispanic Black",
      "Non-Hispanic White",
      "Other Hispanic",
      "Other or multiracial"
    )
  )
  demo$sex <- factor(demo$sex, levels = c("female", "male"))
  demo
}

food_records <- function(y, day) {
  prefix <- paste0("dr", day)
  fields <- paste0(
    prefix,
    c("iline", "ifdcd", "_030z", "_020", "ikcal", "iprot", "drstz", "icarb", "ifibe", "isugr")
  )
  x <- codes(y, paste0(prefix, "iff"), fields)
  names(x)[-(1:2)] <- c(
    "line",
    "food.code",
    "occ",
    "clock",
    "kcal",
    "prot",
    "status",
    "carb",
    "fiber",
    "sugars"
  )
  checkkey(x, y, c(key, "line"))
  x
}

daily_totals <- function(y, day) {
  prefix <- paste0("dr", day)
  fields <- c("wtdr2d", paste0(prefix, c("drstz", "day", "tkcal", "tprot", "tcarb")))
  x <- codes(y, paste0(prefix, "tot"), fields)
  names(x)[-(1:2)] <- c("wtdr2d", "status", "weekday", "kcal", "protein", "carb")
  checkkey(x, y)
  x$ok <- x$status %in% 1 & is.finite(x$kcal) & x$kcal > 0 & is.finite(x$protein)
  stopifnot(all(x$weekday[x$ok] %in% 1:7))
  # Survey coding starts on Sunday. Friday, Saturday and Sunday form the weekend.
  x$wk <- as.numeric(x$weekday %in% c(6, 7, 1))
  x
}

anthropometry <- function(y) {
  x <- codes(y, "BMX", c("bmxht", "bmxwt"))
  data.frame(x[key], height = x$bmxht, weight = x$bmxwt)
}
