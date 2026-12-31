# CHARLS 2011–2015. Read meal and grip measures and derive analysis samples.
# Shared by grip.R and paired_checks.R. Identifiers are used only in memory.

options(width = 160, stringsAsFactors = FALSE, contrasts = c("contr.treatment", "contr.poly"))
set.seed(20261227)
out <- "results/muscle/grip"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

save_tab <- function(d, f) {
  write.csv(d, file.path(out, paste0(f, ".csv")), row.names = FALSE, na = "")
}

# The adjusted comparisons estimate associations. Unmeasured factors may
# affect both changes in meal frequency and follow-up outcomes.
root <- Sys.getenv("CHARLS_ROOT")
if (!nzchar(root)) {
  stop("Set CHARLS_ROOT to the directory containing harm, 2011, 2013 and 2015.")
}
deps <- c("haven", "tidyselect", "mice", "sandwich")
missing_pkgs <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Missing R packages: ", paste(missing_pkgs, collapse = ", "))
}
stopifnot(dir.exists(root))

read_fields <- function(f, fields) {
  d <- as.data.frame(haven::read_dta(file.path(root, f), col_select = tidyselect::all_of(fields)))
  stopifnot(all(fields %in% names(d)), !anyNA(d$ID), !anyDuplicated(d$ID), all(nzchar(d$ID)))
  d
}

# Insert the additional zero in baseline identifiers and check the result
# against the crosswalk in Harmonized CHARLS D, retaining leading zeros.
id12 <- function(id) {
  stopifnot(all(grepl("^[0-9]{11}$", id)))
  paste0(substr(id, 1L, 9L), "0", substr(id, 10L, 11L))
}
h <- read_fields(
  "harm/H_CHARLS_D_Data.dta",
  c(
    "ID",
    "ID_w1",
    "inw1",
    "r1agey",
    "r1iwy",
    "r3iwstat",
    "communityID",
    "ragender",
    "raeduc_c",
    "h1rural",
    "r1mstat",
    "r1mbmi",
    "r1work",
    "r1smoken",
    "r1drinkl",
    "r1shlta",
    "r1cesd10",
    "r3agey",
    "r1mheight",
    "r1stroke",
    "r1arthre",
    "r1wtrespbiob",
    "r1vgact_c",
    "r1mdact_c",
    unlist(lapply(1:3, function(i) paste0("r", i, c("lgrip1", "rgrip1", "lgrip2", "rgrip2"))))
  )
)
w <- h[h$inw1 %in% 1, ]
stopifnot(!anyDuplicated(w$ID_w1), all(w$ID == id12(w$ID_w1)))
cat("Harmonized CHARLS D wave 1, IDs verified:", nrow(w), "\n")
print(table(w$r1iwy, useNA = "ifany"))
# 2011 Household questionnaire pp. 63,70; 2013 pp. 76,87.
# DA021–DA078 are non-proxy. DA058 asks normal daily meals; snack inclusion and timing are unspecified.
# Codes 1,2,3,4,5,6 = >4,4,3,2,1,<1 respectively. Raw codes run in reverse.
meals <- function(year) {
  f <- if (year == 2011) {
    "2011/data/health_status_and_functioning.dta"
  } else {
    "2013/data/Health_Status_and_Functioning.dta"
  }
  x <- read_fields(f, c("ID", "da058"))
  stopifnot(all(is.na(x$da058) | x$da058 %in% 1:6))
  labels <- attr(x$da058, "labels")
  stopifnot(
    all(1:6 %in% unname(labels)),
    grepl("(^| )4 meals", names(labels)[labels == 2], ignore.case = TRUE),
    grepl("(^| )3 meals", names(labels)[labels == 3], ignore.case = TRUE),
    grepl("(^| )2 meals", names(labels)[labels == 4], ignore.case = TRUE)
  )
  print(table(
    factor(
      as.numeric(x$da058),
      levels = 1:6,
      labels = c(">4 meals", "4 meals", "3 meals", "2 meals", "1 meal", "<1 meal")
    ),
    useNA = "ifany"
  ))
  if (year == 2011) {
    x$ID <- id12(x$ID)
    stopifnot(all(x$ID %in% w$ID))
  }
  stopifnot(!anyDuplicated(x$ID), all(nchar(x$ID) == 12))
  cat(year, "DA058 module N and valid N:", nrow(x), sum(!is.na(x$da058)), "\n")
  v <- as.numeric(x$da058[match(w$ID, x$ID)])
  list(
    present = w$ID %in% x$ID,
    code = v,
    group = factor(ifelse(v >= 4, "<=2", ifelse(v == 3, "3", ">=4")), levels = c("<=2", "3", ">=4"))
  )
}
a <- meals(2011)
b <- meals(2013)
p <- as.data.frame(haven::read_dta(
  file.path(root, "2011/data/PSU.dta"),
  col_select = c("communityID", "province_eng")
))
stopifnot(!anyDuplicated(p$communityID), all(w$communityID == substr(w$ID, 1, 7)))
z <- read_fields(
  "2011/data/health_status_and_functioning.dta",
  c("ID", "da007_1_", "da007_3_", paste0("da014s", 1:4))
)
z <- z[match(w$ID, id12(z$ID)), ]
med <- z$da014s1 %in% 1 | z$da014s2 %in% 2 | z$da014s3 %in% 3
for (k in 1:4) {
  stopifnot(all(is.na(z[[paste0("da014s", k)]]) | z[[paste0("da014s", k)]] %in% k))
}
prov <- p$province_eng[match(w$communityID, p$communityID)]
regions <- list(
  North = c("Beijing", "Tianjin", "Hebei", "Shanxi", "Neimenggu"),
  Northeast = c("Liaoning", "Jilin", "Heilongjiang"),
  East = c("Shanghai", "Jiangsu", "Zhejiang", "Anhui", "Fujian", "Jiangxi", "Shandong"),
  Central = c("Henan", "Hubei", "Hunan"),
  South = c("Guangdong", "Guangxi"),
  Southwest = c("Chongqing", "Sichuan", "Guizhou", "Yunnan"),
  Northwest = c("Shaanxi", "Gansu", "Qinghai", "Xinjiang")
)
reg <- rep(names(regions), lengths(regions))[match(prov, unlist(regions))]
stopifnot(!anyNA(reg))
dx <- ifelse(med, 1L, as.integer(z$da007_3_ == 1))
d <- data.frame(
  cluster = w$communityID,
  hh = substr(w$ID, 1, 9),
  prov = factor(prov),
  region = factor(reg),
  age = as.numeric(w$r1agey),
  woman = as.integer(w$ragender == 2),
  education = cut(
    as.numeric(w$raeduc_c),
    c(0, 1, 4, 5, 10),
    labels = c("None", "PrimaryOrLess", "Middle", "UpperOrMore")
  ),
  rural = as.numeric(w$h1rural),
  partner = ifelse(is.na(w$r1mstat), NA, as.integer(w$r1mstat %in% c(1, 3))),
  smoke = as.numeric(w$r1smoken),
  alcohol = as.numeric(w$r1drinkl),
  work = as.numeric(w$r1work),
  bmi = as.numeric(w$r1mbmi),
  health = as.numeric(w$r1shlta),
  cesd = as.numeric(w$r1cesd10),
  htn = as.integer(z$da007_1_ == 1),
  history = dx,
  no_history = dx %in% 0,
  status = as.numeric(w$r3iwstat),
  first = a$code,
  second = b$code,
  wt = as.numeric(w$r1wtrespbiob),
  height = as.numeric(w$r1mheight),
  arthritis = as.numeric(w$r1arthre),
  stroke = as.numeric(w$r1stroke),
  age15 = as.numeric(w$r3agey),
  moderate = as.numeric(w$r1mdact_c),
  vigorous = as.numeric(w$r1vgact_c)
)
d$bmi[d$bmi < 12 | d$bmi > 60] <- NA
d$alive <- d$status %in% c(1, 4)
age45 <- d$age >= 45 & !is.na(d$age)
meal1 <- age45 & !is.na(d$first)
meal2 <- meal1 & !is.na(d$second)
scope <- meal2 & d$first %in% 3:4 & d$second %in% 3:4
d$height[d$height < 1.2 | d$height > 2.2] <- NA_real_
d$hxKnown <- !is.na(d$history)
d$older <- as.integer(d$age >= 65)
stopifnot(sum(scope) == 12322, sum(scope & d$first == 3) == 10672)
save_tab(
  data.frame(
    step = c("baseline", "age45", "both_meals", "two_or_three", "baseline_three"),
    n = c(nrow(w), sum(age45), sum(meal2), sum(scope), sum(scope & d$first == 3))
  ),
  "flow"
)
readings <- paste0("qc00", 3:6)

# Use the largest valid grip measurement from either hand.
best <- function(M, zero = FALSE, top = 100) {
  M[M < 0 | (!zero & M == 0) | M > top] <- NA_real_
  do.call(pmax, c(as.list(as.data.frame(M)), list(na.rm = TRUE)))
}
qc <- list()
for (i in 1:3) {
  year <- c(2011, 2013, 2015)[i]
  f <- if (i == 1) "2011/data/biomarkers.dta" else paste0(year, "/data/Biomarker.dta")
  t <- read_fields(f, c("ID", readings, "pc001", "qc007", "qc008"))
  if (i == 1) {
    t$ID <- id12(t$ID)
  }
  j <- match(w$ID, t$ID)
  M <- sapply(t[readings], as.numeric)[j, , drop = FALSE]
  K <- sapply(w[paste0("r", i, c("lgrip1", "rgrip1", "lgrip2", "rgrip2"))], as.numeric)
  G <- best(M)
  mismatch <- function(A, B) {
    sum(xor(is.na(A), is.na(B)) | (!is.na(A) & !is.na(B) & (abs(A - B) > 1e-4)))
  }
  qc[[i]] <- data.frame(
    year = year,
    records = nrow(t),
    linked = sum(!is.na(j)),
    usable = sum(is.finite(G)),
    zeros = sum(M == 0, na.rm = TRUE),
    unable = sum(M == 993, na.rm = TRUE),
    refused = sum(M == 999, na.rm = TRUE),
    other_invalid = sum(M < 0 | (M > 100 & !M %in% c(993, 999)), na.rm = TRUE),
    trials_disagree = mismatch(ifelse(M > 0 & M <= 100, M, NA), ifelse(K > 0 & K <= 100, K, NA)),
    max_disagree = mismatch(G, best(K))
  )
  d[[paste0("g", i)]] <- G
  d[[paste0("trial", i)]] <- rowMeans(M) # Used only when all four trials valid.
  d[[paste0("zero", i)]] <- best(M, TRUE)
  d[[paste0("cap", i)]] <- best(M, top = 80)
  d[[paste0("four", i)]] <- rowSums(M > 0 & M <= 100, na.rm = TRUE) == 4
  d[[paste0("strict", i)]] <- t$pc001[j] %in% 5 & t$qc007[j] %in% 1 & t$qc008[j] %in% 1
}
qc <- do.call(rbind, qc)
print(qc)
save_tab(qc, "measure_qc")
d <- d[scope, ]
d$change <- as.integer(d$first != d$second)
d$pattern <- paste0(6 - d$first, "_to_", 6 - d$second)
flow <- do.call(
  rbind,
  lapply(split(d, d$pattern), function(x) {
    a <- is.finite(x$g1)
    b <- is.finite(x$g3)
    k <- a & b & x$alive
    data.frame(
      pattern = x$pattern[1],
      n = nrow(x),
      baseline = sum(a),
      died = sum(a & x$status %in% c(5, 6)),
      unknown = sum(a & !x$alive & !x$status %in% c(5, 6)),
      conflict = sum(a & b & !x$alive),
      baseline_alive = sum(a & x$alive),
      paired = sum(k),
      all_three = sum(k & is.finite(x$g2))
    )
  })
)
save_tab(flow, "flow_patterns")
print(flow)
covars <- c(
  "age",
  "woman",
  "education",
  "rural",
  "region",
  "partner",
  "work",
  "smoke",
  "alcohol",
  "health",
  "cesd",
  "bmi",
  "htn",
  "history",
  "height",
  "stroke",
  "arthritis"
)
adj <- y ~ change +
  (splines::ns(base, 3) + splines::ns(age, 3)) * woman +
  education +
  rural +
  region +
  partner +
  work +
  smoke +
  alcohol +
  health +
  cesd +
  bmi +
  htn +
  history +
  height +
  stroke +
  arthritis

# Select participants by baseline meals and observed grip at baseline.
make_cohort <- function(first, mark = "g") {
  x <- d[d$first == first & d$alive & is.finite(d[[paste0(mark, "1")]]), ]
  x$base <- x[[paste0(mark, "1")]]
  x$y <- x[[paste0(mark, "3")]]
  x$seen <- as.integer(is.finite(x$y))
  x
}
main <- make_cohort(3)
reverse <- make_cohort(4)
save_tab(
  do.call(
    rbind,
    lapply(list(main, reverse), function(x) {
      data.frame(
        from = 6 - x$first[1],
        variable = covars,
        eligible = nrow(x),
        missing = sapply(x[covars], function(v) sum(is.na(v))),
        paired = sum(x$seen),
        paired_missing = sapply(x[covars], function(v) sum(is.na(v) & x$seen == 1))
      )
    })
  ),
  "missing"
)
