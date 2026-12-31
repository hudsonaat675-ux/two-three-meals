# CHARLS 2011–2015. Post hoc analysis of chair stands across three visits.
# Write aggregate results for Supplementary Fig. 3 and the within-community analysis.

options(width = 160, stringsAsFactors = FALSE, contrasts = c("contr.treatment", "contr.poly"))
set.seed(20261227)
out <- "results/muscle/chair"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

save_tab <- function(d, f) {
  write.csv(d, file.path(out, paste0("time_", f, ".csv")), row.names = FALSE, na = "")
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
    "r1stroke",
    "r1arthre",
    "r2chr5sec",
    "r1mheight",
    "r1mbmi",
    "r1work",
    "r1smoken",
    "r1drinkl",
    "r1shlta",
    "r1cesd10"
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
  height = as.numeric(w$r1mheight)
)
d$bmi[d$bmi < 12 | d$bmi > 60] <- NA
d$alive <- d$status %in% c(1, 4)
age45 <- d$age >= 45 & !is.na(d$age)
meal1 <- age45 & !is.na(d$first)
meal2 <- meal1 & !is.na(d$second)
scope <- meal2 & d$first %in% 3 & d$second %in% 3:4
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
  "history"
)
covars <- c(covars, "height")
d$height[d$height < 1.2 | d$height > 2.2] <- NA
d$change <- as.integer(d$second == 4)
d <- d[scope, ]
stopifnot(nrow(d) == 10672, sum(d$change) == 686)

# Classify completed tests, physical inability and missing measurements separately.
measure <- function(year) {
  f <- if (year == 2011) "2011/data/biomarkers.dta" else paste0(year, "/data/Biomarker.dta")
  reasons <- c(1:8, 97)
  z <- read_fields(
    f,
    c("ID", "ph001", paste0("qh001s", reasons), paste0("qh00", 2:7), "qg002", "qg003")
  )
  if (year == 2011) {
    z$ID <- id12(z$ID)
  }
  stopifnot(
    !anyDuplicated(z$ID),
    all(na.omit(unique(z$qh002)) %in% c(1, 5, 993, 999)),
    all(na.omit(unique(z$qh007)) %in% c(1, 5, 8)),
    grepl("^Sec", attr(z$qh003, "label")),
    grepl("No", names(attr(z$qh007, "labels"))[2], ignore.case = TRUE)
  )
  id <- match(w$ID[scope], z$ID)
  ix <- z[id, ]
  x <- as.data.frame(lapply(ix[-1], as.numeric))
  q <- x$qh002
  tm <- x$qh003
  partial <- q %in% 5
  refuse <- q %in% 999
  done <- q %in% 1
  flag <- function(k) x[[paste0("qh001s", k)]] %in% k
  reason <- rep("unknown", nrow(x))
  reason[is.na(id)] <- "no_exam_record"
  reason[flag(97)] <- "other"
  reason[flag(7) | flag(8)] <- "space_equipment"
  reason[flag(5)] <- "instructions"
  reason[flag(3)] <- "refused"
  reason[flag(1) | flag(2)] <- "safety"
  reason[flag(6)] <- "health_prevented"
  reason[flag(4) | q %in% 993] <- "tried_unable"
  reason[refuse] <- "refused"
  reason[partial] <- "partial"
  reason[done] <- "time_missing"
  reason[done & !is.na(tm)] <- "time_outside"
  valid <- done & !is.na(tm) & tm >= 3 & tm <= 60
  reason[valid] <- "timed"
  fail <- reason %in% c("partial", "tried_unable", "health_prevented")
  broad <- reason == "safety"
  raw <- ifelse(done & !is.na(tm) & tm > 0, tm, NA_real_)
  time <- ifelse(valid, tm, NA_real_)
  gait <- as.matrix(x[c("qg002", "qg003")])
  bad <- !is.na(gait) & (gait < 1 | gait > 60)
  gait[bad] <- NA
  speed <- 5 / rowSums(gait)
  speed_any <- 2.5 / rowMeans(gait, na.rm = TRUE)
  speed_any[!is.finite(speed_any)] <- NA_real_
  seat <- if (year == 2011) !is.na(x$qh006) & x$qh006 >= 35 & x$qh006 <= 50 else x$qh006 %in% 1
  data <- data.frame(reason, fail, broad, time, raw, noarm = x$qh007 %in% 5, seat, speed, speed_any)
  rr <- data.frame(
    wave = year,
    code = reasons,
    n = vapply(reasons, function(k) sum(flag(k)), numeric(1))
  )
  diagnostics <- data.frame(
    wave = year,
    rows = nrow(z),
    meal_cohort = nrow(x),
    measured = sum(!is.na(id)),
    complete_code = sum(done),
    missing_time = sum(done & is.na(tm)),
    lt3 = sum(done & tm < 3, na.rm = TRUE),
    gt60 = sum(done & tm > 60, na.rm = TRUE),
    partial_with_QH004 = sum(partial & !is.na(x$qh004)),
    partial_with_QH005 = sum(partial & !is.na(x$qh005)),
    time_without_completion = sum(!done & !is.na(tm)),
    arm_yes_timed = sum(valid & x$qh007 %in% 1),
    timed = sum(valid),
    no_arm_timed = sum(valid & data$noarm),
    walk_invalid_trials = sum(bad),
    walk_993_999_trials = sum(x$qg002 %in% c(993, 999)) + sum(x$qg003 %in% c(993, 999))
  )
  tab <- as.data.frame(table(change = d$change, reason = reason))
  list(data = data, rr = rr, qc = diagnostics, tab = data.frame(wave = year, tab))
}
d$arthritis <- as.numeric(w$r1arthre[scope])
d$stroke <- as.numeric(w$r1stroke[scope])
waves <- lapply(c(2011, 2013, 2015), measure)
save_tab(do.call(rbind, lapply(waves, "[[", "qc")), "coding_checks")
for (i in seq_along(waves)) {
  v <- waves[[i]]$data
  d[[paste0("t", i)]] <- v$time
  d[[paste0("b", i)]] <- as.numeric(v$fail | v$time >= 12)
  d[[paste0("f", i)]] <- as.numeric(v$fail)
}
s2 <- as.numeric(w$r2chr5sec[scope])
save_tab(
  data.frame(
    valid2013 = sum(!is.na(d$t2)),
    both = sum(is.finite(s2 + d$t2)),
    different = sum(abs(s2 - d$t2) > .001, na.rm = TRUE),
    raw_valid_harm_missing = sum(!is.na(d$t2) & is.na(s2)),
    harm_only = sum(is.na(d$t2) & !is.na(s2))
  ),
  "crosswalk"
)
extra <- c("arthritis", "stroke")
std <- ~ change +
  splines::ns(age, 3) +
  woman +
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
  height

# Estimate group differences with standard errors clustered by community.
contrast <- function(x, y, key, unit, raw = FALSE, base = 0, extra = FALSE, tag = "cc") {
  form <- if (raw) ~change else std
  if (extra) {
    form <- update(form, ~ . + arthritis + stroke)
  }
  if (base > 0) {
    x$tbase <- x[[paste0("t", base)]]
    x$failed <- x[[paste0("f", base)]]
    x$tbase[is.na(x$tbase)] <- median(x$tbase, na.rm = TRUE)
    form <- update(form, ~ . + splines::ns(tbase, 3))
    if (any(x$failed > 0)) form <- update(form, ~ . + failed)
  }
  form <- update(form, y ~ .)
  x$y <- y
  scale <- if (unit == "pp") 100 else 1
  logistic <- unit == "pp" && !grepl("change_13_15", key)
  if (logistic) {
    m <- glm(form, x, family = binomial(), na.action = na.fail)
    stopifnot(m$converged, !anyNA(coef(m)))
    X0 <- X1 <- model.matrix(m)
    X0[, "change"] <- 0
    X1[, "change"] <- 1
    p0 <- plogis(drop(X0 %*% coef(m)))
    p1 <- plogis(drop(X1 %*% coef(m)))
    a <- mean(p1)
    b <- mean(p0)
    grad <- colMeans(X1 * (p1 * (1 - p1))) - colMeans(X0 * (p0 * (1 - p0)))
  } else {
    m <- lm(form, x, na.action = na.fail)
    delta <- unname(coef(m)["change"])
    b <- mean(fitted(m) - delta * x$change)
    a <- b + delta
    grad <- as.numeric(names(coef(m)) == "change")
  }
  G <- length(unique(x$cluster))
  V <- sandwich::vcovCL(m, cluster = x$cluster, type = "HC1", cadjust = TRUE)
  se <- scale * sqrt(drop(crossprod(grad, V %*% grad)))
  e <- qt(.975, G - 1) * se
  est <- (a - b) * scale
  stopifnot(is.finite(est), is.finite(se), se > 0)
  data.frame(
    sample = tag,
    unit = unit,
    model = key,
    extra_history = extra,
    n_change = sum(x$change == 1),
    n_stable = sum(x$change == 0),
    clusters = G,
    mean_change = a * scale,
    mean_stable = b * scale,
    estimate = est,
    se = se,
    lower = est - e,
    upper = est + e,
    p = 2 * pt(-abs(est / se), G - 1)
  )
}

# Retain the same participants across all three measurements of each outcome.
series <- function(prefix) {
  fields <- paste0(prefix, 1:3)
  unit <- if (prefix == "b") "pp" else "s"
  q <- d[d$alive & complete.cases(d[fields]), ]
  x <- q[complete.cases(q[c(covars, extra)]), ]
  raw <- function(z, tag) {
    do.call(
      rbind,
      lapply(seq_along(fields), function(i) {
        contrast(z, z[[fields[i]]], paste0("raw_", c(2011, 2013, 2015)[i]), unit, TRUE, tag = tag)
      })
    )
  }
  a <- raw(x, "cc")
  delta <- x[[fields[3]]] - x[[fields[2]]]
  b <- contrast(x, delta, "raw_change_13_15", unit, TRUE)
  stopifnot(abs(a$estimate[3] - a$estimate[2] - b$estimate) < 1e-7)
  checks <- lapply(c(FALSE, TRUE), function(h) {
    rbind(
      contrast(x, x[[fields[2]]], "2013_adjust_2011", unit, base = 1, extra = h),
      contrast(x, x[[fields[3]]], "2015_adjust_2011", unit, base = 1, extra = h),
      contrast(x, x[[fields[3]]], "2015_adjust_2013", unit, base = 2, extra = h),
      contrast(x, delta, "adj_change_13_15", unit, extra = h)
    )
  })
  rbind(raw(q, "all_observed"), a, b, checks[[1]], checks[[2]])
}
result <- rbind(series("t"), series("b"))
save_tab(result, "models")
print(
  result[, c(
    "sample",
    "unit",
    "model",
    "extra_history",
    "n_change",
    "n_stable",
    "mean_change",
    "mean_stable",
    "estimate",
    "lower",
    "upper"
  )],
  digits = 4,
  row.names = FALSE
)
capture.output(sessionInfo(), file = file.path(out, "time_sessionInfo.txt"))
