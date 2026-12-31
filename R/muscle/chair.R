# CHARLS 2011–2015. Chair stands and gait speed.
# Write aggregate results for Supplementary Fig. 3 and Supplementary Table 13.

options(width = 160, stringsAsFactors = FALSE, contrasts = c("contr.treatment", "contr.poly"))
set.seed(20261227)
out <- "results/muscle/chair"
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
  f <- if (year == 2011) "2011/data/biomarkers.dta" else "2015/data/Biomarker.dta"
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
w1 <- measure(2011)
w3 <- measure(2015)
save_tab(rbind(w1$rr, w3$rr), "multiple_reasons")
save_tab(rbind(w1$qc, w3$qc), "coding_checks")
save_tab(rbind(w1$tab, w3$tab), "reasons")
for (k in names(w1$data)) {
  d[[paste0(k, 1)]] <- w1$data[[k]]
  d[[paste0(k, 3)]] <- w3$data[[k]]
}
d$obs1 <- d$fail1 | !is.na(d$time1)
d$obs3 <- d$fail3 | !is.na(d$time3)
d$walk1 <- d$age >= 60 & is.finite(d$speed1)
d$walk3 <- d$age >= 60 & is.finite(d$speed3)
save_tab(as.data.frame(table(status = d$status, chair = d$obs3, walk = d$walk3)), "status_audit")
d$obs3 <- d$obs3 & d$alive
d$walk3 <- d$walk3 & d$alive
flow <- do.call(
  rbind,
  lapply(split(d, d$change), function(x) {
    with(
      x,
      data.frame(
        change = change[1],
        n = nrow(x),
        eligible_base = sum(obs1),
        dead = sum(obs1 & status %in% 5:6),
        unknown = sum(obs1 & !alive & !status %in% 5:6),
        alive_base = sum(obs1 & alive),
        paired = sum(obs1 & obs3),
        at_risk = sum(obs1 & obs3 & !fail1 & time1 < 12),
        paired_time = sum(alive & is.finite(time1 + time3)),
        age60 = sum(age >= 60),
        walk_base = sum(walk1),
        walk_alive = sum(walk1 & alive),
        walk_paired = sum(walk1 & walk3),
        walk_any = sum(alive & age >= 60 & is.finite(speed_any1 + speed_any3))
      )
    )
  })
)
save_tab(flow, "flow")
print(flow)

# Separate imputation universes allow sensitivity analyses to change eligibility without imputing tests.
ch <- d[d$alive & (d$obs1 | d$broad1 | is.finite(d$raw1)), ]
ga <- d[d$alive & d$age >= 60 & is.finite(d$speed_any1), ]

miss <- function(x, tag) {
  data.frame(cohort = tag, variable = covars, n = nrow(x), missing = colSums(is.na(x[covars])))
}
save_tab(rbind(miss(ch, "chair"), miss(ga, "gait")), "missing")

# Impute baseline covariates separately for chair stands and gait speed.
imp <- function(x, gait = FALSE) {
  u <- x[c("change", covars)]
  center0 <- function(v) ifelse(is.na(v), 0, v - median(v, na.rm = TRUE))
  if (!gait) {
    u$t1 <- center0(x$time1)
    u$f1 <- as.integer(x$fail1)
    u$safety1 <- as.integer(x$broad1)
    u$t3 <- center0(x$time3)
    u$f3 <- as.integer(x$fail3)
    u$repeat3 <- as.integer(x$obs3)
    u$slow <- as.integer(!is.na(x$time3) & x$time3 >= 12)
  } else {
    u$t1 <- x$speed_any1
    u$t3 <- center0(x$speed_any3)
    u$repeat3 <- as.integer(!is.na(x$speed_any3))
  }
  mi <- mice::mice(
    u,
    m = 20,
    maxit = 5,
    method = "pmm",
    seed = 20261227 + as.integer(gait),
    printFlag = FALSE
  )
  trace <- do.call(
    rbind,
    lapply(covars[colSums(is.na(u[covars])) > 0], function(k) {
      data.frame(
        variable = k,
        n_miss = sum(is.na(u[[k]])),
        mean_observed = mean(u[[k]], na.rm = TRUE),
        iter = 1:5,
        mean_imputed = rowMeans(mi$chainMean[k, , ]),
        sd_imputed = apply(mi$chainMean[k, , ], 1, sd),
        events = NROW(mi$loggedEvents)
      )
    })
  )
  save_tab(trace, if (gait) "gait_imputation" else "chair_imputation")
  lapply(1:mi$m, function(i) {
    z <- x
    z[covars] <- mice::complete(mi, i)[covars]
    stopifnot(!anyNA(z[covars]))
    z
  })
}
mi <- imp(ch)
cat("Chair covariates imputed.\n")

# All contrasts are 3 to 2 minus 3 to 3.

# Define outcome-specific samples for the primary and sensitivity analyses.
prepare <- function(x, key) {
  if (key == "complete_covariates") {
    x <- x[complete.cases(x[covars]), ]
  }
  walk <- key %in% c("gait", "gait_one")
  if (walk) {
    x$base <- if (key == "gait") x$speed1 else x$speed_any1
    x$y <- if (key == "gait") x$speed3 else x$speed_any3
    x$failed <- 0
  } else {
    t1 <- x$time1
    t3 <- x$time3
    f1 <- x$fail1
    f3 <- x$fail3
    if (key == "positive_times") {
      t1 <- x$raw1
      t3 <- x$raw3
    }
    if (key == "include_safety") {
      f1 <- f1 | x$broad1
      f3 <- f3 | x$broad3
    }
    if (key == "attempted") {
      f1 <- f1 & x$reason1 != "health_prevented"
      f3 <- f3 & x$reason3 != "health_prevented"
    }
    if (key %in% c("timed_only", "no_arms", "standard_chairs", "seconds", "log_seconds")) {
      f1[] <- FALSE
      f3[] <- FALSE
    }
    if (key == "no_arms") {
      t1[!x$noarm1] <- NA
      t3[!x$noarm3] <- NA
    }
    if (key == "standard_chairs") {
      t1[!x$seat1] <- NA
      t3[!x$seat3] <- NA
    }
    if (key == "initially_fast") {
      f1[] <- FALSE
      t1[which(t1 >= 12)] <- NA
    }
    x$failed <- as.integer(f1)
    x$base <- ifelse(f1, median(t1, na.rm = TRUE), t1)
    x$y <- as.numeric(f3 | if (key == "over15") t3 > 15 else t3 >= 12)
    if (key == "seconds") {
      x$y <- t3
    }
    if (key == "log_seconds") x$y <- log(t3)
  }
  x <- x[is.finite(x$base), ]
  x$seen <- as.integer(is.finite(x$y))
  if (key != "response_IPW") {
    x <- x[x$seen == 1, ]
  }
  x
}
adj <- ~ change +
  splines::ns(base, 3) +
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

design <- function(x, key) {
  form <- if (key == "crude") {
    ~change
  } else if (any(x$failed == 1)) {
    update(adj, ~ . + failed)
  } else {
    adj
  }
  model.matrix(form, x)
}

smd <- function(A, sw) {
  den <- apply(A, 2, sd)
  (drop(crossprod(A, sw)) / sum(sw) - colMeans(A)) / ifelse(den > 0, den, NA)
}

bins <- function(v) ceiling(rank(v, ties.method = "first") * 10 / length(v))

# Obtain each model's contrast and community-clustered variance.
fit <- function(x, key, save_diag = FALSE) {
  x <- prepare(x, key)
  X <- design(x, key)
  r <- x$seen == 1
  Z <- X[r, , drop = FALSE]
  y <- x$y[r]
  g <- x$change[r]
  z <- x$cluster
  stopifnot(!anyNA(X), nrow(X) == nrow(x))
  sw <- rep(1, nrow(X))
  ipw <- key == "response_IPW"
  if (ipw) {
    s <- glm.fit(X, x$seen, family = binomial())
    pr <- s$fitted.values
    stopifnot(s$converged, all(pr > 0 & pr < 1), !anyNA(s$coefficients))
    sw <- mean(r) / pr
    bal <- model.matrix(
      ~ base +
        age +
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
        height +
        failed,
      x
    )[, -1]
    btab <- do.call(
      rbind,
      lapply(0:1, function(j) {
        u <- x$change == j
        B <- bal[u, , drop = FALSE]
        data.frame(
          change = j,
          variable = colnames(B),
          before = smd(B, r[u]),
          after = smd(B, (r * sw)[u])
        )
      })
    )
    diagw <- data.frame(
      min_prob = min(pr),
      max_prob = max(pr),
      w_min = min(sw[r]),
      w_max = max(sw[r]),
      w_p99 = quantile(sw[r], .99),
      ESS = sum(sw[r])^2 / sum(sw[r]^2),
      brier = mean((pr - r)^2)
    )
    ctab <- aggregate(
      cbind(pred = pr, actual = as.numeric(r)) ~ decile,
      data = data.frame(decile = bins(pr)),
      mean
    )
  }
  linear <- key %in% c("seconds", "log_seconds", "gait", "gait_one")
  if (!linear) {
    m <- glm.fit(Z, y, weights = sw[r], family = quasibinomial(link = "logit"))
    stopifnot(m$converged)
    pred <- m$fitted.values
    b <- m$coefficients
    info <- sw[r] * pred * (1 - pred)
    X0 <- X
    X0[, "change"] <- 0
    X1 <- X
    X1[, "change"] <- 1
    p0 <- plogis(drop(X0 %*% b))
    p1 <- plogis(drop(X1 %*% b))
    v0 <- mean(p0) * 100
    v1 <- mean(p1) * 100
    beta <- v1 - v0
    grad <- 100 * (colMeans(X1 * (p1 * (1 - p1))) - colMeans(X0 * (p0 * (1 - p0))))
  } else {
    m <- lm.fit(Z, y)
    pred <- m$fitted.values
    b <- m$coefficients
    info <- rep(1, length(y))
    grad <- as.numeric(names(b) == "change")
    beta <- unname(b["change"])
    v0 <- mean(pred - x$change * beta)
    v1 <- v0 + beta
  }
  stopifnot(!anyNA(b))
  # Sandwich linearization conditional on the standardization covariates.
  B <- crossprod(Z, Z * info)
  score <- sw[r] * (y - pred) * drop(Z %*% solve(B, grad))
  psi <- numeric(nrow(x))
  psi[r] <- score
  if (ipw) {
    A <- crossprod(X, X * (pr * (1 - pr)))
    D <- crossprod(X[r, , drop = FALSE], score * (1 - pr[r]))
    psi <- psi - (as.numeric(r) - pr) * drop(X %*% solve(A, D))
  }
  u <- drop(rowsum(psi, z))
  G <- length(u)
  n <- sum(r)
  p <- ncol(Z)
  v <- sum(u^2) * G / (G - 1) * (n - 1) / (n - p)
  overlap <- table(z[r], g)
  data <- data.frame(
    n_change = sum(g == 1),
    n_stable = sum(g == 0),
    events_change = if (!linear) sum(y[g == 1]) else NA,
    events_stable = if (!linear) sum(y[g == 0]) else NA,
    observed_change = mean(y[g == 1]),
    observed_stable = mean(y[g == 0]),
    adjusted_change = v1,
    adjusted_stable = v0,
    clusters = G,
    paired_clusters = sum(rowSums(overlap > 0) == 2),
    estimate = beta,
    var = v
  )
  if (ipw) {
    return(list(data = data, weights = diagw, balance = btab, cal = ctab))
  }
  if (save_diag) {
    h <- rowSums((Z %*% solve(B)) * Z) * info
    tab <- aggregate(
      cbind(pred = pred, obs = y) ~ decile,
      data = data.frame(decile = bins(pred)),
      mean
    )
    dx <- data.frame(
      lever = max(h),
      cluster_score_max = max(abs(u)),
      max_decile_error = max(abs(tab$pred - tab$obs)),
      vif_change = solve(cor(Z[, -1]))["change", "change"],
      range_lower = min(pred),
      range_upper = max(pred),
      rmse = sqrt(mean((pred - y)^2))
    )
    return(list(data = data, dx = dx, cal = tab))
  }
  list(data = data)
}

stack <- function(f, k) {
  do.call(rbind, lapply(seq_along(f), function(j) data.frame(imp = j, f[[j]][[k]])))
}

# Combine the contrast estimates across imputed data sets.
run <- function(key, x = mi) {
  if (key %in% c("complete_covariates", "crude")) {
    x <- list(ch)
  }
  diag <- key %in% c("primary", "seconds", "gait")
  f <- lapply(x, fit, key = key, save_diag = diag)
  t <- stack(f, "data")
  if (diag) {
    save_tab(stack(f, "dx"), paste0(key, "_diagnostics"))
    save_tab(
      aggregate(cbind(pred, obs) ~ decile, stack(f, "cal"), mean),
      paste0(key, "_calibration")
    )
  }
  if (key == "response_IPW") {
    save_tab(stack(f, "weights"), "ipw_diagnostics")
    save_tab(
      aggregate(
        cbind(before, after) ~ change + variable,
        stack(f, "balance"),
        mean,
        na.action = na.pass
      ),
      "ipw_balance"
    )
    save_tab(aggregate(cbind(pred, actual) ~ decile, stack(f, "cal"), mean), "ipw_calibration")
  }
  M <- nrow(t)
  W <- mean(t$var)
  Q <- if (M == 1) 0 else (1 + 1 / M) * var(t$estimate)
  se <- sqrt(W + Q)
  lambda <- Q / (W + Q)
  df0 <- min(t$clusters) - 1
  df <- if (lambda < 1e-10) {
    df0
  } else {
    1 / (lambda^2 / (M - 1) + 1 / ((df0 + 1) / (df0 + 3) * df0 * (1 - lambda)))
  }
  b <- mean(t$estimate)
  e <- se * qt(.975, df)
  unit <- switch(key, seconds = "s", gait = "m/s", gait_one = "m/s", log_seconds = "log(s)", "pp")
  row <- data.frame(
    model = key,
    unit = unit,
    as.data.frame(as.list(colMeans(t[setdiff(names(t), c("imp", "var"))]))),
    se = se,
    lower = b - e,
    upper = b + e,
    p = 2 * pt(-abs(b / se), df),
    df = df,
    m = M
  )
  print(row[c("model", "unit", "n_change", "n_stable", "estimate", "lower", "upper", "p")])
  row
}
res <- run("primary")
for (k in c(
  "seconds",
  "response_IPW",
  "crude",
  "complete_covariates",
  "timed_only",
  "include_safety",
  "attempted",
  "positive_times",
  "no_arms",
  "standard_chairs",
  "over15",
  "initially_fast",
  "log_seconds"
)) {
  res <- rbind(res, run(k))
}
gm <- imp(ga, TRUE)
res <- rbind(res, run("gait", gm), run("gait_one", gm))
tests <- res$model %in% c("primary", "seconds", "gait")
res$p_holm <- NA_real_
res$p_holm[tests] <- p.adjust(res$p[tests], "holm")
save_tab(res, "models")

# Independent check against sandwich::vcovCL on a completed analysis sample.
one <- prepare(mi[[1]], "primary")
m <- glm(update(adj, y ~ . + failed), one, family = binomial(), na.action = na.fail)
V <- sandwich::vcovCL(m, cluster = one$cluster, type = "HC1", cadjust = TRUE)
A <- B <- model.matrix(m)
A[, "change"] <- 1
B[, "change"] <- 0
pa <- plogis(drop(A %*% coef(m)))
pb <- plogis(drop(B %*% coef(m)))
delta <- 100 * (colMeans(A * (pa * (1 - pa))) - colMeans(B * (pb * (1 - pb))))
test <- fit(mi[[1]], "primary")$data
stopifnot(
  abs(100 * mean(pa - pb) - test$estimate) < 1e-7,
  abs(drop(crossprod(delta, V %*% delta)) - test$var) < 1e-4,
  sum(flow$paired) == nrow(one),
  all(res$lower < res$estimate & res$upper > res$estimate),
  all(abs(res$adjusted_change - res$adjusted_stable - res$estimate) < 1e-7)
)

# Check leverage by dropping each of the three most influential communities
# selected by first-order cluster influence in the first imputation.
info <- crossprod(model.matrix(m), model.matrix(m) * m$weights)
contrib <- drop(model.matrix(m) %*% solve(info, delta)) * (one$y - fitted(m))
u <- rowsum(contrib, one$cluster)
exclude <- rownames(u)[order(abs(u[, 1]), decreasing = TRUE)[1:3]]
leverage <- do.call(
  rbind,
  lapply(seq_along(exclude), function(j) {
    v <- vapply(
      mi,
      function(x) fit(x[x$cluster != exclude[j], ], "primary")$data$estimate,
      numeric(1)
    )
    data.frame(rank = j, n_excluded = sum(one$cluster == exclude[j]), estimate = mean(v))
  })
)
save_tab(leverage, "influence")
wgt <- res[res$model == "response_IPW", ]
ip <- read.csv(file.path(out, "ipw_diagnostics.csv"))
stopifnot(all(ip$ESS <= nrow(one)))
frac <- 1 - flow$paired[2] / flow$alive_base[2]
offset <- c(-10, 0, 10)
save_tab(
  data.frame(
    delta_change_pp = offset,
    delta_stable_pp = 0,
    unobserved_fraction = frac,
    estimate = wgt$estimate + frac * offset
  ),
  "missing_scenarios"
)
select <- with(
  one,
  data.frame(
    change,
    base_fail = failed,
    base_slow = as.integer(!fail1 & time1 >= 12),
    followup_fail = as.integer(fail3),
    followup_slow = as.integer(!fail3 & time3 >= 12)
  )
)
save_tab(aggregate(. ~ change, select, sum), "components")
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
cat("Checks passed.\n")
