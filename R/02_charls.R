# CHARLS 2011–2015. Glycated haemoglobin, fasting glucose and changes in usual meal frequency.
# Write aggregate results for Fig. 4 and Supplementary Tables 1, 11 and 12.

options(width = 160, stringsAsFactors = FALSE, contrasts = c("contr.treatment", "contr.poly"))
set.seed(20261227)
out <- "results/cn"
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

# Verify the laboratory units and apply the fasting criterion to plasma glucose only.
lab <- function(f, v, baseline = FALSE) {
  x <- read_fields(f, c("ID", v))
  if (baseline) {
    x$ID <- id12(x$ID)
  }
  stopifnot(
    !anyDuplicated(x$ID),
    all(nchar(x$ID) == 12),
    grepl("%", attr(x[[v[1]]], "label")),
    grepl("mg/dl", attr(x[[v[2]]], "label"), ignore.case = TRUE)
  )
  j <- match(w$ID, x$ID)
  val <- lapply(v, function(k) as.numeric(x[[k]][j]))
  stopifnot(all(is.na(val[[3]]) | val[[3]] %in% 1:2))
  list(
    A = ifelse(is.finite(val[[1]]) & val[[1]] > 0, val[[1]], NA_real_),
    G = ifelse(is.finite(val[[2]]) & val[[2]] > 0 & val[[3]] %in% 1, val[[2]], NA_real_),
    sampled = !is.na(j),
    weight = val[[4]],
    N = nrow(x)
  )
}
l1 <- lab("2011/data/Blood_20140429.dta", c("newhba1c", "newglu", "qc1_va003", "bloodweight"), TRUE)
l3 <- lab("2015/data/Blood.dta", c("bl_hbalc", "bl_glu", "bl_fasting", "Blood_weight"))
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
  A1 = l1$A,
  A3 = l3$A,
  G1 = l1$G,
  G3 = l3$G,
  wt = l1$weight
)
d$bmi[d$bmi < 12 | d$bmi > 60] <- NA
d$elev <- ifelse(
  !is.na(d$A1) & !is.na(d$G1),
  as.integer(round(d$A1, 6) >= 5.7 | round(d$G1, 6) >= 100),
  NA_integer_
)
d$alive <- d$status %in% c(1, 4)
age45 <- d$age >= 45 & !is.na(d$age)
meal1 <- age45 & !is.na(d$first)
meal2 <- meal1 & !is.na(d$second)
scope <- meal2 & d$first %in% 3:4 & d$second %in% 3:4
stopifnot(all(d$alive[scope & (!is.na(d$A3) | !is.na(d$G3))]))
save_tab(
  data.frame(
    step = c("baseline", "age45", "health_11", "meal11", "health_13", "meal11_13", "2or3_both"),
    n = c(
      nrow(w),
      sum(age45),
      sum(age45 & a$present),
      sum(meal1),
      sum(meal1 & b$present),
      sum(meal2),
      sum(scope)
    )
  ),
  "flow"
)
save_tab(
  data.frame(
    source = c("2011health", "2013health", "2011blood", "2015blood"),
    source_n = c(
      nrow(z[!is.na(z$ID), ]),
      nrow(read_fields("2013/data/Health_Status_and_Functioning.dta", "ID")),
      l1$N,
      l3$N
    ),
    baseline_rows = nrow(d),
    matched = c(sum(a$present), sum(b$present), sum(l1$sampled), sum(l3$sampled)),
    after_link = nrow(d)
  ),
  "linkage"
)
d <- d[scope, ]
d$change <- as.integer(d$first != d$second)
d$pattern <- paste0(6 - d$first, "_to_", 6 - d$second)
flow <- do.call(
  rbind,
  lapply(split(d, d$pattern), function(x) {
    a <- is.finite(x$A1)
    b <- is.finite(x$A3)
    f <- is.finite(x$G1)
    h <- is.finite(x$G3)
    data.frame(
      pattern = x$pattern[1],
      n = nrow(x),
      Hb1 = sum(a),
      Hb1_dead = sum(a & x$status %in% c(5, 6)),
      Hb1_unknown = sum(a & !x$alive & !x$status %in% c(5, 6)),
      Hb1_alive = sum(a & x$alive),
      Hb_paired = sum(a & b),
      Hb_no_repeat_alive = sum(a & x$alive & !b),
      FPG1 = sum(f),
      FPG1_alive = sum(f & x$alive),
      FPG_paired = sum(f & h),
      Hb_elevated = sum(a & b & x$elev %in% 1),
      Hb_lower = sum(a & b & x$elev %in% 0),
      both_paired = sum(a & b & f & h)
    )
  })
)
stopifnot(identical(as.integer(flow$Hb_paired), c(575L, 274L, 336L, 5321L)))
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
  "history"
)
adj <- y ~ change +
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
  history

# Define the baseline group and the paired laboratory outcome.
# Follow-up testing is observed among known survivors only.
make_cohort <- function(first, mark) {
  x <- d[d$first == first & d$alive & is.finite(d[[paste0(mark, "1")]]), ]
  x$base <- x[[paste0(mark, "1")]]
  x$y <- x[[paste0(mark, "3")]]
  x$seen <- as.integer(is.finite(x$y))
  x
}
main <- make_cohort(3, "A")
reverse <- make_cohort(4, "A")
glucose <- make_cohort(3, "G")
save_tab(
  do.call(
    rbind,
    lapply(list(main, reverse, glucose), function(x) {
      data.frame(
        cohort = paste0(
          if (x$first[1] == 3) "from_3_" else "from_2_",
          if (identical(x$y, x$A3)) "Hb" else "FPG"
        ),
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

# Impute missing baseline covariates, keeping measured outcomes unchanged.
impute <- function(x, tag, seed) {
  u <- x[c("change", "base", "seen", covars)]
  u$measured <- ifelse(x$seen == 1, x$y - median(x$y, na.rm = TRUE), 0)
  if (tag == "main") {
    u$fastingKnown <- as.integer(!is.na(x$elev))
    u$high <- as.integer(x$elev %in% 1)
    u$highChange <- u$high * u$change
    u$knownChange <- u$fastingKnown * u$change
  }
  stopifnot(!anyNA(u[c("base", "change", "seen", "measured")]))
  cat("PMM", tag, ":", nrow(u), "eligible,", sum(u$seen), "repeat tests.\n")
  mi <- mice::mice(u, m = 20, maxit = 5, method = "pmm", seed = seed, printFlag = FALSE)
  tr <- do.call(
    rbind,
    lapply(covars[colSums(is.na(u[covars])) > 0], function(v) {
      y <- u[[v]]
      im <- as.numeric(unlist(mi$imp[[v]]))
      data.frame(
        variable = v,
        iteration = 1:5,
        n_miss = sum(is.na(y)),
        observed_mean = mean(y, na.rm = TRUE),
        observed_sd = sd(y, na.rm = TRUE),
        imputed_mean = mean(im),
        imputed_sd = sd(im),
        chain_mean = rowMeans(mi$chainMean[v, , ]),
        chain_sd = apply(mi$chainMean[v, , ], 1, sd),
        logged_events = NROW(mi$loggedEvents)
      )
    })
  )
  save_tab(tr, paste0("imputation_", tag))
  if (NROW(mi$loggedEvents)) {
    save_tab(mi$loggedEvents, paste0("imputation_events_", tag))
  }
  lapply(seq_len(mi$m), function(i) {
    y <- x
    y[covars] <- mice::complete(mi, i)[covars]
    stopifnot(!anyNA(y[covars]), identical(x$y, y$y))
    y
  })
}

# Combine estimates and community-clustered variances using Rubin's rules.
pool <- function(fits, model, unit = "pp", stratum = "all", contrast = "change") {
  vals <- do.call(
    rbind,
    lapply(fits, function(m) {
      cf <- coef(m)
      stopifnot(!anyNA(cf))
      a <- rep(0, length(cf))
      names(a) <- names(cf)
      stopifnot(all(contrast %in% names(a)))
      a[contrast] <- 1
      V <- if (!is.null(m$stacked)) {
        m$stacked
      } else {
        sandwich::vcovCL(m, cluster = m$clust, type = "HC1", cadjust = TRUE)
      }
      T <- m$model
      if (stratum != "all") {
        T <- T[T$elev == as.integer(stratum), ]
      }
      c(
        est = sum(a * cf),
        var = as.numeric(crossprod(a, V %*% a)),
        G = length(unique(m$clust)),
        n1 = sum(T$change == 1),
        n0 = sum(T$change == 0)
      )
    })
  )
  n <- nrow(vals)
  q <- mean(vals[, "est"])
  within <- mean(vals[, "var"])
  btw <- if (n == 1) 0 else var(vals[, "est"])
  se <- sqrt(within + (1 + 1 / n) * btw)
  f <- (1 + 1 / n) * btw / se^2
  df0 <- min(vals[, "G"]) - 1
  df <- if (f < 1e-10) df0 else 1 / (f^2 / (n - 1) + 1 / ((df0 + 1) / (df0 + 3) * df0 * (1 - f)))
  e <- qt(.975, df) * se
  data.frame(
    model = model,
    unit = unit,
    n_change = unname(vals[1, "n1"]),
    n_stable = unname(vals[1, "n0"]),
    clusters_model = df0 + 1,
    estimate = q,
    se = se,
    lower = q - e,
    upper = q + e,
    p = 2 * pt(-abs(q / se), df),
    df = df,
    m = n,
    missing_variance_fraction = f
  )
}

reg <- function(x, form = adj, ww = rep(1, nrow(x))) {
  x$weights_used <- ww
  m <- lm(form, data = x, weights = weights_used, na.action = na.fail)
  m$clust <- x$cluster
  m
}

paired <- function(x) x[x$seen == 1, ]

# Estimate the 2015 HbA1c difference for a change from three to two meals
# relative to continued reporting of three meals.
imp <- impute(main, "main", 20261227)
observed <- lapply(imp, paired)
primary <- lapply(observed, reg)
res <- pool(primary, "primary")
print(res)

# One row per contrast. Crude and baseline-only models require no imputation.
ap <- paired(main)
res <- rbind(
  res,
  pool(list(reg(ap, y ~ change)), "crude"),
  pool(list(reg(ap, y ~ change + splines::ns(base, 3))), "baseline_only"),
  pool(list(reg(ap[complete.cases(ap[covars]), ])), "complete_covariates"),
  pool(
    lapply(observed, function(x) reg(x[x$no_history, ], update(adj, . ~ . - history))),
    "exclude_history"
  ),
  pool(
    lapply(observed, function(x) reg(x, update(adj, . ~ . - splines::ns(base, 3) + base))),
    "linear_baseline"
  ),
  pool(lapply(observed, function(x) reg(x, update(adj, . ~ . - region + prov))), "province_FE"),
  pool(
    lapply(observed, function(x) {
      x <- x[which(x$wt > 0), ]
      reg(x, ww = x$wt)
    }),
    "wave1_blood_weight"
  )
)
inter <- lapply(observed, function(x) {
  reg(x[!is.na(x$elev), ], update(adj, . ~ . + elev + change:elev))
})
res <- rbind(
  res,
  pool(inter, "below_cutpoints", stratum = "0"),
  pool(inter, "elevated", stratum = "1", contrast = c("change", "change:elev")),
  pool(inter, "interaction", contrast = "change:elev")
)

# Response probability calibration applies only to W1-tested known survivors.
# For untrimmed IPW use the clustered sandwich for stacked logistic and WLS equations.
# WLS is invariant to the constant numerator. Trimmed IPW treats estimated weights as fixed.
ess <- function(w) sum(w)^2 / sum(w^2)

quant <- function(x) unname(quantile(x, c(0, .01, .5, .99, 1)))

dec <- function(x) ceiling(rank(x, ties.method = "first") * 10 / length(x))

balance <- function(X, target, weight) {
  A <- X[target, , drop = FALSE]
  w <- weight[target]
  av <- drop(crossprod(A, w)) / sum(w)
  center <- colMeans(A)
  den <- apply(A, 2, sd)
  (av - center) / ifelse(den == 0, NA, den)
}

fit_response <- function(x) {
  sel <- glm(update(adj, seen ~ .), data = x, family = binomial(), na.action = na.fail)
  p <- fitted(sel)
  r <- x$seen == 1
  stopifnot(sel$converged, !anyNA(coef(sel)), all(p > 0 & p < 1))
  sw <- mean(r) / p
  cut <- quantile(sw[r], c(.01, .99))
  trim <- pmin(pmax(sw, cut[1]), cut[2])
  m <- reg(x[r, ], ww = sw[r])
  mt <- reg(x[r, ], ww = trim[r])
  X <- model.matrix(sel)
  Z <- model.matrix(m)
  a <- crossprod(X, X * (p * (1 - p)))
  b <- crossprod(Z, Z * sw[r])
  E <- Z * (sw[r] * residuals(m))
  D <- crossprod(E, X[r, , drop = FALSE] * (1 - p[r]))
  u <- -X %*% solve(a, t(D)) * (as.numeric(r) - p)
  u[r, ] <- u[r, ] + E
  v <- rowsum(u %*% solve(b), x$cluster)
  nc <- nrow(v)
  m$stacked <- crossprod(v) * (nc / (nc - 1)) * ((sum(r) - 1) / (sum(r) - ncol(Z)))
  # Report balance of observed-then-weighted versus preselection target within each meal pattern.
  B <- model.matrix(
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
      history,
    x
  )[, -1]
  balances <- do.call(
    rbind,
    lapply(0:1, function(e) {
      k <- x$change == e
      data.frame(
        change = e,
        variable = colnames(B),
        before = balance(B, k, as.numeric(r)),
        after = balance(B, k, r * sw),
        trimmed = balance(B, k, r * trim)
      )
    })
  )
  wd <- do.call(
    rbind,
    lapply(c(-1, 0, 1), function(e) {
      k <- if (e == -1) rep(TRUE, nrow(x)) else x$change == e
      z <- k & r
      pp <- quant(p[k])
      ww <- quant(sw[z])
      data.frame(
        change = e,
        eligible = sum(k),
        retained = sum(z),
        n_lt_01 = sum(p[k] < .1),
        p_min = pp[1],
        p01 = pp[2],
        p50 = pp[3],
        p99 = pp[4],
        p_max = pp[5],
        w_min = ww[1],
        w01 = ww[2],
        w50 = ww[3],
        w99 = ww[4],
        w_max = ww[5],
        ESS = ess(sw[z]),
        ESS_trim = ess(trim[z]),
        weighted_n = sum(sw[z]),
        Brier = mean((as.numeric(r[k]) - p[k])^2)
      )
    })
  )
  cal <- aggregate(data.frame(pred = p, actual = as.numeric(r)), by = list(decile = dec(p)), mean)
  list(ipw = m, trim = mt, weights = wd, balance = balances, calibration = cal)
}
sel <- lapply(imp, fit_response)
res <- rbind(
  res,
  pool(lapply(sel, "[[", "ipw"), "response_IPW"),
  pool(lapply(sel, "[[", "trim"), "IPW_trim_1_99")
)

gather <- function(L, key) {
  do.call(rbind, lapply(seq_along(L), function(i) data.frame(imputation = i, L[[i]][[key]])))
}
wd <- gather(sel, "weights")
bal <- gather(sel, "balance")
ca <- gather(sel, "calibration")
save_tab(wd, "ipw_diagnostics")
save_tab(
  aggregate(cbind(before, after, trimmed) ~ change + variable, data = bal, FUN = mean),
  "ipw_balance"
)
save_tab(aggregate(cbind(pred, actual) ~ decile, data = ca, FUN = mean), "ipw_calibration")
print(res)

# Reverse group and independent FPG valid-pair sample.
revmi <- impute(reverse, "reverse", 20261228)
gm <- impute(glucose, "fpg", 20261229)
res <- rbind(
  res,
  pool(lapply(revmi, function(x) reg(paired(x))), "reverse"),
  pool(lapply(gm, function(x) reg(paired(x))), "fpg", "mg/dL")
)
sec <- res$model %in% c("reverse", "fpg", "interaction")
res$p_holm <- NA_real_
res$p_holm[sec] <- p.adjust(res$p[sec], method = "holm")
save_tab(res, "models")
print(res[sec, ])

# Observed baseline summaries by contrast and retention. Raw data only, not filled values.
describe <- function(x, group, tag) {
  bins <- c("woman", "rural", "partner", "work", "smoke", "alcohol", "htn", "history", "change")
  v <- x[c("change", "base", covars)]
  for (f in c("region", "education")) {
    for (lev in levels(v[[f]])) {
      nm <- paste0(f, "_", lev)
      v[[nm]] <- as.numeric(v[[f]] == lev)
      bins <- c(bins, nm)
    }
    v[[f]] <- NULL
  }
  if (identical(x$change, group)) {
    v$change <- NULL
  }
  do.call(
    rbind,
    lapply(names(v), function(k) {
      one <- v[[k]][group == 1]
      zero <- v[[k]][group == 0]
      mn <- function(u) mean(u, na.rm = TRUE)
      st <- function(u) sd(u, na.rm = TRUE)
      den <- sqrt((st(one)^2 + st(zero)^2) / 2)
      data.frame(
        contrast = tag,
        variable = k,
        scale = if (k %in% bins) "proportion" else "mean",
        n1 = sum(!is.na(one)),
        n0 = sum(!is.na(zero)),
        missing1 = sum(is.na(one)),
        missing0 = sum(is.na(zero)),
        mean1 = mn(one),
        mean0 = mn(zero),
        sd1 = st(one),
        sd0 = st(zero),
        smd = if (den > 0) (mn(one) - mn(zero)) / den else NA_real_
      )
    })
  )
}
bt <- rbind(
  describe(ap, ap$change, "primary_change_vs_stable"),
  describe(main, main$seen, "primary_retested_vs_missing"),
  describe(paired(reverse), paired(reverse)$change, "reverse_change_vs_stable"),
  describe(paired(glucose), paired(glucose)$change, "fpg_change_vs_stable")
)
save_tab(bt, "baseline")

summary_groups <- function(x, tag) {
  y <- paired(x)
  do.call(
    rbind,
    lapply(split(y, y$pattern), function(z) {
      data.frame(
        analysis = tag,
        group = z$pattern[1],
        n = nrow(z),
        baseline_mean = mean(z$base),
        baseline_sd = sd(z$base),
        followup_mean = mean(z$y),
        followup_sd = sd(z$y),
        followup_med = median(z$y),
        followup_q25 = unname(quantile(z$y, .25)),
        followup_q75 = unname(quantile(z$y, .75))
      )
    })
  )
}
summary_table <- rbind(
  summary_groups(main, "primary"),
  summary_groups(reverse, "reverse"),
  summary_groups(glucose, "fpg")
)
save_tab(summary_table, "outcome_summary")
stopifnot(abs(-diff(summary_table$followup_mean[1:2]) - res$estimate[res$model == "crude"]) < 1e-10)

# Check cluster overlap, nested households, dispersion and raw data support.
coverage <- function(x, tag) {
  z <- paired(x)
  n <- table(z$cluster, z$change)
  common <- n[, 1] > 0 & n[, 2] > 0
  stopifnot(length(unique(z$hh)) == nrow(unique(z[c("hh", "cluster")])))
  data.frame(
    analysis = tag,
    n = nrow(z),
    households = length(unique(z$hh)),
    communities = nrow(n),
    both_groups = sum(common),
    n_change_with_comparison = sum(n[common, 2]),
    n_stable_with_comparison = sum(n[common, 1]),
    change_only = sum(n[, 1] == 0),
    stable_only = sum(n[, 2] == 0),
    max_community_n = max(rowSums(n)),
    max_changed = max(n[, 2])
  )
}
save_tab(
  rbind(coverage(main, "primary"), coverage(reverse, "reverse"), coverage(glucose, "fpg")),
  "cluster_coverage"
)

# A diagnostic leave-one-community-out refit via cross-product subtraction.
# Keep spline bases and imputed covariates fixed, and never export cluster labels.
omit_clust <- function(m) {
  X <- model.matrix(m)
  y <- m$model$y
  XX <- crossprod(X)
  Xy <- crossprod(X, y)
  groups <- split(seq_len(nrow(X)), m$clust)
  vapply(
    groups,
    function(idx) {
      R <- X[idx, , drop = FALSE]
      solve(XX - crossprod(R), Xy - crossprod(R, y[idx]))["change", 1]
    },
    numeric(1)
  )
}
leave <- rowMeans(vapply(primary, omit_clust, numeric(length(unique(ap$cluster)))))
save_tab(
  data.frame(
    n_clusters = length(leave),
    minimum = min(leave),
    maximum = max(leave),
    largest_absolute_change = max(abs(leave - res$estimate[1]))
  ),
  "leave_community_out"
)

diag_fit <- function(m) {
  X <- model.matrix(m)[, -1, drop = FALSE]
  S <- summary(m)
  vif <- diag(solve(cor(X)))
  e <- residuals(m)
  data.frame(
    n = nobs(m),
    rank = m$rank,
    r2 = S$r.squared,
    adj_r2 = S$adj.r.squared,
    rmse = sqrt(mean(e^2)),
    max_basis_vif = max(vif),
    change_vif = unname(vif["change"]),
    max_hat = max(hatvalues(m)),
    max_cook = max(cooks.distance(m)),
    n_cook_gt_4_n = sum(cooks.distance(m) > 4 / nobs(m)),
    resid_lt_neg3sd = sum(rstandard(m) < -3),
    resid_gt_3sd = sum(rstandard(m) > 3),
    scaled_condition = kappa(scale(X), exact = TRUE)
  )
}

resid_dec <- function(m) {
  g <- dec(fitted(m))
  e <- residuals(m)
  data.frame(
    decile = 1:10,
    fitted = tapply(fitted(m), g, mean),
    residual = tapply(e, g, mean),
    resid_sd = tapply(e, g, sd)
  )
}
diagall <- list(
  primary = primary,
  reverse = lapply(revmi, function(x) reg(paired(x))),
  fpg = lapply(gm, function(x) reg(paired(x)))
)
dd <- do.call(
  rbind,
  lapply(names(diagall), function(k) {
    di <- do.call(rbind, lapply(diagall[[k]], diag_fit))
    data.frame(model = k, imputation = seq_len(nrow(di)), di)
  })
)
save_tab(dd, "regression_diagnostics")
deciles <- do.call(
  rbind,
  lapply(names(diagall), function(k) {
    vals <- do.call(rbind, lapply(diagall[[k]], resid_dec))
    data.frame(model = k, aggregate(cbind(fitted, residual, resid_sd) ~ decile, vals, mean))
  })
)
save_tab(deciles, "residual_deciles")

# Additive pattern-mixture illustration: shift the missing outcomes of changers only.
# Point shifts apply to the marginal standardized difference. Do not treat as separate tests.
mis_frac <- mean(main$seen[main$change == 1] == 0)
delta <- c(-.3, 0, .3)
save_tab(
  data.frame(
    delta_change = delta,
    delta_stable = 0,
    change_missing_fraction = mis_frac,
    estimate_pp = res$estimate[res$model == "response_IPW"] + delta * mis_frac
  ),
  "missing_scenarios"
)

# Cross-check response weights against the target and count audit.
stopifnot(
  nrow(ap) == 5657,
  sum(ap$change) == 336,
  sum(ap$elev == 1 & ap$change == 1, na.rm = TRUE) == 166,
  all(res$lower < res$estimate & res$upper > res$estimate),
  all(wd$ESS <= wd$retained + 1e-7),
  all(is.finite(res$se) & res$se > 0),
  all(
    abs(res$estimate[1] - mean(vapply(primary, function(m) coef(m)["change"], numeric(1)))) < 1e-9
  )
)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
cat("Complete. Checks passed.\n")
