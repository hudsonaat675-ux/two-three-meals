# NHANES 2011-14, 2026-12-27 v1.0. Run with Rscript --vanilla run_all.R nhanes.
# Dietary extraction consistent with R/01_us.R. No person-level output.
library(data.table)
stopifnot(requireNamespace("survey", quietly = TRUE))
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
set.seed(20261227)
outdir <- "results/muscle/us"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

saveTab <- function(x, name) fwrite(x, file.path(outdir, paste0(name, ".csv")), na = "")
source("R/muscle/diet.R")
years <- c("2011-2012", "2013-2014")

grips <- function(y) {
  trials <- paste0("mgxh", rep(1:2, 3), "t", rep(1:3, each = 2))
  effort_cols <- paste0(trials, "e")
  g <- codes(y, "MGX", c("mgdexsts", "mgdcgsz", trials, effort_cols))
  x <- as.matrix(g[trials])
  effort <- as.matrix(g[effort_cols])
  complete <- g$mgdexsts %in% 1:2
  stopifnot(
    all(na.omit(c(effort)) %in% 1:2),
    all(x >= 0 & x < 100, na.rm = TRUE),
    all(na.omit(g$mgdexsts) %in% 1:3)
  )
  high <- function(m) do.call(pmax, c(as.list(as.data.frame(m)), list(na.rm = TRUE)))
  # Verify bilateral sum for complete, maximal trials before choosing the single maximum.
  total <- high(x[, c(1, 3, 5)]) + high(x[, c(2, 4, 6)])
  x[x <= 0 | !complete] <- NA
  allgrip <- high(x)
  x[is.na(effort) | effort != 1] <- NA
  count <- rowSums(is.finite(x))
  stopifnot(sum(count == 6) > 0, all(abs(total[count == 6] - g$mgdcgsz[count == 6]) < 1e-6))
  data.frame(
    g[key],
    complete,
    status_na = is.na(g$mgdexsts),
    onehand = g$mgdexsts == 2,
    allgrip,
    grip = high(x),
    firstfour = high(x[, 1:4]),
    count
  )
}

one <- function(y) {
  message("Reading ", y)
  demo <- demographics(y)
  checkkey(demo, y)
  d <- demo
  days <- lapply(1:2, function(i) read_day(y, i))
  joins <- data.frame()
  add <- function(z, lab) {
    checkkey(z, y)
    tmp <- merge(d, z, by = key, sort = FALSE, all.x = TRUE)
    checkkey(tmp, y)
    stopifnot(nrow(tmp) == nrow(demo))
    joins <<- rbind(
      joins,
      data.frame(
        Year = y,
        component = lab,
        before = nrow(d),
        source = nrow(z),
        matched = sum(d$seqn %in% z$seqn),
        after = nrow(tmp)
      )
    )
    d <<- tmp
  }
  add(days[[1]], "day1")
  add(days[[2]], "day2")
  add(grips(y), "MGX")
  add(anthropometry(y), "BMX")
  add(codes(y, "diq", "diq010"), "DIQ")
  add(codes(y, "smq", "smq020"), "SMQ")
  add(codes(y, "paq", c("paq650", "paq665")), "PAQ")
  setDT(d)
  d[, pos := is.finite(wtdr2d1) & wtdr2d1 > 0 & is.finite(sdmvpsu) & is.finite(sdmvstra)]
  d[, adult := pos & !is.na(age) & age >= 45]
  d[, ok := adult & ok1 %in% TRUE & ok2 %in% TRUE & is.finite(wtdr2d2) & wtdr2d2 > 0]
  stopifnot(with(d, all(wtdr2d1[ok] == wtdr2d2[ok])))
  d[, named := ok & !unknown1 & !unknown2]
  d[, eligible := named & chrono1 & chrono2 & nutrients1 & nutrients2]
  d[, stable := eligible & n1 == n2 & n1 %in% 2:3]
  d[,
    dm := fcase(
      diq010 %in% 1, 1, diq010 %in% c(2, 3), 0,
      default = NA_real_
    )
  ]
  d[,
    smoke := fcase(
      smq020 == 1, 1, smq020 == 2, 0,
      default = NA_real_
    )
  ]
  d[,
    active := fcase(
      paq650 == 1 | paq665 == 1, 1, paq650 == 2 & paq665 == 2, 0,
      default = NA_real_
    )
  ]
  d[, cc := complete.cases(age, sex, race, education, height, weight, dm, smoke, active, wk1, wk2)]
  d[, observed := is.finite(grip)]
  d[, stable50 := eligible & n501 == n502 & n501 %in% 2:3]
  d[, two := as.numeric(n1 == 2)]
  d[, two50 := as.numeric(n501 == 2)]
  d[, energy := (kcal1 + kcal2) / 2000]
  d[, protein10 := (protein1 + protein2) / 20]
  d[, week := wk1 + wk2]
  d[, agec := age - 60]
  d[, female_pct := 100 * (as.character(sex) == "female")]
  d[, grip_missing_pct := 100 * (!observed)]
  d[, protein_g := protein10 * 10]
  d[, kcal := energy * 1000]
  d[, plausible := between(kcal1, 500, 5000) & between(kcal2, 500, 5000)]
  flow <- d[, .(
    Year = y,
    demo = .N,
    positive = sum(pos),
    adult = sum(adult),
    reliable = sum(ok),
    eligible = sum(eligible),
    stable2 = sum(stable & n1 == 2),
    stable3 = sum(stable & n1 == 3),
    tested = sum(eligible & complete %in% TRUE),
    observed = sum(eligible & observed),
    six = sum(eligible & count %in% 6),
    onehand = sum(eligible & observed & onehand),
    full = sum(eligible & observed & cc),
    model2 = sum(stable & two == 1 & observed & cc),
    model3 = sum(stable & two == 0 & observed & cc)
  )]
  qc <- d[
    eligible == TRUE,
    .(
      Year = y,
      max_kcal_error = max(abs(k1 - kcal1), abs(k2 - kcal2)),
      max_protein_error = max(abs(p1 - protein1), abs(p2 - protein2)),
      status_missing = sum(is.na(status_na) | status_na),
      lower_kg = min(grip, na.rm = TRUE),
      upper_kg = max(grip, na.rm = TRUE),
      usable_if_any_effort = sum(is.finite(allgrip)),
      no_positive_maximal = sum(complete %in% TRUE & !observed)
    )
  ]
  stopifnot(qc$max_kcal_error < 1e-6, qc$max_protein_error < 1e-6, !anyNA(d$eligible))
  list(d = d[pos == TRUE], flow = flow, qc = qc, joins = joins)
}
raw <- lapply(years, one)
for (t in c("flow", "qc", "joins")) {
  saveTab(rbindlist(lapply(raw, "[[", t)), t)
}
dt <- rbindlist(lapply(raw, "[[", "d"))
rm(raw)
print(fread("results/muscle/us/flow.csv"))
stopifnot(
  all(dt$pos),
  !anyDuplicated(dt$seqn),
  nrow(dt) == 15179,
  sum(dt$eligible) == 5050,
  sum(dt$stable & dt$two == 1) == 619,
  sum(dt$stable & dt$two == 0) == 2562,
  dt[, max(uniqueN(Year)), by = sdmvstra][, max(V1)] == 1
)
for (nm in c("race", "education", "sex", "Year")) {
  dt[, (nm) := factor(get(nm))]
}
stopifnot(
  nlevels(droplevels(dt$education[dt$eligible])) == 5,
  nlevels(dt$race) == 5,
  nlevels(dt$sex) == 2,
  mean(dt$female_pct) > 20
)

# Each cycle spans two years. Keep everyone with a positive two-day weight.
# Subpopulation restrictions follow design construction.
full <- as.data.frame(dt)
stopifnot(length(unique(full$Year)) == 2L, all(full$wtdr2d1 > 0))
full$wt <- full$wtdr2d1 / 2
D <- survey::svydesign(ids = ~sdmvpsu, strata = ~sdmvstra, weights = ~wt, nest = TRUE, data = full)
stopifnot(
  inherits(D, "survey.design"),
  nrow(D$variables) == sum(full$pos),
  all(weights(D) == full$wt | abs(weights(D) - full$wt) < 1e-7)
)


# Restrict domains only after design construction. Models retain full precision and residual df.
dose <- full$eligible & full$observed & full$cc
meal <- full$stable & full$observed & full$cc
base <- "agec*sex+I(agec^2)"
more <- paste0(base, "+race+education+Year+dm+week+smoke+active")
adjust <- paste0(more, "+height+weight")

model <- function(mask, term, stage, covariates = "", response = "grip") {
  stopifnot(!anyNA(mask))
  z <- D[mask, ]
  f <- as.formula(paste(
    response,
    "~",
    paste(c(term, covariates[nzchar(covariates)]), collapse = "+")
  ))
  fit <- survey::svyglm(f, design = z, na.action = na.fail)
  b <- unname(coef(fit)[term])
  s <- sqrt(vcov(fit)[term, term])
  df <- fit$df.residual
  w <- weights(z)
  r <- residuals(fit, type = "response")
  stopifnot(sum(mask) == length(r), df > 0, all(is.finite(coef(fit))), s > 0, fit$converged)
  mat <- model.matrix(fit)[, -1, drop = FALSE]
  vif <- if (ncol(mat) > 1) max(diag(solve(cov.wt(mat, wt = w, cor = TRUE)$cor))) else 1
  row <- data.table(
    model = stage,
    term = term,
    outcome = response,
    n = sum(mask),
    n_two = if (startsWith(term, "two")) sum(z$variables[[term]]) else NA_real_,
    estimate = b,
    se = s,
    lower = b - qt(.975, df) * s,
    upper = b + qt(.975, df) * s,
    p = 2 * pt(-abs(b / s), df),
    design_df = survey::degf(z),
    df,
    kish = sum(w)^2 / sum(w^2),
    rank = fit$rank,
    max_vif = vif,
    max_hat = max(hatvalues(fit)),
    rmse = sqrt(weighted.mean(r^2, w)),
    max_abs_residual = max(abs(r))
  )
  list(row = row, fit = fit)
}
main <- list(
  model(meal, "two", "raw"),
  model(meal, "two", "basic", base),
  model(meal, "two", "full", adjust),
  model(meal, "two", "full_energy_protein", paste0(adjust, "+energy+protein10")),
  model(dose, "protein10", "raw"),
  model(dose, "protein10", "energy", "energy"),
  model(dose, "protein10", "basic", paste0(base, "+energy")),
  model(dose, "protein10", "full", paste0(adjust, "+energy"))
)
models <- rbindlist(lapply(main, "[[", "row"))
models[model == "full", p_holm := p.adjust(p, "holm")]
saveTab(models, "models")
print(models[, .(model, term, n, n_two, estimate, lower, upper, p, p_holm, df)])
groups <- list(
  all = dose,
  two = meal & full$two == 1,
  three = meal & full$two == 0,
  observed = full$eligible & full$observed,
  eligible = full$eligible,
  eligible_two = full$stable & full$two == 1,
  eligible_three = full$stable & full$two == 0
)

tab <- function(label) {
  z <- D[groups[[label]], ]
  w <- weights(z)
  df <- survey::degf(z)
  vars <- c("age", "female_pct", "protein_g", "kcal", "grip_missing_pct")
  if (!startsWith(label, "eligible")) {
    vars <- c(vars, "grip")
  }
  if (label %in% c("all", "two", "three")) {
    vars <- c(vars, "height", "weight", "dm", "smoke", "active")
  }
  # Retrieve the unrounded statistic before applying the design-based t critical value.
  est <- survey::svymean(reformulate(vars), design = z, na.rm = FALSE)
  b <- as.numeric(coef(est))
  s <- as.numeric(survey::SE(est))
  stopifnot(df > 0, all(is.finite(b)), all(is.finite(s)))
  data.table(
    group = label,
    n = length(w),
    df,
    variable = vars,
    estimate = b,
    se = s,
    lower = b - qt(.975, df) * s,
    upper = b + qt(.975, df) * s
  )
}
means <- rbindlist(lapply(names(groups), tab))
saveTab(means, "means")
print(means[variable == "grip"])

# Individual-variable deficits can overlap. The last two columns partition valid grip records.
miss <- rbindlist(lapply(c("eligible", "eligible_two", "eligible_three"), function(label) {
  dt[
    groups[[label]],
    .(
      group = label,
      n = .N,
      no_grip = sum(!observed),
      no_grip_cc = sum(!observed & cc),
      no_education = sum(is.na(education)),
      no_height = sum(is.na(height)),
      no_weight = sum(is.na(weight)),
      no_dm = sum(is.na(dm)),
      no_smoke = sum(is.na(smoke)),
      no_activity = sum(is.na(active)),
      with_grip_no_covariates = sum(observed & !cc),
      with_grip_complete = sum(observed & cc)
    )
  ]
}))
stopifnot(all(miss$n == miss$no_grip + miss$with_grip_no_covariates + miss$with_grip_complete))
saveTab(miss, "missing")

# Survey support, domain sample sizes and weights.
support <- function(label) {
  mask <- if (label == "design") rep(TRUE, nrow(full)) else groups[[label]]
  z <- D[mask, ]
  w <- weights(z)
  ids <- dt[mask, uniqueN(sdmvpsu), by = sdmvstra]
  data.table(
    group = label,
    n = length(w),
    strata = nrow(ids),
    psu = sum(ids$V1),
    singleton = sum(ids$V1 == 1),
    design_df = survey::degf(z),
    wt_min = min(w),
    wt_max = max(w),
    kish = sum(w)^2 / sum(w^2),
    wt_sum = sum(w)
  )
}
saveTab(rbindlist(lapply(c("design", names(groups)), support)), "design")

both <- function(stage, mask, covariates = adjust, response = "grip") {
  list(
    model(mask & full$stable, "two", stage, covariates, response)$row,
    model(mask & full$eligible, "protein10", stage, paste0(covariates, "+energy"), response)$row
  )
}
checks <- c(
  both("six_maximal", dose & full$count %in% 6),
  both("first_two_per_hand", full$cc & is.finite(full$firstfour), adjust, "firstfour"),
  both("any_effort", full$cc & is.finite(full$allgrip), adjust, "allgrip"),
  both("energy_range", dose & full$plausible),
  both("without_size", dose, more),
  both("basic_available", full$observed, base),
  list(model(full$stable50 & dose, "two50", "meal_50kcal", adjust)$row)
)
saveTab(rbindlist(checks), "sensitivity")
quad <- model(dose, "I(protein10^2)", "quadratic", paste0("protein10+energy+", adjust))$row
saveTab(quad, "quadratic")

scenario <- function(entry, mask, term) {
  fit <- entry$fit
  z <- D[mask & full$cc, ]
  x <- z$variables
  missing <- !x$observed
  shifted <- if (term == "two") missing & x$two == 1 else missing
  preds <- as.numeric(predict(
    fit,
    newdata = x[missing, , drop = FALSE],
    type = "response",
    se.fit = FALSE
  ))
  stopifnot(all(is.finite(preds)), sum(missing) == length(preds))
  z$variables$grip[missing] <- preds
  rbindlist(lapply(c(-5, 0, 5), function(delta) {
    new <- z
    new$variables$grip[shifted] <- new$variables$grip[shifted] + delta
    b <- coef(survey::svyglm(formula(fit), design = new, na.action = na.fail))[term]
    if (delta == 0) {
      stopifnot(abs(b - entry$row$estimate) < 1e-7)
    }
    data.table(
      term = term,
      delta_kg = delta,
      n = nrow(x),
      imputed = sum(missing),
      shifted = sum(shifted),
      estimate = unname(b)
    )
  }))
}
saveTab(
  rbind(scenario(main[[3]], full$stable, "two"), scenario(main[[8]], full$eligible, "protein10")),
  "scenarios"
)

# Aggregate diagnostic by decile of fitted values. Never export individual residuals.
diag_bins <- function(entry, mask) {
  pred <- as.numeric(fitted(entry$fit))
  bins <- cut(pred, quantile(pred, seq(0, 1, 0.1)), include.lowest = TRUE, labels = FALSE)
  tmp <- data.table(
    bin = bins,
    mu = pred,
    w = full$wt[mask],
    r = as.numeric(residuals(entry$fit, type = "response"))
  )
  tmp[,
    .(
      term = entry$row$term,
      n = .N,
      fitted_kg = weighted.mean(mu, w),
      mean_residual_kg = weighted.mean(r, w),
      rmse_kg = sqrt(weighted.mean(r^2, w))
    ),
    by = bin
  ][order(bin)]
}
saveTab(rbind(diag_bins(main[[3]], meal), diag_bins(main[[8]], dose)), "residuals")

# Cross-check mean contrast and full-rank model degrees.
stopifnot(
  abs(
    means[group == "two" & variable == "grip", estimate] -
      means[group == "three" & variable == "grip", estimate] -
      models[term == "two" & model == "raw", estimate]
  ) <
    1e-7,
  all(models$df == models$design_df - models$rank + 1)
)
writeLines(capture.output(sessionInfo()), file.path(outdir, "session.txt"))
