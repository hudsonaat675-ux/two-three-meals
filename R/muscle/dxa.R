# NHANES 2011-18 DXA, 2026-12-27 v1.0. Run with Rscript --vanilla run_all.R nhanes.
# Dietary extraction consistent with R/01_us.R. No person-level output.
library(data.table)
stopifnot(requireNamespace("survey", quietly = TRUE))
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
set.seed(20261227)
outdir <- "results/muscle/dxa"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

saveTab <- function(x, name) fwrite(x, file.path(outdir, paste0(name, ".csv")), na = "")
source("R/muscle/diet.R")
years <- c("2011-2012", "2013-2014", "2015-2016", "2017-2018")

scans <- function(y) {
  raw <- c("dxdlale", "dxdllle", "dxdrale", "dxdrlle")
  flags <- paste0("dxa", rep(c("la", "ll", "ra", "rl"), each = 2), c("bv", "tv"))
  q <- codes(y, "dxx", c("dxaexsts", flags, raw))
  checkkey(q, y)
  stopifnot(all(q$dxaexsts %in% 1:6))
  # Valid bone and soft-tissue flags for all four limbs. Exclude missing lean mass.
  clean <- rowSums(as.matrix(q[flags]) == 0, na.rm = TRUE) == 8
  z <- q[raw]
  obs <- clean &
    q$dxaexsts == 1 &
    rowSums(is.finite(as.matrix(z)) & as.matrix(z) > 0, na.rm = TRUE) == 4
  stopifnot(all(rowSums(!is.finite(as.matrix(z)))[clean & !obs] == 4))
  data.frame(
    q[key],
    status = q$dxaexsts,
    limbs_valid = clean,
    alm = ifelse(obs, rowSums(z) / 1000, NA_real_)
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
  add(scans(y), "DXX")
  add(anthropometry(y), "BMX")
  add(codes(y, "diq", "diq010"), "DIQ")
  add(codes(y, "smq", "smq020"), "SMQ")
  add(codes(y, "paq", c("paq650", "paq665")), "PAQ")
  setDT(d)
  d[, pos := is.finite(wtdr2d1) & wtdr2d1 > 0 & is.finite(sdmvpsu) & is.finite(sdmvstra)]
  d[, adult := pos & !is.na(age) & age >= 45 & age <= 59]
  d[, ok := adult & ok1 %in% TRUE & ok2 %in% TRUE & is.finite(wtdr2d2) & wtdr2d2 > 0]
  stopifnot(with(d, all(wtdr2d1[ok] == wtdr2d2[ok])))
  d[, named := ok & !unknown1 & !unknown2]
  d[, diet_ok := named & chrono1 & chrono2 & nutrients1 & nutrients2]
  d[, eligible := diet_ok & !(status %in% 3)]
  d[, bmi := weight / (height / 100)^2]
  d[, almi := alm / (height / 100)^2]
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
  d[, observed := is.finite(alm)]
  d[, stable50 := eligible & n501 == n502 & n501 %in% 2:3]
  d[, two := as.numeric(n1 == 2)]
  d[, two50 := as.numeric(n501 == 2)]
  d[, energy := (kcal1 + kcal2) / 2000]
  d[, protein10 := (protein1 + protein2) / 20]
  d[, week := wk1 + wk2]
  d[, agec := age - 52]
  d[, female_pct := 100 * (as.character(sex) == "female")]
  d[, dxa_missing_pct := 100 * (!observed)]
  d[, protein_g := protein10 * 10]
  d[, kcal := energy * 1000]
  d[, plausible := between(kcal1, 500, 5000) & between(kcal2, 500, 5000)]
  flow <- d[, .(
    Year = y,
    demo = .N,
    positive = sum(pos),
    adult = sum(adult),
    reliable = sum(ok),
    diet_ok = sum(diet_ok),
    pregnancy = sum(diet_ok & status %in% 3),
    eligible = sum(eligible),
    observed = sum(eligible & observed),
    stable2 = sum(stable & two == 1),
    stable3 = sum(stable & two == 0),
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
      status_missing = sum(is.na(status)),
      completed = sum(status %in% 1),
      arm_or_leg_invalid = sum(status %in% 1 & !limbs_valid),
      valid_flags_missing_alm = sum(status %in% 1 & limbs_valid & !observed),
      scan_invalid = sum(status %in% 2),
      over_weight_limit = sum(status %in% 4),
      over_height_limit = sum(status %in% 5),
      other_nonresponse = sum(status %in% 6),
      lower_kg = min(alm, na.rm = TRUE),
      upper_kg = max(alm, na.rm = TRUE)
    )
  ]
  stopifnot(
    qc$max_kcal_error < 1e-6,
    qc$max_protein_error < 1e-6,
    !anyNA(d$eligible),
    all(d$height[d$cc] > 0),
    all(d$weight[d$cc] > 0)
  )
  list(d = d[pos == TRUE], flow = flow, qc = qc, joins = joins)
}
raw <- lapply(years, one)
for (t in c("flow", "qc", "joins")) {
  saveTab(rbindlist(lapply(raw, "[[", t)), t)
}
dt <- rbindlist(lapply(raw, "[[", "d"))
rm(raw)
print(fread("results/muscle/dxa/flow.csv"))
stopifnot(
  all(dt$pos),
  !anyDuplicated(dt$seqn),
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
stopifnot(length(unique(full$Year)) == 4L, all(full$wtdr2d1 > 0))
full$wt <- full$wtdr2d1 / 4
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

model <- function(mask, term, stage, covariates = "", response = "alm") {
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
groups <- list(
  all = dose,
  two = meal & full$two == 1,
  three = meal & full$two == 0,
  eligible = full$eligible,
  eligible_two = full$stable & full$two == 1,
  eligible_three = full$stable & full$two == 0,
  bmi_lt25 = full$eligible & full$bmi < 25 & is.finite(full$bmi),
  bmi_25_lt30 = full$eligible & full$bmi >= 25 & full$bmi < 30 & is.finite(full$bmi),
  bmi_30_lt35 = full$eligible & full$bmi >= 30 & full$bmi < 35 & is.finite(full$bmi),
  bmi_35_lt40 = full$eligible & full$bmi >= 35 & full$bmi < 40 & is.finite(full$bmi),
  bmi_ge40 = full$eligible & full$bmi >= 40 & is.finite(full$bmi)
)
for (y in years) {
  groups[[y]] <- full$eligible & full$Year == y
}

tab <- function(label) {
  z <- D[groups[[label]], ]
  w <- weights(z)
  df <- survey::degf(z)
  vars <- c("age", "female_pct", "protein_g", "kcal", "dxa_missing_pct")
  if (label %in% c("all", "two", "three")) {
    vars <- c(vars, "alm", "almi", "height", "weight", "bmi", "dm", "smoke", "active")
  }
  # Aggregate only the expected domain-singleton warnings and preserve all other warnings.
  count <- 0L
  est <- withCallingHandlers(
    survey::svymean(reformulate(vars), z, na.rm = FALSE),
    warning = function(w) {
      if (grepl("has only one PSU at stage 1", conditionMessage(w), fixed = TRUE)) {
        count <<- count + 1L
        invokeRestart("muffleWarning")
      }
    }
  )
  b <- as.numeric(coef(est))
  s <- as.numeric(survey::SE(est))
  stopifnot(df > 0, all(is.finite(b)), all(is.finite(s)))
  data.table(
    group = label,
    n = length(w),
    singleton_warnings = count,
    n_missing_dxa = sum(!z$variables$observed),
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
print(means[variable == "dxa_missing_pct"])

# Individual-variable deficits can overlap. The last two columns partition valid dxa records.
miss <- rbindlist(lapply(c("eligible", "eligible_two", "eligible_three"), function(label) {
  dt[
    groups[[label]],
    .(
      group = label,
      n = .N,
      no_dxa = sum(!observed),
      no_dxa_cc = sum(!observed & cc),
      no_education = sum(is.na(education)),
      no_height = sum(is.na(height)),
      no_weight = sum(is.na(weight)),
      no_dm = sum(is.na(dm)),
      no_smoke = sum(is.na(smoke)),
      no_activity = sum(is.na(active)),
      with_dxa_no_covariates = sum(observed & !cc),
      with_dxa_complete = sum(observed & cc)
    )
  ]
}))
stopifnot(all(miss$n == miss$no_dxa + miss$with_dxa_no_covariates + miss$with_dxa_complete))
saveTab(miss, "missing")

# Survey support, domain sample sizes and weights.
support <- function(label) {
  mask <- if (label == "design") rep(TRUE, nrow(full)) else groups[[label]]
  z <- D[mask, ]
  w <- weights(z)
  ids <- dt[mask, uniqueN(sdmvpsu), by = sdmvstra]
  if (label != "design") {
    stopifnot(unique(means[group == label, singleton_warnings]) == sum(ids$V1 == 1))
  }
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
fits <- list()
for (target in c("alm", "almi")) {
  for (term0 in c("two", "protein10")) {
    mask0 <- if (term0 == "two") meal else dose
    reg <- function(label, covs = "", mask = mask0, term = term0) {
      rhs <- paste(
        c(covs[nzchar(covs)], if (term0 == "protein10" && label != "raw") "energy"),
        collapse = "+"
      )
      model(mask, term, label, rhs, target)
    }
    cur <- list(
      reg("raw"),
      reg("basic", base),
      reg("without_size", more),
      reg("height", paste0(more, "+height")),
      reg("full", adjust),
      reg("energy_range", adjust, mask0 & full$plausible),
      reg("bmi_lt40", adjust, mask0 & full$bmi < 40),
      reg("only_2011_14", adjust, mask0 & full$Year %in% years[1:2])
    )
    if (term0 == "two") {
      cur <- c(
        cur,
        list(
          reg("full_energy_protein", paste0(adjust, "+energy+protein10")),
          reg("meal_50kcal", adjust, full$stable50 & dose, "two50")
        )
      )
    }
    if (term0 == "protein10") {
      cur <- c(cur, list(reg("quadratic", paste0("protein10+", adjust), mask0, "I(protein10^2)")))
    }
    fits <- c(fits, cur)
  }
}
models <- rbindlist(lapply(fits, "[[", "row"))
models[model == "full", p_holm := p.adjust(p, "holm")]
stopifnot(nrow(models[model == "full"]) == 4, all(models$df == models$design_df - models$rank + 1))
for (target in c("alm", "almi")) {
  stopifnot(
    abs(
      means[group == "two" & variable == target, estimate] -
        means[group == "three" & variable == target, estimate] -
        models[outcome == target & term == "two" & model == "raw", estimate]
    ) <
      1e-7
  )
}
select <- models$model %in% c("raw", "basic", "without_size", "height", "full")
saveTab(models[select], "models")
saveTab(models[!select], "sensitivity")
print(models[
  model %in% c("full", "height"),
  .(model, term, outcome, n, n_two, estimate, lower, upper, p, p_holm)
])
main <- fits[models$model == "full"]

diagnostics <- function(entry) {
  z <- entry$fit$survey.design
  pred <- as.numeric(fitted(entry$fit))
  bins <- cut(pred, quantile(pred, seq(0, 1, 0.1)), include.lowest = TRUE, labels = FALSE)
  tmp <- data.table(
    bin = bins,
    mu = pred,
    w = weights(z),
    r = as.numeric(residuals(entry$fit, type = "response"))
  )
  tmp[,
    .(
      term = entry$row$term,
      outcome = entry$row$outcome,
      n = .N,
      fitted = weighted.mean(mu, w),
      mean_residual = weighted.mean(r, w),
      rmse = sqrt(weighted.mean(r^2, w))
    ),
    by = bin
  ][order(bin)]
}
saveTab(rbindlist(lapply(main, diagnostics)), "residuals")

scenario <- function(entry) {
  fit <- entry$fit
  target <- entry$row$outcome
  term <- entry$row$term
  m <- if (term == "two") full$stable else full$eligible
  z <- D[m & full$cc, ]
  x <- z$variables
  missing <- !x$observed
  preds <- as.numeric(predict(
    fit,
    newdata = x[missing, , drop = FALSE],
    type = "response",
    se.fit = FALSE
  ))
  stopifnot(all(is.finite(preds)), sum(missing) == length(preds))
  z$variables[[target]][missing] <- preds
  scale <- if (target == "alm") rep(1, nrow(x)) else 1 / (x$height / 100)^2
  modes <- if (term == "two") "two_only" else c("all", "protein_slope")
  rbindlist(lapply(modes, function(mode) {
    shape <- switch(
      mode,
      two_only = x$two,
      all = rep(1, nrow(x)),
      protein_slope = x$protein10 - weighted.mean(x$protein10, weights(z))
    )
    deltas <- c(-1, 0, 1) * ifelse(mode == "protein_slope", 0.1, 1)
    rbindlist(lapply(deltas, function(delta) {
      new <- z
      new$variables[[target]] <- z$variables[[target]] + ifelse(missing, delta * scale * shape, 0)
      b <- coef(survey::svyglm(formula(fit), design = new, na.action = na.fail))[term]
      if (delta == 0) {
        stopifnot(abs(b - entry$row$estimate) < 1e-7)
      }
      data.table(
        term = term,
        outcome = target,
        mode = mode,
        delta_kg = delta,
        n = nrow(x),
        imputed = sum(missing),
        applies_to = sum(missing & shape != 0),
        estimate = unname(b)
      )
    }))
  }))
}
saveTab(rbindlist(lapply(main, scenario)), "scenarios")
writeLines(capture.output(sessionInfo()), file.path(outdir, "session.txt"))

# Post hoc. Same two groups, both exposures and energy. Report both outcomes and slopes.
posthoc <- function(target) {
  z <- D[meal, ]
  rhs <- paste0("two+protein10+energy+", adjust)
  fit0 <- survey::svyglm(as.formula(paste(target, "~", rhs)), design = z, na.action = na.fail)
  fit1 <- survey::svyglm(
    as.formula(paste(target, "~", rhs, "+two:protein10")),
    design = z,
    na.action = na.fail
  )
  stopifnot(
    length(residuals(fit0)) == sum(meal),
    length(residuals(fit1)) == sum(meal),
    abs(coef(fit0)["two"] - models[model == "full_energy_protein" & outcome == target, estimate]) <
      1e-7
  )
  contrast <- function(fit, label, terms, model_label) {
    b <- coef(fit)
    df <- fit$df.residual
    stopifnot(fit$converged, all(is.finite(b)), all(terms %in% names(b)), df > 0)
    a <- as.numeric(names(b) %in% terms)
    est <- sum(a * b)
    s <- sqrt(drop(t(a) %*% vcov(fit) %*% a))
    data.table(
      model = model_label,
      term = label,
      outcome = target,
      n = sum(meal),
      n_two = sum(z$variables$two),
      n_three = sum(1 - z$variables$two),
      estimate = est,
      se = s,
      lower = est - qt(.975, df) * s,
      upper = est + qt(.975, df) * s,
      p = 2 * pt(-abs(est / s), df),
      df = df
    )
  }
  ans <- rbind(
    contrast(fit0, "two", "two", "joint"),
    contrast(fit0, "protein10", "protein10", "joint"),
    contrast(fit1, "two:protein10", "two:protein10", "interaction"),
    contrast(fit1, "protein10_three", "protein10", "interaction"),
    contrast(fit1, "protein10_two", c("protein10", "two:protein10"), "interaction")
  )
  stopifnot(
    abs(
      ans[term == "protein10_two", estimate] -
        ans[term == "protein10_three", estimate] -
        ans[term == "two:protein10", estimate]
    ) <
      1e-8
  )
  ans
}
joint <- rbindlist(lapply(c("alm", "almi"), posthoc))
joint[term == "two:protein10", interaction_p_holm := p.adjust(p, "holm")]
saveTab(joint, "posthoc_joint")
print(joint)
flex <- paste0(
  more,
  "+I(height-170)+I(weight-80)+I((height-170)^2)+I((weight-80)^2)+sex:height+sex:weight"
)

# Mean-center the two linear interactions for numerical interpretability.
flex <- sub("sex:height[+]sex:weight", "sex:I(height-170)+sex:I(weight-80)", flex)
alt <- rbindlist(lapply(c("alm", "almi"), function(target) {
  rbind(
    model(meal, "two", "nonlinear_size", flex, target)$row,
    model(dose, "protein10", "nonlinear_size", paste0(flex, "+energy"), target)$row
  )
}))
saveTab(alt, "posthoc_size")
