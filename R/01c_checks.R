# Step 1c. Use the domains and contrasts from step 1b.
# Check recall order and meal coding, then fit the HbA1c models.
# The stable-pattern design S, covariates and term() are reused in step 1e.
short <- c(
  "dc",
  "dmx",
  "dp",
  "dmatched",
  "dfib",
  "joint",
  "grainmix",
  "cc_Total_Grains",
  "cc_Total_Mixed",
  "cc_Total_SweetDrinks"
)
alts <- list(
  All = P,
  NoBrunch = subset(P, !brunch1 & !brunch2),
  NoComida = subset(P, !comida1 & !comida2),
  NoExtended = subset(P, !extended1 & !extended2),
  NoLiquid = subset(P, !liquid1 & !liquid2),
  BothRange = subset(P, k1 >= 500 & k2 >= 500 & k1 <= 5000 & k2 <= 5000),
  SameDayType = subset(P, sameweek),
  Weekdays = subset(P, week == 0),
  Weekends = subset(P, week == 2),
  First = subset(P, first),
  Second = subset(P, !first),
  early = subset(P, era == "early"),
  late = subset(P, era == "late"),
  pre15 = subset(P, as.character(Year) < "2015"),
  post15 = subset(P, as.character(Year) >= "2015")
)
for (y in years) {
  alts[[y]] <- subset(P, Year == y)
}
sens <- rbindlist(lapply(names(alts), function(g) tab(alts[[g]], short, g)))
reclass <- tab(subset(D, pair50), c("delta50", "peak50"), "Meal50")
reclass[, variable := c("dc", "dmx")]
smooth <- tab(P, c("dc", "dmx15"), "Merge15")
smooth[, variable := c("dc", "dmx")]

term <- function(fit, t, lab) {
  df <- fit$df.residual
  b <- unname(coef(fit)[t])
  s <- sqrt(unname(vcov(fit)[t, t]))
  stopifnot(is.finite(b), is.finite(s), df > 0)
  data.table(
    model = lab,
    variable = t,
    n = nobs(fit),
    estimate = b,
    se = s,
    df,
    lower = b - qt(.975, df) * s,
    upper = b + qt(.975, df) * s,
    p = 2 * pt(-abs(b / s), df)
  )
}
bal <- rbindlist(lapply(c("dc", "dmx", "dp", "dmatched", "dfib"), function(v) {
  fit <- survey::svyglm(reformulate(c("order2", "dweek"), response = v), design = P)
  z <- term(fit, "(Intercept)", "Balanced")
  z[, variable := v]
  z[, group := "Balanced"]
  z
}))
sens <- rbindlist(list(sens, reclass, smooth, bal), fill = TRUE)
saveTab(sens, "sensitivity")

diagD <- function(s, nm) {
  z <- unique(s$variables[c("sdmvstra", "sdmvpsu")])
  w <- weights(s)
  data.table(
    group = nm,
    n = length(w),
    strata = length(unique(z$sdmvstra)),
    psu = nrow(z),
    singleton = sum(table(z$sdmvstra) == 1),
    df = survey::degf(s),
    min_w = min(w),
    max_w = max(w),
    max_share = max(w) / sum(w),
    kish = sum(w)^2 / sum(w * w)
  )
}
allgroups <- c(list(full = D, eligible = A, stable = S), groups, alts[-1])
saveTab(rbindlist(lapply(names(allgroups), function(nm) diagD(allgroups[[nm]], nm))), "design")
inter <- rbindlist(lapply(c("dc", "dmx"), function(v) {
  rbindlist(lapply(c("omit", "dm", "omit:dm", "Year", "dayorder"), function(g) {
    form <- as.formula(paste(v, "~", if (g == "omit:dm") "omit*dm" else g))
    fit <- survey::svyglm(form, design = P)
    tst <- survey::regTermTest(fit, as.formula(paste("~", g)))
    data.table(
      variable = v,
      term = g,
      n = nobs(fit),
      F = as.numeric(tst$Ftest),
      numdf = tst$df,
      dendf = tst$ddf,
      p = as.numeric(tst$p)
    )
  }))
}))
inter[, family := ifelse(term %in% c("Year", "dayorder"), "temporal", "subgroup")]
inter[, p_holm := p.adjust(p, "holm"), by = family]
saveTab(inter, "tests")

# Post-estimation summaries. Ratios of weighted means. Preserve covariance between both nutrients.
offset <- rbindlist(lapply(c("All", "B", "L", "D", "DM", "Other"), function(g) {
  s <- groups[[g]]
  z <- survey::svymean(~ restored + ccOmitted + prestored + ppOmitted, s)
  out <- survey::svycontrast(
    z,
    list(
      carb = quote(-100 * restored / ccOmitted),
      protein = quote(-100 * prestored / ppOmitted),
      gap = quote(-100 * restored / ccOmitted + 100 * prestored / ppOmitted)
    )
  )
  e <- as.numeric(coef(out))
  se <- as.numeric(survey::SE(out))
  df <- survey::degf(s)
  data.table(
    group = g,
    ratio = names(coef(out)),
    estimate = e,
    se,
    lower = e - qt(.975, df) * se,
    upper = e + qt(.975, df) * se
  )
}))
saveTab(offset, "offset")
ref <- subset(S, n1 == 3)
ref <- update(
  ref,
  sym = 50 * (round(c1 - c2, 5) * round(mx1 - mx2, 5) < 0),
  sym10 = 50 * (abs(c1 - c2) > 10.000001 & abs(mx1 - mx2) > 10.000001 & (c1 - c2) * (mx1 - mx2) < 0)
)
saveTab(tab(ref, c("sym", "sym10"), "Both3_symmetric"), "day_variation")

# Descriptive benchmark for weighted subpopulations and missing measurements.
gdesc <- list(
  Paired = P,
  Two = subset(S, two == 1),
  Three = subset(S, two == 0),
  Eligible = A,
  Measured = subset(A, is.finite(a1c)),
  Missing = subset(A, !is.finite(a1c))
)
saveTab(
  rbindlist(lapply(names(gdesc), function(g) {
    s <- gdesc[[g]]
    ans <- tab(s, c("age", "woman", "older", "week", "avgc", "max20", "avgk", "knownlab"), g)
    dmstat <- tab(subset(s, is.finite(dm)), "diabetes", g)
    if (g != "Missing") {
      ans <- rbind(ans, tab(subset(s, is.finite(a1c)), "a1c", g))
    }
    rbind(ans, dmstat)
  })),
  "characteristics"
)

# US cross-sectional glycaemia. Outcomes are observed except for the explicitly labelled pattern shift stress test.
base <- c("agec", "I(agec^2)", "sex", "race", "education", "Year")
plus <- c(base, "week", "dm")
checkfit <- list()
bins <- list()

labmodel <- function(s, v, adjust, lab) {
  f <- reformulate(c(v, adjust), response = "a1c")
  keep <- complete.cases(s$variables[all.vars(f)])
  z <- s[keep, ]
  fit <- survey::svyglm(f, design = z)
  X <- model.matrix(fit)
  bb <- coef(fit)
  stopifnot(fit$converged, all(is.finite(bb)), fit$rank == length(bb))
  rr <- as.numeric(residuals(fit, "response"))
  fittedval <- fitted(fit)
  q <- data.table(fv = as.numeric(fittedval), r = rr, w = as.numeric(weights(z)))
  q[, bin := ceiling(10 * frank(fv, ties.method = "average") / .N)]
  bins[[lab]] <<- q[,
    .(
      model = lab,
      n = .N,
      mean_fit = weighted.mean(fv, w),
      mean_residual = weighted.mean(r, w),
      resid_sd = sd(r)
    ),
    by = bin
  ]
  cc <- cov.wt(X[, -1, drop = FALSE], wt = as.numeric(weights(z)), cor = TRUE)$cor
  checkfit[[lab]] <<- data.table(
    model = lab,
    N_source = nrow(s$variables),
    N_analyzed = nrow(X),
    n_terms = ncol(X),
    max_vif = max(diag(solve(cc))),
    max_leverage = max(hatvalues(fit)),
    max_abs_resid = max(abs(rr)),
    max_abs_mean_resid_bin = max(abs(bins[[lab]]$mean_residual))
  )
  term(fit, v, lab)
}
m <- rbindlist(list(
  labmodel(S, "two", NULL, "crude"),
  labmodel(S, "two", base, "base"),
  labmodel(S, "two", plus, "adjusted"),
  labmodel(subset(S, dm == 0), "two", c(base, "week"), "no_reported_dm"),
  labmodel(subset(S, era == "early"), "two", plus, "early"),
  labmodel(subset(S, era == "late"), "two", plus, "late"),
  labmodel(A, "max20", c(plus, "avgc", "avgk"), "max20_adjusted"),
  labmodel(subset(A, dm == 0), "max20", c(base, "week", "avgc", "avgk"), "max20_no_dm"),
  labmodel(subset(A, dm == 1), "max20", c(base, "week", "avgc", "avgk"), "max20_dm"),
  labmodel(
    subset(A, k1 >= 500 & k2 >= 500 & k1 <= 5000 & k2 <= 5000),
    "max20",
    c(plus, "avgc", "avgk"),
    "max20_range"
  )
))
saveTab(m, "hba1c")
saveTab(rbindlist(checkfit), "model_check")
saveTab(rbindlist(bins), "residuals")
fit_nl <- survey::svyglm(
  reformulate(c(plus, "avgc", "avgk", "max20", "I(max20^2)"), "a1c"),
  design = A
)
saveTab(term(fit_nl, "I(max20^2)", "quadratic_check"), "linearity")

# If missing follow-up (here, single US assay) differs from the conditional prediction only among two-meal respondents.
cc <- S[
  complete.cases(S$variables[c("two", "agec", "sex", "race", "education", "Year", "week", "dm")]),
]
f <- reformulate(c("two", plus), "a1c")
ccfit <- survey::svyglm(f, design = cc)
pr <- as.numeric(predict(ccfit, newdata = cc$variables, se.fit = FALSE))
scen <- rbindlist(lapply(c(-.5, 0, .5), function(delta) {
  dd <- cc
  dd$variables <- within(dd$variables, {
    a1c <- ifelse(is.na(a1c), pr + delta * two, a1c)
  })
  fit <- survey::svyglm(f, design = dd)
  data.table(shift_pp = delta, n = nobs(fit), estimate = coef(fit)[["two"]])
}))
saveTab(scen, "lab_scenarios")
saveTab(
  data.table(
    N = nrow(A$variables),
    education = sum(is.na(A$variables$education)),
    dm = sum(is.na(A$variables$dm)),
    hba1c = sum(is.na(A$variables$a1c))
  ),
  "missing"
)

# Extra diagnostics for paired decompositions and leverage of recall protocol.
pb <- update(P, outside_mix = cc_Extra_SweetDrinks + cc_Extra_Sweets)
zz <- survey::svymean(~ outside_mix + ccExtra + ccShared + restored, pb)
zr <- survey::svycontrast(
  zz,
  list(
    sweet_extra = quote(100 * outside_mix / ccExtra),
    extra_share = quote(100 * ccExtra / restored)
  )
)

ratio_table <- function(z) {
  df <- survey::degf(pb)
  e <- as.numeric(coef(z))
  se <- as.numeric(survey::SE(z))
  data.table(
    variable = names(coef(z)),
    estimate = e,
    se,
    lower = e - qt(.975, df) * se,
    upper = e + qt(.975, df) * se
  )
}
saveTab(rbind(ratio_table(zz), ratio_table(zr)), "extra_breakdown")
byord <- rbindlist(lapply(
  c(
    "ccShared",
    "ccExtra",
    "ccOmitted",
    "ppShared",
    "ppExtra",
    "ppOmitted",
    "restored",
    "prestored",
    "cc_Extra_SweetDrinks",
    "cc_Extra_Sweets",
    "dmx_clean",
    "dsharedmax",
    "dp",
    "dc",
    "dmx",
    "dmatched"
  ),
  function(v) {
    f <- survey::svyglm(reformulate(c("order2", "dweek"), response = v), design = pb)
    x <- term(f, "(Intercept)", v)
    x[, variable := v]
    x
  }
))
saveTab(byord, "balanced_details")
saveTab(
  tab(pb, c("dmx_clean", "dsharedmax", "dc", "dmx", "joint", "dmatched", "dbalance"), "paired"),
  "clock_checks"
)
saveTab(
  rbindlist(lapply(c("dc", "dmx", "dp", "joint", "ccShared", "ccExtra", "dmatched"), function(v) {
    z <- pb$variables[[v]]
    w <- weights(pb)
    cl <- pb$cluster[, 1]
    sw <- sum(w)
    sx <- sum(w * z)
    estimates <- (sx - tapply(w * z, cl, sum)) / (sw - tapply(w, cl, sum))
    data.table(
      variable = v,
      psus = length(estimates),
      min_leave_out = min(estimates),
      max_leave_out = max(estimates),
      raw_sd = sd(z),
      min = min(z),
      median = median(z),
      max = max(z)
    )
  })),
  "deletion"
)
saveTab(
  rbindlist(lapply(c("Two", "Three", "Paired"), function(g) {
    s <- gdesc[[g]]
    sd <- s[complete.cases(s$variables[c("a1c", "dm", "education")]), ]
    data.table(
      group = g,
      n_full = nrow(s$variables),
      n_with_lab = sum(is.finite(s$variables$a1c)),
      n_adjusted = nrow(sd$variables)
    )
  })),
  "lab_flow"
)

# Exploratory after initial estimates. Domain indicators inside joint survey means
# preserve within-PSU covariance across strata of reported diabetes.
ratioByDM <- function(s, g) {
  s <- subset(s, is.finite(dm))
  z <- survey::svymean(
    ~ I(restored * dm) +
      I(-ccOmitted * dm) +
      I(prestored * dm) +
      I(-ppOmitted * dm) +
      I(restored * (1 - dm)) +
      I(-ccOmitted * (1 - dm)) +
      I(prestored * (1 - dm)) +
      I(-ppOmitted * (1 - dm)),
    s
  )
  x <- as.numeric(coef(z))
  V <- vcov(z)
  stopifnot(all(x[c(2, 4, 6, 8)] > 0))
  # Ratios and analytic gradients, then contrasts across self-report strata
  G <- matrix(0, 4, 8)
  idx <- seq(1, 7, 2)
  G[cbind(1:4, idx)] <- 100 / x[idx + 1]
  G[cbind(1:4, idx + 1)] <- -100 * x[idx] / x[idx + 1]^2
  L <- rbind(c(1, 0, -1, 0), c(0, 1, 0, -1), c(1, -1, -1, 1))
  r <- 100 * x[idx] / x[idx + 1]
  se <- sqrt(diag(L %*% G %*% V %*% t(G) %*% t(L)))
  est <- as.vector(L %*% r)
  df <- survey::degf(s)
  d <- data.table(
    group = g,
    n_dm = sum(s$variables$dm == 1),
    n_other = sum(s$variables$dm == 0),
    term = c("carb", "protein", "gap"),
    dm = c(r[1:2], r[1] - r[2]),
    other = c(r[3:4], r[3] - r[4]),
    estimate = est,
    se,
    lower = est - qt(.975, df) * se,
    upper = est + qt(.975, df) * se,
    p = 2 * pt(-abs(est / se), df)
  )
  d[, p_holm := p.adjust(p, "holm")]
  d
}
ex <- rbindlist(lapply(
  c("All", "First", "Second", "NoLiquid", "BothRange", "NoExtended"),
  function(g) ratioByDM(alts[[g]], g)
))
stopifnot(
  max(abs(ex[group == "All", dm] - offset[group == "DM", estimate])) < 1e-6,
  max(abs(ex[group == "All", other] - offset[group == "Other", estimate])) < 1e-6
)

# Fixed common distribution (weighted pooled sample treated as reference).
# The primary and the first exploratory contrasts above are unchanged.
std0 <- update(
  P,
  std_cell = interaction(older, sex, omit, first, drop = TRUE),
  dm_group = factor(dm)
)
cells <- table(std0$variables$std_cell, std0$variables$dm_group)
stopifnot(min(cells) > 0, length(cells) == 48)
target <- survey::svytable(~std_cell, std0)
stdd <- survey::svystandardize(std0, by = ~std_cell, over = ~dm_group, population = target)
before <- prop.table(survey::svytable(~ std_cell + dm_group, std0), 2)
after <- prop.table(survey::svytable(~ std_cell + dm_group, stdd), 2)
stopifnot(max(abs(after[, 1] - after[, 2])) < 1e-8)
saveTab(
  data.table(
    cell = rownames(cells),
    n_no = cells[, 1],
    n_yes = cells[, 2],
    raw_no = as.numeric(before[, 1]),
    raw_yes = as.numeric(before[, 2]),
    standard = as.numeric(after[, 1])
  ),
  "dm_reference"
)
saveTab(rbind(ex, ratioByDM(stdd, "Standardized")), "exploratory_dm")
saveTab(
  rbindlist(lapply(c(0, 1), function(k) {
    z <- diagD(groups[[if (k == 1) "DM" else "Other"]], paste0("dm", k))
    w <- weights(stdd)[stdd$variables$dm == k]
    stopifnot(all(w > 0), length(w) == z$n)
    z$min_w <- min(w)
    z$max_w <- max(w)
    z$max_share <- max(w) / sum(w)
    z$kish <- sum(w)^2 / sum(w * w)
    z
  })),
  "dm_overlap"
)

# Exposure frequencies and complete-case table by domain.
saveTab(
  data.table(
    stage = c("all", "design", "age", "both", "names", "timed"),
    n = colSums(fread("results/us/flow.csv")[, 2:7]),
    removed = c(NA, -diff(colSums(fread("results/us/flow.csv")[, 2:7])))
  ),
  "population_flow"
)
