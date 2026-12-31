# Step 1b. Convert each person's two recalls to a single signed contrast.
# 01_us.R supplies dt and the output writer. Keep the survey domains in memory
# for steps 1c to 1e. D is the full design, P the paired sample, A all eligible
# respondents and S those with the same meal count on both recalls.
stopifnot(all(fread("results/us/qc.csv")[, max(kcal_max, carb_max, protein_max)] < 1e-6))
stopifnot(dt[, max(uniqueN(Year)), by = sdmvstra][, max(V1)] == 1, uniqueN(dt$Year) == 6)
metrics <- c("c", "mx", "p", "k", "fib", "sug", "events", "mx15")
for (nm in metrics) {
  x <- dt[[paste0(nm, 1)]]
  y <- dt[[paste0(nm, 2)]]
  dt[, (paste0(nm, "_two")) := ifelse(first, x, y)]
  dt[, (paste0(nm, "_three")) := ifelse(first, y, x)]
  dt[, (paste0("d", nm)) := round(ifelse(first, x - y, y - x), 6)]
}
dt[, dmx_clean := ifelse(first, mxclean1 - mxclean2, mxclean2 - mxclean1)]
dt[, dbalance := dc - ccShared - ccExtra - ccOmitted]
dt[, delta50 := ifelse(n501 == 2, c1 - c2, c2 - c1)]
dt[, peak50 := ifelse(n501 == 2, mx1 - mx2, mx2 - mx1)]
dt[, joint := 100 * (dc < 0 & dmx > 0)]
dt[, strict10 := 100 * (dc < -10 & dmx > 10)]
dt[, bothlow := 100 * (dc < 0 & dmx <= 0)]
dt[, bothhigh := 100 * (dc >= 0 & dmx > 0)]
dt[, reverse := 100 * (dc >= 0 & dmx <= 0)]
dt[, woman := 100 * (as.character(sex) == "female")]
dt[, older := 100 * (age >= 65)]
dt[, diabetes := 100 * dm]
dt[, order2 := ifelse(first, 0.5, -0.5)]
dt[, dweek := ifelse(first, wk1 - wk2, wk2 - wk1)]
dt[, week := wk1 + wk2]
dt[, agec := age - 60]
dt[, avgk := (k1 + k2) / 2000]
dt[, avgc := (c1 + c2) / 200]
dt[, max20 := (mx1 + mx2) / 40]
dt[, two := as.numeric(n1 == 2)]
dt[, era := ifelse(as.character(Year) < "2013", "early", "late")]
dt[, grainmix := cc_Total_Grains + cc_Total_Mixed]
dt[, restored := ccShared + ccExtra]
dt[, prestored := ppShared + ppExtra]
dt[, orderpct := 100 * first]
dt[, pairB := 100 * (omit == "B")]
dt[, pairL := 100 * (omit == "L")]
dt[, pairD := 100 * (omit == "D")]
dt[, dayorder := ifelse(first, "First", "Second")]
dt[, knownlab := 100 * is.finite(a1c)]
dt[, sameweek := wk1 == wk2]
stopifnot(
  dt[
    pair == TRUE,
    all(
      abs(dc - restored - ccOmitted) < 1e-6 &
        abs(dp - prestored - ppOmitted) < 1e-6 &
        abs(dc - cc_B - cc_L - cc_D - cc_X) < 1e-6 &
        abs(dp - pp_B - pp_L - pp_D - pp_X) < 1e-6
    )
  ],
  dt[eligible == TRUE, all(mx1 <= c1 + 1e-6 & mx2 <= c2 + 1e-6 & age <= 80)],
  dt[eligible & is.finite(a1c), all(a1c > 0 & a1c <= 30)]
)
for (nm in c("race", "education", "sex", "Year", "omit")) {
  dt[, (nm) := factor(get(nm))]
}

# Each cycle spans two years. Keep everyone with a positive two-day weight.
# Subpopulation restrictions follow design construction.
full <- as.data.frame(dt)
stopifnot(length(unique(full$Year)) == 6L, all(full$wtdr2d1 > 0))
full$wt <- full$wtdr2d1 / 6
D <- survey::svydesign(ids = ~sdmvpsu, strata = ~sdmvstra, weights = ~wt, nest = TRUE, data = full)
stopifnot(
  inherits(D, "survey.design"),
  nrow(D$variables) == sum(full$pos),
  all(weights(D) == full$wt | abs(weights(D) - full$wt) < 1e-7)
)
P <- subset(D, pair)
A <- subset(D, eligible)
S <- subset(D, stable)

# Raw, unrounded design moments. No day treated as an independent observation.
tab <- function(des, vars, label) {
  stopifnot(all(vars %in% colnames(des$variables)), !anyNA(des$variables[vars]))
  est <- survey::svymean(reformulate(vars), des, na.rm = FALSE)
  df <- survey::degf(des)
  e <- as.numeric(coef(est))
  s <- as.numeric(survey::SE(est))
  w <- weights(des)
  stopifnot(df > 0, all(is.finite(e)), all(is.finite(s)))
  data.table(
    group = label,
    n = length(w),
    df,
    kish = sum(w)^2 / sum(w^2),
    variable = vars,
    estimate = e,
    se = s,
    lower = e - qt(.975, df) * s,
    upper = e + qt(.975, df) * s
  )
}
main <- c(
  "dc",
  "dmx",
  "dk",
  "dp",
  "dfib",
  "dsug",
  "devents",
  "dmatched",
  "dmx15",
  "ccOmitted",
  "ccShared",
  "ccExtra",
  "ppOmitted",
  "ppShared",
  "ppExtra",
  "restored",
  "prestored",
  "cc_B",
  "cc_L",
  "cc_D",
  "cc_X",
  "pp_B",
  "pp_L",
  "pp_D",
  "pp_X",
  "grainmix"
)
daily <- c(paste0(metrics, "_two"), paste0(metrics, "_three"))
directions <- c("joint", "bothlow", "bothhigh", "reverse", "strict10")
demoVars <- c("age", "woman", "older", "orderpct", "knownlab", "pairB", "pairL", "pairD")
groups <- list(
  All = P,
  B = subset(P, omit == "B"),
  L = subset(P, omit == "L"),
  D = subset(P, omit == "D"),
  DM = subset(P, dm == 1),
  Other = subset(P, dm == 0)
)
for (m in c("B", "L", "D")) {
  for (i in 0:1) {
    groups[[paste0("dm", i, m)]] <- subset(P, dm == i & omit == m)
  }
}
both <- rbindlist(lapply(names(groups), function(g) {
  tab(groups[[g]], c(main, daily, directions, demoVars), g)
}))
saveTab(both, "contrasts")
prim <- both[group == "All" & variable %in% c("dc", "dmx")]
prim[, p := 2 * pt(-abs(estimate / se), df)]
prim[, p_holm := p.adjust(p, "holm")]
saveTab(prim, "primary")
print(prim)

# Check the two means independently by direct weighting of each person's difference.
stopifnot(all.equal(
  as.numeric(prim$estimate),
  vapply(prim$variable, function(v) weighted.mean(P$variables[[v]], weights(P)), numeric(1)),
  check.attributes = FALSE,
  tolerance = 1e-8
))
vars <- grep("^(cc|pp)_(Total|Shared|Extra|Omitted)_", names(full), value = TRUE)
food <- rbindlist(lapply(c("All", "B", "L", "D", "DM"), function(g) tab(groups[[g]], vars, g)))
food[, c("nutrient", "part", "food") := tstrsplit(variable, "_", fixed = TRUE)]
saveTab(food, "foods")

# Bin the two differences in 10 g intervals for the joint distribution in Figure 1.
z <- as.data.table(P$variables)[, .(dc, dmx, wt)]
z[, i := pmax(-30, pmin(30, floor(dc / 10)))]
z[, j := pmax(-22, pmin(22, floor(dmx / 10)))]
gridtab <- z[, .(n = .N, mass = sum(wt) / sum(z$wt)), by = .(i, j)]
stopifnot(abs(sum(gridtab$mass) - 1) < 1e-8)
saveTab(gridtab, "joint_grid")
