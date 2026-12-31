# Step 1d. Exploratory breakdown of the offset by source and recall order.
# The absent meal enters the daily difference with a negative sign.
# All percentages are ratios of group means, with joint design-based covariance.
saveTab(tab(P, "sweet_net", "All"), "sweet_foods_whole_day")

contrast <- function(des, label) {
  m <- survey::svymean(~ ccOmitted + ccExtra + ccShared + ppOmitted + ppExtra + ppShared, des)
  v <- survey::svycontrast(
    m,
    list(
      retained_gap = quote(100 * (-ccShared / ccOmitted + ppShared / ppOmitted)),
      outside_gap = quote(100 * (-ccExtra / ccOmitted + ppExtra / ppOmitted)),
      total_gap = quote(
        100 * (-(ccShared + ccExtra) / ccOmitted + (ppShared + ppExtra) / ppOmitted)
      ),
      outside_carb = quote(-100 * ccExtra / ccOmitted),
      outside_prot = quote(-100 * ppExtra / ppOmitted),
      retained_carb = quote(-100 * ccShared / ccOmitted),
      retained_prot = quote(-100 * ppShared / ppOmitted)
    )
  )
  q <- coef(v)
  se <- sqrt(diag(vcov(v)))
  df <- survey::degf(des)
  w <- weights(des)
  stopifnot(abs(q[1] + q[2] - q[3]) < 1e-6)
  data.table(
    group = label,
    n = length(w),
    df = df,
    kish = sum(w)^2 / sum(w^2),
    variable = names(q),
    estimate = as.numeric(q),
    se = as.numeric(se),
    lower = unname(q - qt(.975, df) * se),
    upper = unname(q + qt(.975, df) * se)
  )
}
parts <- rbind(
  contrast(P, "all"),
  contrast(subset(P, !extended1 & !extended2), "pairs_without_code9"),
  contrast(subset(P, first), "two_meals_recalled_first"),
  contrast(subset(P, !first), "two_meals_recalled_second")
)
original_gap <- fread("results/us/offset.csv")[group == "All" & ratio == "gap"]
stopifnot(
  abs(original_gap$estimate - parts[variable == "total_gap" & group == "all", estimate]) < 1e-6,
  abs(original_gap$se - parts[variable == "total_gap" & group == "all", se]) < 1e-6
)
parts[, unit := ifelse(grepl("gap", variable), "percentage points", "percent")]
saveTab(parts, "offset_by_source")

# Second-stage audit triggered by the order-specific estimates. All comparisons are exploratory.
# Use one survey vector for both conditional groups, preserving covariance across them.
vp <- P
for (v0 in c(
  "restored",
  "prestored",
  "ccOmitted",
  "ppOmitted",
  "ccExtra",
  "ppExtra",
  "ccShared",
  "ppShared"
)) {
  for (i in 1:2) {
    vp$variables[[paste0(v0, i)]] <- vp$variables[[v0]] * as.numeric(vp$variables$first == (i == 1))
  }
}
vp$variables$w1 <- as.numeric(vp$variables$first)
vars <- c(
  "w1",
  as.vector(outer(
    c(
      "restored",
      "prestored",
      "ccOmitted",
      "ppOmitted",
      "ccExtra",
      "ppExtra",
      "ccShared",
      "ppShared"
    ),
    1:2,
    paste0
  ))
)
moments <- survey::svymean(reformulate(vars), vp)

# Delta-method gradients use the full joint survey covariance of all totals.
L <- list(
  order_contrast_total = quote(
    100 *
      (-restored1 /
        ccOmitted1 +
        prestored1 / ppOmitted1 +
        restored2 / ccOmitted2 -
        prestored2 / ppOmitted2)
  ),
  order_contrast_outside = quote(
    100 *
      (-ccExtra1 /
        ccOmitted1 +
        ppExtra1 / ppOmitted1 +
        ccExtra2 / ccOmitted2 -
        ppExtra2 / ppOmitted2)
  ),
  order_contrast_retained = quote(
    100 *
      (-ccShared1 /
        ccOmitted1 +
        ppShared1 / ppOmitted1 +
        ccShared2 / ccOmitted2 -
        ppShared2 / ppOmitted2)
  ),
  equal_order_ratio_of_means = quote(
    100 *
      (-(restored1 * (1 - w1) + restored2 * w1) /
        (ccOmitted1 * (1 - w1) + ccOmitted2 * w1) +
        (prestored1 * (1 - w1) + prestored2 * w1) / (ppOmitted1 * (1 - w1) + ppOmitted2 * w1))
  )
)
ord <- survey::svycontrast(moments, L)
df <- survey::degf(P)
ordtab <- data.table(
  contrast = names(coef(ord)),
  estimate = unname(as.numeric(coef(ord))),
  se = unname(as.numeric(survey::SE(ord)))
)
ordtab[,
  c("lower", "upper", "p_nominal") := list(
    estimate - qt(.975, df) * se,
    estimate + qt(.975, df) * se,
    2 * pt(-abs(estimate / se), df)
  )
]
ordtab[1:3, p_holm_3 := p.adjust(p_nominal, "holm")]
ordtab[4, p_nominal := NA_real_]
q <- parts[
  group %in% c("two_meals_recalled_first", "two_meals_recalled_second") & variable == "total_gap",
  estimate
]
stopifnot(
  abs(ordtab$estimate[1] - q[1] + q[2]) < 1e-6,
  abs(ordtab$estimate[1] - sum(ordtab$estimate[2:3])) < 1e-6
)
print(ordtab)
saveTab(ordtab, "order_check")
