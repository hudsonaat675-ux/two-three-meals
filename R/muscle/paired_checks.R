# CHARLS 2011–2015. Post hoc within-community comparisons of physical performance.
# Run after chair.R and chair_time.R. See Supplementary Fig. 3 and Supplementary Table 13.

source("R/muscle/grip_input.R", local = TRUE)
out <- "results/muscle/paired"
dir.create(out, showWarnings = FALSE)
X <- main[complete.cases(main[covars]), ]
Z <- X[is.finite(X$g2 + X$g3), ]

both <- function(x) {
  k <- ave(x$change, x$cluster, FUN = function(v) as.numeric(length(unique(v)) == 2))
  x[k == 1, ]
}

# Within transformation. Fixed effects remove area, rural (if constant) and the intercept.
fit <- function(x, formula, within = FALSE, check = FALSE) {
  f <- model.frame(formula, x, na.action = na.fail)
  M <- model.matrix(formula, f)
  y <- model.response(f)
  n <- nrow(x)
  g <- factor(x$cluster)
  G <- nlevels(g)
  if (within) {
    full <- M
    center <- function(v) v - ave(v, g)
    M <- apply(M, 2, center)
    y <- center(y)
    M <- M[, colSums(M^2) > 1e-14, drop = FALSE]
  }
  r <- qr(M)
  M <- M[, r$pivot[seq_len(r$rank)], drop = FALSE]
  q <- lm.fit(M, y)
  score <- rowsum(M * q$residuals, g)
  # Standard cluster sandwich with correction for residual df.
  v <- crossprod(score %*% solve(crossprod(M))) *
    G /
    (G - 1) *
    (n - 1) /
    (n - ncol(M) - if (within) G else 0)
  e <- unname(q$coefficients["change"])
  se <- sqrt(v["change", "change"])
  if (check) {
    B <- cbind(model.matrix(~ g - 1), full[, colnames(M), drop = FALSE])
    alt <- lm.fit(B, model.response(f))
    stopifnot(
      abs(alt$coefficients["change"] - e) < 1e-7,
      max(abs(alt$residuals - q$residuals)) < 1e-6
    )
  }
  stopifnot(is.finite(e + se))
  b <- se * qt(.975, G - 1)
  data.frame(
    n = n,
    n_change = sum(x$change),
    clusters = G,
    estimate = e,
    se = se,
    lower = e - b,
    upper = e + b,
    p = 2 * pt(-abs(e / se), G - 1)
  )
}

# Compare the 2013 and 2015 contrasts with their corresponding change contrast.
trip <- function(z, tag, fe = FALSE) {
  z$base <- z$g1
  tab <- rbind(
    fit(z, update(adj, g2 ~ .), fe, fe),
    fit(z, update(adj, g3 ~ .), fe),
    fit(z, update(adj, I(g3 - g2) ~ .), fe),
    fit(z, update(adj, g3 ~ . + splines::ns(g2, 3) * woman), fe)
  )
  z$base <- z$g2
  tab <- rbind(tab, fit(z, update(adj, g3 ~ .), fe))
  stopifnot(abs(tab$estimate[2] - tab$estimate[1] - tab$estimate[3]) < 1e-7)
  cbind(
    sample = tag,
    model = c(
      "2013_given_11",
      "2015_given_11",
      "delta_given_11",
      "2015_given_11_13",
      "2015_given_13"
    ),
    tab
  )
}
four <- Z[Z$four1 & Z$four2 & Z$four3, ]
avg <- transform(four, g1 = trial1, g2 = trial2, g3 = trial3)
strict <- Z[Z$strict1 & Z$strict2 & Z$strict3, ]
cc <- both(Z)
A <- rbind(
  trip(Z, "complete"),
  trip(four, "four_valid"),
  trip(avg, "mean_four"),
  trip(strict, "strict"),
  trip(cc, "shared_communities"),
  trip(cc, "community_FE", TRUE)
)
y <- d[d$first == 3 & d$alive & complete.cases(d[c(covars, "g2", "g3")]), ]
y$base <- y$g2
A <- rbind(
  A,
  cbind(
    sample = "no_baseline_grip_requirement",
    model = "2015_given_13",
    fit(y, update(adj, g3 ~ .))
  )
)
save_tab(A, "grip_timing")
print(A)

# Align the original two waves for grip and chair by CHARLS ID.
for (i in c(1, 3)) {
  f <- if (i == 1) "2011/data/biomarkers.dta" else "2015/data/Biomarker.dta"
  m <- read_fields(f, c("ID", "qh002", "qh003", "qh001s4", "qh001s6"))
  if (i == 1) {
    m$ID <- id12(m$ID)
  }
  m <- m[match(w$ID[scope], m$ID), ]
  stopifnot(nrow(m) == nrow(d))
  tm <- as.numeric(m$qh003)
  ok <- m$qh002 %in% 1 & tm >= 3 & tm <= 60 & is.finite(tm)
  fail <- m$qh002 %in% c(5, 993) | (is.na(m$qh002) & (m$qh001s4 %in% 4 | m$qh001s6 %in% 6))
  d[[paste0("t", i)]] <- ifelse(ok, tm, NA_real_)
  d[[paste0("poor", i)]] <- ifelse(fail, 1, ifelse(ok, as.integer(tm >= 12), NA_real_))
  d[[paste0("fail", i)]] <- as.integer(fail)
}
u <- d[d$first == 3 & d$alive, ]
ch <- read.csv("results/muscle/chair/models.csv")
for (k in c("seconds", "primary")) {
  j <- if (k == "seconds") is.finite(u$t1 + u$t3) else is.finite(u$poor1 + u$poor3)
  m <- ch[ch$model == k, ]
  stopifnot(sum(j) == m$n_change + m$n_stable, sum(u$change[j]) == m$n_change)
  if (k == "primary") stopifnot(sum(u$poor3[j]) == m$events_change + m$events_stable)
}
u <- u[complete.cases(u[covars]), ]
chair <- u[is.finite(u$t1 + u$t3), ]
chair$base <- chair$t1
slow <- u[is.finite(u$poor1 + u$poor3), ]
slow$base <- ifelse(slow$fail1 == 1, median(slow$t1, na.rm = TRUE), slow$t1)
gr <- u[is.finite(u$g1 + u$g3), ]
gr$base <- gr$g1
joint <- chair[is.finite(chair$g1 + chair$g3), ]
joint$base <- joint$g1
joint$slower <- joint$t3 / sd(joint$t1)
joint$weaker <- -joint$g3 / sd(joint$g1)
save_tab(data.frame(n = nrow(joint), sd_t1 = sd(joint$t1), sd_g1 = sd(joint$g1)), "units")

# Compare the full sample with communities in which both groups were observed.
cross <- function(data, tag, form) {
  b <- both(data)
  cbind(
    outcome = tag,
    model = c("all", "shared_communities", "community_FE"),
    rbind(fit(data, form), fit(b, form), fit(b, form, TRUE))
  )
}
fc <- t3 ~ change +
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
  height +
  stroke +
  arthritis
fs <- update(adj, slower ~ . + splines::ns(t1, 3))
B <- rbind(
  cross(gr, "grip_kg", update(adj, g3 ~ .)),
  cross(chair, "seconds", fc),
  cross(slow, "chair_pp", update(fc, I(100 * poor3) ~ . + fail1)),
  cross(joint, "chair_SD", fs),
  cross(joint, "grip_SD", update(fs, weaker ~ .)),
  cross(joint, "chair_minus_grip_SD", update(fs, I(slower - weaker) ~ .))
)
stopifnot(max(abs(B$estimate[10:12] - B$estimate[13:15] - B$estimate[16:18])) < 1e-7)
print(B)
save_tab(B, "community")

# Match the chair_time.R change score, then repeat with community fixed effects.
mid <- read_fields("2013/data/Biomarker.dta", c("ID", "qh002", "qh003"))
mid <- mid[match(w$ID[scope], mid$ID), ]
d$t2 <- ifelse(mid$qh002 %in% 1 & mid$qh003 >= 3 & mid$qh003 <= 60, as.numeric(mid$qh003), NA_real_)
zc <- d[d$first == 3 & d$alive & complete.cases(d[c(covars, "t1", "t2", "t3")]), ]
D <- cross(
  zc,
  "delta_chair",
  I(t3 - t2) ~ change +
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
)
td <- subset(
  read.csv("results/muscle/chair/time_models.csv"),
  sample == "cc" & unit == "s" & !extra_history & model == "adj_change_13_15"
)
stopifnot(nrow(td) == 1, abs(D$estimate[1] - td$estimate) < 1e-7, abs(D$se[1] - td$se) < 1e-7)
print(D)
save_tab(D, "chair_timing")

capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
