# Step 1e. Mean daily intake with two versus three main meals on both recalls. Between people.
# Added after the first estimates. Reuse the stable domain from 1b and covariates from 1c.
# Writes results/us/stable_intake.csv for Supplementary Table 8.
intake <- c(
  k = "Energy",
  p = "Protein",
  fib = "Fibre",
  c = "Carbohydrate",
  grC = "Grain foods",
  bevC = "Sweetened drinks",
  dessC = "Sweets",
  sweet = "Sweetened drinks and sweets"
)

# Smoking, leisure activity, body mass index and disease history for the further model.
# Refusals and unknown answers are missing.
cv <- paste0("mcq160", c("b", "c", "d", "e", "f"))
health <- rbindlist(lapply(years, function(y) {
  parts <- list(
    anthropometry(y),
    codes(y, "SMQ", c("smq020", "smq040")),
    codes(y, "PAQ", c("paq650", "paq665")),
    codes(y, "MCQ", c(cv, "mcq220"))
  )
  for (z in parts) {
    checkkey(z, y)
  }
  Reduce(function(a, b) merge(a, b, by = key, all = TRUE, sort = FALSE), parts)
}))
health[,
  tob := factor(fcase(
    smq020 == 2, "never",
    smq020 == 1 & smq040 == 3, "former",
    smq020 == 1 & smq040 %in% 1:2, "current"
  ))
]
health[,
  active := fcase(
    paq650 == 1 | paq665 == 1, 1, paq650 == 2 & paq665 == 2, 0,
    default = NA_real_
  )
]
health[, bmi := weight / (height / 100)^2]
yes <- rowSums(health[, ..cv] == 1, na.rm = TRUE)
no <- rowSums(health[, ..cv] == 2, na.rm = TRUE)
health[,
  cvd := fcase(
    yes > 0, 1, no == length(cv), 0,
    default = NA_real_
  )
]
health[,
  cancer := fcase(
    mcq220 == 1, 1, mcq220 == 2, 0,
    default = NA_real_
  )
]
lifestyle <- c("tob", "active", "bmi", "cvd", "cancer")
H <- S
row <- match(
  paste(H$variables$Year, H$variables$seqn),
  paste(health$Year, health$seqn)
)
H$variables <- cbind(H$variables, as.data.frame(health)[row, lifestyle])
for (i in 1:2) {
  H$variables[[paste0("sweet", i)]] <- H$variables[[paste0("bevC", i)]] +
    H$variables[[paste0("dessC", i)]]
}
for (v in names(intake)) {
  H$variables[[paste0("mean_", v)]] <- (H$variables[[paste0(v, 1)]] +
    H$variables[[paste0(v, 2)]]) / 2
}

stable_fit <- function(v, adjust, lab) {
  f <- reformulate(c("two", adjust), response = paste0("mean_", v))
  z <- H[complete.cases(H$variables[all.vars(f)]), ]
  z$variables <- droplevels(z$variables)
  fit <- survey::svyglm(f, design = z)
  stopifnot(fit$converged, all(is.finite(coef(fit))))
  means <- vapply(
    1:0,
    function(g) unname(coef(survey::svymean(f[-3], subset(z, two == g)))),
    numeric(1)
  )
  cbind(
    term(fit, "two", lab)[, .(model, n, estimate, se, df, lower, upper, p)],
    n_two = sum(z$variables$two == 1),
    mean_two = means[1],
    mean_three = means[2],
    intake = intake[[v]]
  )
}
stable_intake <- rbindlist(lapply(c("main", "further"), function(m) {
  adjust <- if (m == "main") plus else c(plus, lifestyle)
  rbindlist(lapply(names(intake), stable_fit, adjust = adjust, lab = m))
}))
stable_intake[model == "main", p_holm := p.adjust(p, "holm")]
print(stable_intake)
saveTab(stable_intake, "stable_intake")
