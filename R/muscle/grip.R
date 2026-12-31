# CHARLS 2011–2015. Handgrip strength at follow-up and change over three visits.
# Write aggregate results for Supplementary Fig. 3 and Supplementary Table 13.

source("R/muscle/grip_input.R", local = TRUE)

# Impute missing baseline covariates. Do not impute unobserved grip measurements.
impute <- function(x, tag, seed) {
  u <- x[c("change", "base", "seen", covars)]
  u$measured <- ifelse(x$seen == 1, x$y - median(x$y, na.rm = TRUE), 0)
  u$mealSex <- u$change * u$woman
  u$baseSex <- u$base * u$woman
  u$ageSex <- u$age * u$woman
  if (sum(is.na(u$woman))) {
    stop("Check baseline sex")
  }
  if (!anyNA(u$history)) {
    u$mealHistory <- u$change * u$history
  }
  u$mealAge <- u$change * as.integer(u$age >= 65)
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
pool <- function(fits, model, unit = "kg", stratum = "all", contrast = "change") {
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
        T <- T[m$subgroup == as.integer(stratum), ]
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

# Estimate the adjusted 2015 contrast for participants with paired measurements.
imp <- impute(main, "main", 20261227)
observed <- lapply(imp, paired)
primary <- lapply(observed, reg)
res <- pool(primary, "primary")
print(res)

ap <- paired(main)

cc <- function(x) x[complete.cases(x[covars]), ]
res <- rbind(
  res,
  pool(list(reg(ap, y ~ change)), "crude"),
  pool(list(reg(ap, y ~ change + splines::ns(base, 3))), "baseline_only"),
  pool(list(reg(cc(ap))), "complete_covariates"),
  pool(list(reg(cc(paired(make_cohort(3, "zero"))))), "include_zero_cc"),
  pool(list(reg(cc(paired(make_cohort(3, "cap"))))), "cap_80_cc")
)

run <- function(tag, fun, obs = observed, unit = "kg") pool(lapply(obs, fun), tag, unit)
res <- rbind(
  res,
  run("all_four", function(x) reg(x[x$four1 & x$four3, ])),
  run("effort_standing_healthy", function(x) reg(x[x$strict1 & x$strict3, ])),
  run("activity_subset", function(x) {
    reg(x[complete.cases(x[c("moderate", "vigorous")]), ], update(adj, . ~ . + moderate + vigorous))
  }),
  run("weight_2011", function(x) {
    x <- x[which(x$wt > 0), ]
    reg(x, ww = x$wt)
  })
)

# Changes in the same set of people at each time point.

# Hold the sample fixed when comparing levels and changes across three visits.
triple <- lapply(observed, function(x) x[is.finite(x$g2), ])
z <- triple[[1]]
stopifnot(nrow(z) == sum(flow$all_three[flow$pattern %in% c("3_to_3", "3_to_2")]))
tr <- rbind(
  pool(list(reg(z, g1 ~ change)), "baseline_crude"),
  pool(list(reg(z, g2 ~ change)), "interim_crude"),
  pool(list(reg(z, g3 ~ change)), "final_crude"),
  run(
    "baseline_adjusted_no_grip",
    function(x) {
      reg(
        x,
        g1 ~ change +
          splines::ns(age, 3) * woman +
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
      )
    },
    triple
  ),
  run("interim_given_baseline", function(x) reg(x, update(adj, g2 ~ .)), triple),
  run("final_given_baseline", reg, triple),
  run("change_13_to_15", function(x) reg(x, update(adj, I(g3 - g2) ~ .)), triple),
  run(
    "final_given_interim",
    function(x) {
      x$base <- x$g2
      reg(x)
    },
    triple
  )
)
stopifnot(abs(tr$estimate[6] - tr$estimate[5] - tr$estimate[7]) < 1e-7)
save_tab(tr, "three_waves")
print(tr)

means <- function(x, tag, waves) {
  do.call(
    rbind,
    lapply(waves, function(v) {
      do.call(
        rbind,
        lapply(split(x, x$pattern), function(y) {
          m <- lm(y[[v]] ~ 1)
          se <- sqrt(as.numeric(sandwich::vcovCL(
            m,
            cluster = y$cluster,
            type = "HC1",
            cadjust = TRUE
          )))
          e <- qt(.975, length(unique(y$cluster)) - 1) * se
          a <- mean(y[[v]])
          data.frame(
            sample = tag,
            pattern = y$pattern[1],
            variable = v,
            n = nrow(y),
            estimate = a,
            sd = sd(y[[v]]),
            se = se,
            lower = a - e,
            upper = a + e
          )
        })
      )
    })
  )
}

low <- function(x) {
  x <- x[which(x$age15 >= 50), ]
  x$low <- as.integer(
    x$g3 < ifelse(x$age15 >= 65, ifelse(x$woman == 1, 18, 28), ifelse(x$woman == 1, 20, 34))
  )
  x
}
lv <- low(ap)
save_tab(
  aggregate(cbind(n = rep(1, nrow(lv)), low = lv$low), list(pattern = lv$pattern), sum),
  "low_grip_counts"
)
save_tab(
  rbind(
    means(ap, "paired", c("age", "woman", "g1", "g3")),
    means(z, "triple", c("g1", "g2", "g3")),
    means(lv, "age50plus", "low")
  ),
  "raw_means"
)
res <- rbind(
  res,
  run("low_grip_age50", function(x) reg(low(x), update(adj, I(100 * low) ~ .)), unit = "pp")
)

# Interaction models share covariate slopes except where the model already includes sex interactions.
int_tab <- do.call(
  rbind,
  lapply(c("woman", "older", "history"), function(v) {
    fits <- lapply(observed, function(x) {
      if (v == "history") {
        x <- x[x$hxKnown, ]
      }
      form <- update(adj, as.formula(paste0(".~.+change*", v)))
      f <- reg(x, form)
      f$subgroup <- x[[v]]
      f
    })
    term <- paste0("change:", v)
    cbind(
      modifier = v,
      rbind(
        pool(fits, "level_0", stratum = "0"),
        pool(fits, "level_1", stratum = "1", contrast = c("change", term)),
        pool(fits, "interaction", contrast = term)
      )
    )
  })
)
int_tab$holm <- NA_real_
j <- int_tab$model == "interaction"
int_tab$holm[j] <- p.adjust(int_tab$p[j], "holm")
save_tab(int_tab, "interactions")

# Leave one community out, with spline knots fixed at their full-sample values in the first imputation.
m <- primary[[1]]
X <- model.matrix(m)
loo <- vapply(
  split(seq_len(nrow(X)), m$clust),
  function(k) {
    unname(qr.coef(qr(X[-k, , drop = FALSE]), ap$y[-k])["change"])
  },
  numeric(1)
)
save_tab(
  data.frame(
    n = nrow(X),
    columns = ncol(X),
    rank = m$rank,
    RMSE = sqrt(mean(residuals(m)^2)),
    q99_abs_rstudent = quantile(abs(rstudent(m)), .99),
    max_hat = max(hatvalues(m)),
    first = coef(m)["change"],
    loo_min = min(loo),
    loo_max = max(loo)
  ),
  "diagnostics"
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
      history +
      height +
      stroke +
      arthritis,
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
rev_obs <- lapply(impute(reverse, "reverse", 20261228), paired)
res <- rbind(res, run("two_to_three_vs_two", reg, rev_obs))
save_tab(res, "models")
print(res)
print(int_tab)
cat("Completed grip analysis\n")
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
