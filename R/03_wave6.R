# CHARLS 2021–2023. Food-frequency thresholds by usual number of meals.
# Write aggregate results for Fig. 3b and Supplementary Tables 1 and 9.

# Input is a pooled export of the 20261110 release, with labelled values.
# Interview year comes from the sample file. The export has no field identifying
# the annual source file of each health record. Remove all records
# for a repeated identifier, and report their counts before and after selection.
stopifnot(requireNamespace("data.table", quietly = TRUE))
root <- Sys.getenv("CHARLS_W6")
if (!nzchar(root)) {
  stop("Set CHARLS_W6 to the directory containing the data subdirectory.")
}
out <- "results/w6"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(file.path(root, "data")))

save_tab <- function(x, file) {
  stopifnot(!any(c("id", "communityid", "householdid") %in% names(x)))
  utils::write.csv(x, file.path(out, file), row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
key <- c("id", "householdid", "communityid")
width <- c(12L, 10L, 7L)

read_module <- function(name, fields, allow_short = FALSE) {
  # The archive uses comma-separated English labels despite .tsv suffix.
  x <- data.table::fread(
    file.path(root, "data", paste0(name, ".tsv")),
    sep = ",",
    select = c(key, fields, "versionid"),
    colClasses = "character",
    data.table = FALSE,
    showProgress = FALSE
  )
  stopifnot(all(c(key, fields, "versionid") %in% names(x)), all(x$versionid == "20261110"))
  x$versionid <- NULL
  for (k in names(x)) {
    x[[k]] <- trimws(x[[k]])
    x[[k]][!nzchar(x[[k]])] <- NA_character_
  }
  stopifnot(!anyNA(x[key]), all(vapply(x[key], function(v) all(grepl("^[0-9]+$", v)), logical(1))))
  short <- nchar(x$id) == width[1] - 1L
  stopifnot(allow_short || !any(short))
  for (j in seq_along(key)) {
    k <- key[j]
    stopifnot(all(nchar(x[[k]]) == width[j] - short))
    x[[k]][short] <- paste0("0", x[[k]][short])
  }
  stopifnot(all(startsWith(x$id, x$householdid)), all(startsWith(x$householdid, x$communityid)))
  if (allow_short) {
    x$repaired <- short
  }
  x
}
s <- read_module("Sample_Infor", c("iyear", "res_wave", "died", "crosssection"))
foods <- c(
  da128 = "At least two kinds of vegetables or fruit per day",
  da129 = "At least one serving of dairy per day, including the specified protein supplement",
  da130 = "Eggs or bean products at least twice a week",
  da131 = "Meat, fish or poultry every day"
)
h <- read_module(
  "Health_Status_and_Functioning",
  c("xrage", "xrgender", "proxy", "dproxy", "da127", names(foods)),
  TRUE
)
w <- read_module("Weights", c("indv_weight_ad2", "indv_weight_post2"))
stopifnot(
  !anyDuplicated(s$id),
  !anyDuplicated(w$id),
  all(s$iyear == s$res_wave),
  all(s$iyear %in% as.character(2021:2023)),
  all(s$crosssection %in% c("yes", "no")),
  all(s$died %in% c("alive", "died")),
  setequal(s$id[s$crosssection == "yes"], w$id)
)
for (x in list(h, w)) {
  j <- match(x$id, s$id)
  stopifnot(
    !anyNA(j),
    all(x$householdid == s$householdid[j]),
    all(x$communityid == s$communityid[j]),
    all(s$died[j] == "alive")
  )
}
stopifnot(
  all(na.omit(h$da127) %in% c("more than 4", "four", "three", "two", "one", "less than one")),
  all(na.omit(h$proxy) %in% c("yes", "no")),
  all(na.omit(h$dproxy) %in% c("yes", "no")),
  all(na.omit(h$xrgender) %in% c("female", "male"))
)
for (k in names(foods)) {
  stopifnot(all(na.omit(h[[k]]) %in% c("yes", "no")))
}

# Exclude both rows for each repeated identifier before linking to the sample frame.
dup <- duplicated(h$id) | duplicated(h$id, fromLast = TRUE)
ambig <- unique(h$id[dup])
h$present <- TRUE
z <- merge(s, h[!dup, ], by = key, all.x = TRUE, sort = FALSE)
stopifnot(nrow(z) == nrow(s), !anyDuplicated(z$id), sum(z$present %in% TRUE) == sum(!dup))
after_health <- nrow(z)
z <- merge(z, w, by = key, all.x = TRUE, sort = FALSE)
stopifnot(nrow(z) == nrow(s), !anyDuplicated(z$id))
z$ambig <- z$id %in% ambig
z$self <- (is.na(z$dproxy) & !(z$proxy %in% "yes")) | (z$dproxy %in% "no")
z$age <- as.numeric(z$xrage)
z$ageband <- cut(z$age, breaks = c(45, 55, 65, 75, Inf), right = FALSE)
z$cell <- interaction(z$ageband, z$xrgender, z$iyear, drop = TRUE)
z$ad2 <- as.numeric(z$indv_weight_ad2)
z$post2 <- as.numeric(z$indv_weight_post2)
z$unit <- 1
stopifnot(all(na.omit(z$age) %in% 0:125), all(na.omit(z$ad2) > 0), all(na.omit(z$post2) > 0))
qa <- c(
  sample_rows = nrow(s),
  health_rows = nrow(h),
  weight_rows = nrow(w),
  health_short_repaired_rows = sum(h$repaired),
  ambiguous_people = length(ambig),
  health_rows_excluded_as_duplicate = sum(dup),
  health_unique_retained = sum(!dup),
  sample_after_health_join = after_health,
  sample_after_weight_join = nrow(z),
  health_missing_meals = sum(is.na(h$da127)),
  health_proxy_yes = sum(h$dproxy %in% "yes"),
  health_proxy_no = sum(h$dproxy %in% "no"),
  health_proxy_skipped = sum(is.na(h$dproxy)),
  proxy_yes_without_proxy_flag = sum(h$dproxy %in% "yes" & is.na(h$proxy))
)
save_tab(data.frame(metric = names(qa), n = unname(qa)), "linkage.csv")

# Successive counts. Missing module status and conflicting records are separate.
rules <- list(
  sample = rep(TRUE, nrow(z)),
  alive = z$died == "alive",
  crosssection = z$crosssection == "yes",
  unique_health_key = !z$ambig,
  health_present = z$present %in% TRUE,
  age45 = !is.na(z$age) & z$age >= 45,
  age_below110 = z$age < 110,
  sex_known = !is.na(z$xrgender),
  self_report = z$self,
  meals_reported = !is.na(z$da127),
  two_or_three = z$da127 %in% c("two", "three")
)

cohort <- function(skip = character()) Reduce("&", rules[setdiff(names(rules), skip)])

flow <- function(y) {
  take <- if (y == "all") rep(TRUE, nrow(z)) else z$iyear == y
  do.call(
    rbind,
    lapply(names(rules), function(k) {
      before <- sum(take)
      take <<- take & (rules[[k]] %in% TRUE)
      data.frame(year = y, step = k, excluded = before - sum(take), n = sum(take))
    })
  )
}
save_tab(do.call(rbind, lapply(c("all", 2021:2023), flow)), "flow.csv")
d <- z[cohort(), ]
stopifnot(!anyNA(d[c(key, "da127", "age", "cell", "xrgender", "repaired", "ad2")]))
save_tab(
  do.call(
    rbind,
    lapply(c("all", 2021:2023), function(y) {
      a <- if (y == "all") d else d[d$iyear == y, ]
      do.call(
        rbind,
        lapply(c("two", "three"), function(m) {
          b <- a[a$da127 == m, ]
          data.frame(
            year = y,
            meals = m,
            n = nrow(b),
            communities = length(unique(b$communityid)),
            households = length(unique(b$householdid)),
            age_mean = mean(b$age),
            age_sd = sd(b$age),
            female_n = sum(b$xrgender == "female"),
            repaired_n = sum(b$repaired),
            missing_ad2 = sum(is.na(b$ad2)),
            missing_post2 = sum(is.na(b$post2)),
            as.list(setNames(colSums(is.na(b[names(foods)])), paste0(names(foods), "_missing")))
          )
        })
      )
    })
  ),
  "sample.csv"
)

# For each set of standardization cells, calculate group-specific probabilities,
# then standardize both groups to the same in-sample mixture. All replications
# re-estimate that mixture. Row 1 = full estimate. Other rows omit one community.
standardize <- function(x, y, wt, cells) {
  g <- as.integer(factor(x$communityid))
  G <- max(g)
  stopifnot(G > 2L, all(wt > 0), all(is.finite(wt)), !anyNA(y))
  if (cells == "within") {
    # Retain this common-community domain when forming the jackknife.
    ctab <- table(g, x$da127)
    stopifnot(all(ctab > 0))
    den <- as.numeric(rowSums(ctab))
    a <- rowsum(cbind(two = y * (x$da127 == "two"), three = y * (x$da127 == "three")), g)
    p <- a / as.matrix(ctab[, c("two", "three")])
    num <- p * den
    full <- colSums(num)
    vals <- rbind(full / sum(den), (matrix(full, G, 2, byrow = TRUE) - num) / (sum(den) - den))
    cell_n <- min(ctab)
    cell_groups <- NA_integer_
  } else {
    cell <- if (cells == "crude") rep(1L, nrow(x)) else as.integer(droplevels(x$cell))
    J <- max(cell)
    if (cells == "std") {
      stopifnot(J == 24L)
    }
    count <- table(cell, x$da127)
    cell_n <- min(count)
    cell_groups <- min(tapply(g, list(cell, x$da127), function(v) length(unique(v))))
    stopifnot(cell_n > 0, cell_groups >= 2L)
    tab <- function(v) {
      b <- matrix(0, G, J)
      index <- g + G * (cell - 1L)
      m <- rowsum(cbind(v), index, reorder = FALSE)
      b[as.integer(rownames(m))] <- m[, 1]
      tot <- colSums(b)
      rbind(tot, matrix(tot, G, J, byrow = TRUE) - b)
    }
    n2 <- tab(wt * (x$da127 == "two"))
    n3 <- tab(wt * (x$da127 == "three"))
    stopifnot(all(n2 > 0), all(n3 > 0))
    mix <- (n2 + n3) / rowSums(n2 + n3)
    vals <- cbind(
      rowSums(mix * tab(wt * y * (x$da127 == "two")) / n2),
      rowSums(mix * tab(wt * y * (x$da127 == "three")) / n3)
    )
  }
  stopifnot(all(vals >= -1e-9 & vals <= 1 + 1e-9), nrow(vals) == G + 1)
  est <- cbind(vals, vals[, 1] - vals[, 2]) * 100
  full <- est[1, ]
  replicates <- est[-1, ]
  se <- apply(replicates, 2, stats::sd) * (G - 1) / sqrt(G)
  half <- stats::qt(.975, G - 1) * se
  # Ratio difference is computed before taking its SE to retain covariance.
  data.frame(
    n_communities = G,
    min_cell_n = cell_n,
    min_cell_communities = cell_groups,
    two_pct = full[1],
    two_low = full[1] - half[1],
    two_high = full[1] + half[1],
    three_pct = full[2],
    three_low = full[2] - half[2],
    three_high = full[2] + half[2],
    diff_pp = full[3],
    ci_low = full[3] - half[3],
    ci_high = full[3] + half[3],
    se_pp = se[3],
    max_delete_change_pp = max(abs(replicates[, 3] - full[3])),
    p = 2 * stats::pt(-abs(full[3] / se[3]), G - 1),
    row.names = NULL
  )
}

compare <- function(sample, label, cells = "std", weight = "unit") {
  do.call(
    rbind,
    lapply(names(foods), function(item) {
      x <- sample[!is.na(sample[[item]]) & is.finite(sample[[weight]]) & sample[[weight]] > 0, ]
      if (cells == "within") {
        ct <- table(x$communityid, x$da127)
        x <- x[x$communityid %in% rownames(ct)[apply(ct > 0, 1, all)], ]
      }
      y <- as.numeric(x[[item]] == "yes")
      two <- x$da127 == "two"
      wt <- x[[weight]]
      m <- standardize(x, y, wt, cells)
      if (cells == "crude") {
        stopifnot(abs(m$diff_pp - 100 * (mean(y[two]) - mean(y[!two]))) < 1e-8)
      }
      data.frame(
        analysis = label,
        item = item,
        food = unname(foods[item]),
        n_two = sum(two),
        yes_two = sum(y[two]),
        n_three = sum(!two),
        yes_three = sum(y[!two]),
        m,
        weight = weight,
        weight_n_eff = sum(wt)^2 / sum(wt^2),
        max_weight_share = max(wt) / sum(wt)
      )
    })
  )
}

# Standardize by age, sex and interview year. Adjust the four tests together.
main <- compare(d, "standardized")
main$p_holm <- stats::p.adjust(main$p, method = "holm")

# Independent replication using individual records and a distinct implementation
# of direct standardization. Recalculate every delete-one-community contrast.
check_jk <- function(x, item) {
  x <- x[!is.na(x[[item]]), ]
  y <- as.numeric(x[[item]] == "yes")
  cell <- as.integer(droplevels(x$cell))
  J <- max(cell)
  group <- cell + J * as.integer(x$da127 == "three")
  contrast <- function(include) {
    n <- tabulate(group[include], nbins = 2 * J)
    yes <- tabulate(group[include & y == 1], nbins = 2 * J)
    p <- matrix(yes / n, ncol = 2L)
    100 * sum((p[, 1] - p[, 2]) * tabulate(cell[include], nbins = J)) / sum(include)
  }
  b <- contrast(rep(TRUE, nrow(x)))
  jk <- vapply(unique(x$communityid), function(g) contrast(x$communityid != g), numeric(1))
  se <- sqrt((length(jk) - 1) / length(jk) * sum((jk - mean(jk))^2))
  expected <- main[main$item == item, ]
  data.frame(
    item = item,
    replicates = length(jk),
    abs_diff_pp = abs(b - expected$diff_pp),
    abs_diff_se = abs(se - expected$se_pp)
  )
}
qc <- do.call(rbind, lapply(names(foods), function(k) check_jk(d, k)))
stopifnot(max(qc$abs_diff_pp) < 1e-8, max(qc$abs_diff_se) < 1e-8)
save_tab(qc, "verification.csv")
save_tab(main, "standardized.csv")
save_tab(
  rbind(
    compare(d, "crude", "crude"),
    do.call(
      rbind,
      lapply(2021:2023, function(y) {
        compare(d[d$iyear == y, ], paste0("crude_", y), "crude")
      })
    )
  ),
  "crude.csv"
)

# Repeat the comparison with alternative eligibility rules and weights.
sens <- rbind(
  compare(z[cohort("self_report"), ], "include_proxy"),
  compare(z[cohort("age_below110"), ], "include_extreme_age"),
  compare(d, "nonresponse_weights", weight = "ad2"),
  compare(d, "poststrat_weights", weight = "post2"),
  compare(d, "common_communities", "within"),
  compare(d[!d$repaired, ], "original_width")
)
save_tab(sens, "sensitivity.csv")
writeLines(
  c(
    "Rscript --vanilla R/03_wave6.R",
    paste("Run:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste("Release:", "20261110"),
    capture.output(sessionInfo())
  ),
  file.path(out, "session.txt")
)
print(main[c(
  "item",
  "n_two",
  "n_three",
  "two_pct",
  "three_pct",
  "diff_pp",
  "ci_low",
  "ci_high",
  "p_holm"
)])
