# Step 1f. Put the survey estimates in manuscript order and units.
# Only the displayed values are rounded. The original CSVs retain full precision.
out <- "results/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

intervals <- function(data, fields, digits, scale = 1) {
  i <- match(fields, data$variable)
  stopifnot(!anyNA(i), !anyDuplicated(data$variable), length(fields) == length(digits))
  x <- data[i, c("estimate", "lower", "upper")] * scale
  stopifnot(all(is.finite(as.matrix(x))), all(x$lower <= x$estimate & x$estimate <= x$upper))
  format_one <- function(x, places) {
    formatC(x, format = "f", digits = places, big.mark = ",")
  }
  display <- lapply(x, function(v) mapply(format_one, v, digits, USE.NAMES = FALSE))
  with(display, paste0(estimate, " (", lower, " to ", upper, ")"))
}

# Table 1. The energy and carbohydrate fields were scaled for regression.
# Restore their original units for both the mean and its confidence limits.
stats <- read.csv("results/us/characteristics.csv")
fields <- c("age", "older", "woman", "diabetes", "a1c", "avgk", "avgc", "max20")
table1 <- data.frame(Characteristic = c(
  "Age (years)", "Aged 65 years or older (%)", "Women (%)", "Reported diabetes (%)",
  "HbA1c (%)", "Energy (kcal per day)", "Carbohydrate (g per day)",
  "Largest carbohydrate intake at one time (g)"
))
groups <- c(Paired = "Two on one day, three on the other", Two = "Two on both days",
            Three = "Three on both days")
for (g in names(groups)) {
  part <- stats[stats$group == g, ]
  n <- part$n[part$variable == "age"]
  stopifnot(length(n) == 1L)
  label <- sprintf("%s (n = %s)", groups[[g]], format(n, big.mark = ","))
  table1[[label]] <- intervals(
    part, fields, digits = c(1, 1, 1, 1, 2, 0, 1, 1), scale = c(1, 1, 1, 1, 1, 1000, 100, 20)
  )
}
write.csv(table1, file.path(out, "Table1.csv"), row.names = FALSE)

# Table 2. Use the intervals for the within-person differences directly.
# Subtracting rounded group means or interval endpoints loses the paired covariance.
paired <- subset(read.csv("results/us/contrasts.csv"), group == "All")
measures <- c("c", "mx", "p", "fib", "sug", "k", "events")
digits <- c(1, 1, 1, 1, 1, 0, 2)
table2 <- data.frame(
  "Daily intake" = c(
    "Carbohydrate (g)", "Largest carbohydrate intake at one time (g)", "Protein (g)",
    "Fibre (g)", "Total sugars (g)", "Energy (kcal)", "Eating times (number)"
  ),
  "Two-meal day" = intervals(paired, paste0(measures, "_two"), digits),
  "Three-meal day" = intervals(paired, paste0(measures, "_three"), digits),
  "Difference" = intervals(paired, paste0("d", measures), digits),
  check.names = FALSE
)
write.csv(table2, file.path(out, "Table2.csv"), row.names = FALSE)

# Nutrient balance for Figure 2a. The original contrasts use negative grams
# for the absent meal. Here both the absent amount and the deficit are positive.
sources <- subset(read.csv("results/us/offset_by_source.csv"), group == "all")
offset <- subset(read.csv("results/us/offset.csv"), group == "All")

nutrient_balance <- function(nutrient, prefix, daily, suffix, ratio_key) {
  select <- function(x, keys) {
    i <- match(keys, x$variable)
    stopifnot(!anyNA(i), !anyDuplicated(x$variable))
    x[i, c("estimate", "lower", "upper")]
  }
  amounts <- select(paired, c(paste0(prefix, c("Shared", "Extra")), daily))
  absent <- -select(paired, paste0(prefix, "Omitted"))$estimate
  shares <- select(sources, paste0(c("retained_", "outside_"), suffix))
  total <- offset[offset$ratio == ratio_key, ]
  stopifnot(nrow(total) == 1L, absent > 0)

  # Both transformations reverse the confidence limits.
  amounts[3, ] <- -amounts[3, c("estimate", "upper", "lower")]
  shares[3, ] <- 100 - total[1, c("estimate", "upper", "lower")]
  stopifnot(all(abs(100 * amounts$estimate / absent - shares$estimate) < 1e-6))
  data.frame(
    nutrient = nutrient, component = c("retained", "outside", "unreplaced"),
    absent_g = absent,
    grams = amounts$estimate, g_lower = amounts$lower, g_upper = amounts$upper,
    percent = shares$estimate, percent_lower = shares$lower, percent_upper = shares$upper
  )
}
balance <- rbind(
  nutrient_balance("Carbohydrate", "cc", "dc", "carb", "carb"),
  nutrient_balance("Protein", "pp", "dp", "prot", "protein")
)
write.csv(balance, "results/us/nutrient_balance.csv", row.names = FALSE)
