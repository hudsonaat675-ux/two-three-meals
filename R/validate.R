# Cross-check the written summaries independently of the model sessions.
# All sample sizes below come from the current run.
read_result <- function(id) read.csv(paste0("results/", id, ".csv"))
flow <- read_result("us/flow")
d <- subset(read_result("us/contrasts"), group == "All")
b <- setNames(d$estimate, d$variable)
s <- subset(read_result("us/offset_by_source"), group == "all")
offsets <- setNames(s$estimate, s$variable)
primary <- read_result("us/primary")
design <- read_result("us/design")
sizes <- setNames(design$n, design$group)
grid <- read_result("us/joint_grid")
stopifnot(
  nrow(flow) == 6L, !anyDuplicated(flow$Year),
  sizes["full"] == sum(flow$positive),
  sizes["eligible"] == sum(flow$eligible),
  sizes["stable"] == sum(flow$stable2 + flow$stable3),
  sizes["All"] == sum(flow$paired),
  sum(grid$n) == sum(flow$paired), abs(sum(grid$mass) - 1) < 1e-8,
  !anyDuplicated(d$variable), !anyDuplicated(s$variable),
  setequal(primary$variable, c("dc", "dmx")),
  all(abs(primary$estimate - b[primary$variable]) < 1e-8)
)

stopifnot(
  nrow(primary) == 2L,
  all(primary$n == sum(flow$paired)),
  all(primary$se > 0),
  all(primary$lower <= primary$estimate & primary$estimate <= primary$upper),
  all(abs(primary$p_holm - p.adjust(primary$p, "holm")) < 1e-9),
  abs(b["dc"] - b["ccShared"] - b["ccOmitted"] - b["ccExtra"]) < 1e-6,
  abs(b["dp"] - b["ppShared"] - b["ppOmitted"] - b["ppExtra"]) < 1e-6,
  abs(offsets["total_gap"] - offsets["retained_gap"] - offsets["outside_gap"]) < 1e-6,
  abs(offsets["outside_gap"] - offsets["outside_carb"] + offsets["outside_prot"]) < 1e-6
)

# Compare the food contributions with totals calculated before food grouping.
food <- subset(read_result("us/foods"), group == "All")
for (nutrient in c("cc", "pp")) {
  for (part in c("Omitted", "Shared", "Extra", "Total")) {
    rows <- food[food$nutrient == nutrient & food$part == part, ]
    target <- if (part == "Total") {
      if (nutrient == "cc") "dc" else "dp"
    } else {
      paste0(nutrient, part)
    }
    stopifnot(nrow(rows) > 0L, !anyDuplicated(rows$food),
              abs(sum(rows$estimate) - b[target]) < 1e-6)
  }
}

# The intake and HbA1c analyses use different subsets of the stable groups.
labs <- read_result("us/lab_flow")
hb <- subset(read_result("us/hba1c"), model == "adjusted")
stopifnot(nrow(hb) == 1L, hb$n == sum(labs$n_adjusted[labs$group %in% c("Two", "Three")]))
stable <- read_result("us/stable_intake")
main <- subset(stable, model == "main")
stopifnot(
  nrow(stable) == 16L,
  nrow(main) == 8L, !anyDuplicated(main$intake),
  setequal(main$intake, stable$intake[stable$model == "further"]),
  all(main$n_two <= sum(flow$stable2)), all(main$n - main$n_two <= sum(flow$stable3)),
  length(unique(main$n)) == 1L,
  all(stable$lower <= stable$estimate & stable$estimate <= stable$upper),
  all(abs(main$p_holm - p.adjust(main$p, "holm")) < 1e-9)
)

# Match the CHARLS follow-up model to the two relevant branches of the flow.
patterns <- read_result("cn/flow_patterns")
cn <- subset(read_result("cn/models"), model == "primary")
paired_counts <- setNames(patterns$Hb_paired, patterns$pattern)
stopifnot(nrow(cn) == 1L, cn$n_change == paired_counts["3_to_2"],
          cn$n_stable == paired_counts["3_to_3"])
for (id in c(
  "us/hba1c",
  "cn/models",
  "muscle/us/models",
  "muscle/dxa/models",
  "muscle/grip/models",
  "muscle/chair/models"
)) {
  model <- read_result(id)
  stopifnot(
    nrow(model) > 0,
    all(c("estimate", "lower", "upper") %in% names(model)),
    all(model$lower <= model$estimate & model$estimate <= model$upper)
  )
}
w <- read_result("w6/standardized")
wave <- subset(read_result("w6/flow"), step == "two_or_three")
stopifnot(
  nrow(w) == 4L, setequal(w$item, paste0("da", 128:131)),
  sum(wave$year == "all") == 1L,
  sum(wave$n[wave$year != "all"]) == wave$n[wave$year == "all"],
  all(w$n_two + w$n_three <= wave$n[wave$year == "all"]),
  all(abs(w$two_pct - w$three_pct - w$diff_pp) < 1e-8),
  all(w$ci_low <= w$diff_pp & w$diff_pp <= w$ci_high),
  all(abs(w$p_holm - p.adjust(w$p, "holm")) < 1e-9)
)

# Verify both main tables and the signed and unsigned components of the offset.
stopifnot(identical(dim(read_result("tables/Table1")), c(8L, 4L)),
          identical(dim(read_result("tables/Table2")), c(7L, 4L)))
balance <- read_result("us/nutrient_balance")
stopifnot(
  nrow(balance) == 6L,
  all(abs(tapply(balance$percent, balance$nutrient, sum) - 100) < 1e-6),
  all(balance$percent_lower <= balance$percent & balance$percent <= balance$percent_upper),
  all(balance$g_lower <= balance$grams & balance$grams <= balance$g_upper)
)
message("Consistency checks passed.")
