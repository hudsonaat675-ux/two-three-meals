# 2026-12-27 | Meal study 1.0 | NHANES 2007-18 + USDA public crosswalks -> results/us
# Step 1a. Read each cycle, reconstruct both days and check the nutrient totals.
# Run with Rscript --vanilla run_all.R nhanes. Only summaries leave this session.
library(data.table)
stopifnot(requireNamespace("survey", quietly = TRUE))
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
set.seed(20261227)
outdir <- "results/us"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

saveTab <- function(x, name) fwrite(x, file.path(outdir, paste0(name, ".csv")), na = "")
source("R/nhanes_input.R")
years <- sprintf("%d-%d", seq(2007, 2017, 2), seq(2008, 2018, 2))

# Mutually exclusive WWEIA categories. Mixed dishes retain their original food codes.
classify <- function(code) {
  fcase(
    code < 2000, "Dairy",
    code < 3000, "Protein",
    code < 4000, "Mixed",
    code < 5000, "Grains",
    code < 5400, "Savoury",
    code < 6000, "Sweets",
    code < 6400, "Fruit",
    code < 7000, "Veg",
    code %in% c(7202, 7204, 7206), "SweetDrinks",
    code < 8000, "Drinks",
    default = "Other"
  )
}

max15 <- function(tm, cc) {
  if (anyNA(tm) || anyNA(cc)) {
    return(NA_real_)
  }
  start <- -Inf
  total <- peak <- 0
  for (i in seq_along(tm)) {
    if (tm[i] - start > 900) {
      start <- tm[i]
      total <- 0
    }
    total <- total + cc[i]
    peak <- max(peak, total)
  }
  peak
}

# As in USDA ERS TB-1954, brunch goes to lunch. Check separately without brunch.
# A type is present if the named occasion contributes energy. Also count with a 50-kcal cutoff.
read_day <- function(y, day, foodmap) {
  f <- food_records(y, day)
  f$catid <- foodmap$category_number[match(f$food.code, foodmap$food_code)]
  f$mapped <- !is.na(f$catid)
  f <- data.table::as.data.table(f)
  rec <- f[,
    .(
      B = sum(kcal[occ %in% c(1, 10)]),
      L = sum(kcal[occ %in% c(2, 5, 11, 12)]),
      D = sum(kcal[occ %in% c(3, 4, 14)]),
      brunch = any(occ %in% 5),
      comida = any(occ %in% 12),
      extended = any(occ %in% 9),
      unknown = any(!(occ %in% 1:19)),
      items = .N,
      unmapped = sum(!mapped),
      chrono = all(is.finite(clock) & clock >= 0 & clock < 86400 & clock %% 60 == 0),
      nutrients = all(
        is.finite(carb) &
          carb >= 0 &
          is.finite(fiber) &
          fiber >= 0 &
          is.finite(sugars) &
          sugars >= 0
      ),
      valid = all(status == 1 & is.finite(kcal) & is.finite(prot) & kcal >= 0 & prot >= 0)
    ),
    by = .(Year, seqn)
  ]
  f[,
    meal := fcase(
      occ %in% c(1, 10), "B", occ %in% c(2, 5, 11, 12), "L", occ %in% c(3, 4, 14), "D",
      default = "X"
    )
  ]
  f[, bev := (catid < 1600 | (catid >= 7000 & catid < 8000))]
  f[, food := classify(catid)]
  totals <- f[,
    .(
      k = sum(kcal),
      p = sum(prot),
      c = sum(carb),
      fib = sum(fiber),
      sug = sum(sugars),
      grC = sum(carb[food == "Grains"]),
      bevC = sum(carb[food == "SweetDrinks"]),
      dessC = sum(carb[food == "Sweets"])
    ),
    by = seqn
  ]
  bytime <- f[,
    .(carb = sum(carb), clean = sum(carb[!occ %in% 9]), kcal = sum(kcal)),
    by = .(seqn, clock)
  ]
  setorder(bytime, seqn, clock)
  sessions <- bytime[,
    .(
      mx = max(carb),
      mxclean = max(clean),
      mx15 = max15(clock[kcal > 0], carb[kcal > 0]),
      events = sum(kcal > 0)
    ),
    by = seqn
  ]
  bymeal <- f[,
    .(bevonly = any(meal != "X") & sum(kcal) > 0 & all(bev | kcal == 0)),
    by = .(seqn, meal)
  ]
  singles <- bymeal[, .(liquid = any(bevonly)), by = seqn]
  r <- Reduce(
    function(x, z) merge(x, z, by = "seqn", all.x = TRUE, sort = FALSE),
    list(rec, totals, sessions, singles)
  )
  r <- as.data.frame(r)
  checkkey(r, y)
  t <- daily_totals(y, day)
  d <- merge(
    t[c(key, "wtdr2d", "ok", "wk", "kcal", "carb", "protein")],
    r,
    by = key,
    all.x = TRUE,
    sort = FALSE
  )
  stopifnot(nrow(d) == nrow(t))
  d$ok <- d$ok & d$valid %in% TRUE
  d$n <- (d$B > 0) + (d$L > 0) + (d$D > 0)
  d$n50 <- (d$B >= 50) + (d$L >= 50) + (d$D >= 50)
  audit <- data.frame(
    Year = y,
    day,
    items = nrow(f),
    item_people = nrow(rec),
    tot = nrow(t),
    joined = nrow(d),
    valid = sum(d$ok),
    unclassified = sum(!f$mapped),
    max_line_count = max(d$items, na.rm = TRUE)
  )
  names(d)[-(1:2)] <- paste0(names(d)[-(1:2)], day)
  list(d = d, audit = audit, lines = f[, .(seqn, meal, food, carb, prot, clock)])
}

# Signed contributions are calculated with zeros for foods not eaten.
decompose <- function(ff, d) {
  ff[, day := as.integer(day)]
  ff <- merge(ff, d[, .(seqn, first, omit)], by = "seqn", all.x = TRUE, sort = FALSE)
  ff[, sign2 := ifelse((day == 1) == first, 1, -1)]
  ff[,
    slot := fcase(
      meal == "X", "Extra", meal == omit, "Omitted",
      default = "Shared"
    )
  ]
  ff[, cc := sign2 * carb]
  ff[, pp := sign2 * prot]
  food <- dcast(ff, seqn ~ slot + food, fun.aggregate = sum, fill = 0, value.var = c("cc", "pp"))
  byname <- dcast(ff, seqn ~ meal, fun.aggregate = sum, fill = 0, value.var = c("cc", "pp"))
  matched <- ff[slot == "Shared", .(c = sum(carb)), by = .(seqn, day, sign2, meal)][,
    .(largest = sign2[1] * max(c)),
    by = .(seqn, day)
  ][, .(dmatched = sum(largest)), by = seqn]
  commonclock <- ff[slot == "Shared", .(carb = sum(carb)), by = .(seqn, day, sign2, clock)][,
    .(big = sign2[1] * max(carb)),
    by = .(seqn, day)
  ][, .(dsharedmax = sum(big)), by = seqn]
  out <- Reduce(
    function(a, b) merge(a, b, by = "seqn", sort = FALSE),
    list(food, byname, matched, commonclock)
  )
  stopifnot(nrow(out) == nrow(d), !anyNA(out))
  for (vv in c("cc", "pp")) {
    for (slot in c("Shared", "Extra", "Omitted")) {
      use <- grep(paste0("^", vv, "_", slot, "_"), names(out), value = TRUE)
      out[, (paste0(vv, slot)) := rowSums(.SD), .SDcols = use]
    }
    for (gr in unique(ff$food)) {
      use <- grep(paste0("^", vv, "_.*_", gr, "$"), names(out), value = TRUE)
      out[, (paste0(vv, "_Total_", gr)) := rowSums(.SD), .SDcols = use]
    }
  }
  # Combined sweet food and drink contribution across the entire day.
  out[, sweet_net := cc_Total_Sweets + cc_Total_SweetDrinks]
  out
}

# Read and link one cycle before pooling. Keep the full positive-weight design.
one <- function(y) {
  message("Reading ", y)
  yr <- paste0(substr(y, 3, 4), substr(y, 8, 9))
  book <- readxl::read_excel(file.path(
    Sys.getenv("WWEIA_DIR"),
    paste0("WWEIA", yr, "_foodcat_FNDDS.xlsx")
  ))
  stopifnot(!anyDuplicated(book$food_code), !anyNA(book$category_number))
  demo <- demographics(y)
  checkkey(demo, y)
  d <- demo
  days <- lapply(1:2, function(i) read_day(y, i, book))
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
  add(days[[1]]$d, "day1")
  add(days[[2]]$d, "day2")
  a <- codes(y, "GHB", "lbxgh")
  a$a1c <- a$lbxgh
  q <- codes(y, "DIQ", "diq010")
  add(a[c(key, "a1c")], "GHB")
  add(q[c(key, "diq010")], "DIQ")
  setDT(d)
  d[, pos := is.finite(wtdr2d1) & wtdr2d1 > 0 & is.finite(sdmvpsu) & is.finite(sdmvstra)]
  d[, adult := pos & !is.na(age) & age >= 45]
  d[, ok := adult & ok1 %in% TRUE & ok2 %in% TRUE & is.finite(wtdr2d2) & wtdr2d2 > 0]
  stopifnot(with(d, all(wtdr2d1[ok] == wtdr2d2[ok])))
  d[, named := ok & !unknown1 & !unknown2]
  d[, eligible := named & chrono1 & chrono2 & nutrients1 & nutrients2]
  d[, pair := eligible & ((n1 == 2 & n2 == 3) | (n1 == 3 & n2 == 2))]
  d[, first := n1 == 2]
  d[,
    omit := fcase(
      B1 == 0 | B2 == 0, "B", L1 == 0 | L2 == 0, "L", D1 == 0 | D2 == 0, "D",
      default = "none"
    )
  ]
  d[, pair50 := eligible & ((n501 == 2 & n502 == 3) | (n501 == 3 & n502 == 2))]
  d[, stable := eligible & n1 == n2 & n1 %in% 2:3]
  d[,
    dm := fcase(
      diq010 %in% 1, 1, diq010 %in% c(2, 3), 0,
      default = NA_real_
    )
  ]
  flow <- d[, .(
    Year = y,
    demo = .N,
    positive = sum(pos),
    adult = sum(adult),
    ok = sum(ok),
    named = sum(named),
    eligible = sum(eligible),
    paired = sum(pair),
    stable2 = sum(stable & n1 == 2),
    stable3 = sum(stable & n1 == 3),
    a1c2 = sum(stable & n1 == 2 & is.finite(a1c)),
    a1c3 = sum(stable & n1 == 3 & is.finite(a1c)),
    a1c_any = sum(eligible & is.finite(a1c)),
    dm = sum(pair & dm %in% 1),
    dm_missing = sum(pair & is.na(dm)),
    paired_rows = sum(items1[pair] + items2[pair]),
    unmapped = sum(unmapped1[pair] + unmapped2[pair]),
    liquid = sum(pair & (liquid1 | liquid2))
  )]
  stopifnot(flow$unmapped == 0L, !anyNA(d$pair), all(d[pair == TRUE, omit] != "none"))
  qc <- rbindlist(lapply(1:2, function(j) {
    z <- days[[j]]$d
    z <- z[z$seqn %in% d[eligible == TRUE, seqn], ]
    names(z)[-(1:2)] <- sub(".$", "", names(z)[-(1:2)])
    dif <- abs(as.matrix(z[c("c", "p", "k")]) - as.matrix(z[c("carb", "protein", "kcal")]))
    stopifnot(!anyNA(dif))
    cbind(
      days[[j]]$audit,
      eligible = nrow(z),
      carb_max = max(dif[, 1]),
      protein_max = max(dif[, 2]),
      kcal_max = max(dif[, 3]),
      carb_gt1 = sum(dif[, 1] > 1),
      prot_gt1 = sum(dif[, 2] > 1),
      kcal_gt25 = sum(dif[, 3] > 25)
    )
  }))
  ff <- rbindlist(lapply(days, "[[", "lines"), idcol = "day")[seqn %in% d[pair == TRUE, seqn]]
  stopifnot(nrow(ff) == flow$paired_rows)
  items <- decompose(ff, d[pair == TRUE])
  d <- merge(d, items, by = "seqn", all.x = TRUE, sort = FALSE)
  stopifnot(nrow(d) == nrow(demo), !anyDuplicated(d$seqn))
  book <- unique(as.data.table(book)[, .(
    Year = y,
    category_number,
    category_description,
    group = classify(category_number)
  )])
  list(d = d[pos == TRUE], flow = flow, qc = qc, joins = joins, book = book)
}
raw <- lapply(years, one)
for (t in c("flow", "qc", "joins", "book")) {
  saveTab(rbindlist(lapply(raw, "[[", t)), t)
}
dt <- rbindlist(lapply(raw, "[[", "d"), fill = TRUE)
rm(raw)
print(fread("results/us/qc.csv"))
print(fread("results/us/flow.csv"))
stopifnot(all(dt$pos), !anyDuplicated(dt$seqn))

# Count lonely-domain warnings explicitly. These arise in small subgroups, not the main paired sample.
lonely <- character()

# Run all four steps in this session so that no participant file is needed.
withCallingHandlers({
  message("1b  Survey design and paired contrasts")
  source("R/01b_models.R")
  message("1c  Sensitivity analyses and HbA1c models")
  source("R/01c_checks.R")
  message("1d  Offset by source and recall order")
  source("R/01d_offsets.R")
  message("1e  Between-person intake on two consistent recall days")
  source("R/01e_stable_intake.R")
}, warning = function(w) {
  if (grepl("has only one PSU at stage", conditionMessage(w), fixed = TRUE)) {
    lonely <<- c(lonely, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
})
saveTab(as.data.frame(table(lonely)), "singleton_warnings")
writeLines(capture.output(sessionInfo()), file.path(outdir, "session.txt"))
