# Recall eligibility for handgrip and DXA models. The main diet analysis also
# retains the individual foods to decompose the paired differences.
source("R/nhanes_input.R")

# As in USDA ERS TB-1954, brunch goes to lunch.
# A type is present if the named occasion contributes energy. Also count with a 50-kcal cutoff.
read_day <- function(y, day) {
  f <- food_records(y, day)
  f <- data.table::as.data.table(f)
  rec <- f[,
    .(
      B = sum(kcal[occ %in% c(1, 10)]),
      L = sum(kcal[occ %in% c(2, 5, 11, 12)]),
      D = sum(kcal[occ %in% c(3, 4, 14)]),
      k = sum(kcal),
      p = sum(prot),
      unknown = any(!(occ %in% 1:19)),
      items = .N,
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
  r <- as.data.frame(rec)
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
  names(d)[-(1:2)] <- paste0(names(d)[-(1:2)], day)
  d
}
