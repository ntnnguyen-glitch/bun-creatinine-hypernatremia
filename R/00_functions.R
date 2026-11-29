# Shared definitions used by the analysis, description and verification scripts.

minimal_adj <- c("age", "female", "na", "logcr", "po2")
full_adj <- c(minimal_adj, "ph", "co2", "hospdays", "logglu")

load_cohort <- function(private, db) {
  d <- read.csv(file.path(private, paste0(db, ".csv")), na.strings = c("", "NA"))
  # Row order from the database engine is not fixed; sort so that resampling is reproducible.
  # Columns added for sensitivity analyses are not used for ordering, so that resampling is unchanged.
  keys <- setdiff(names(d), c("id", "bun2", "cr2", "pair_m", "hypertonic", "sev", "imv"))
  d <- d[do.call(order, unname(as.list(d[keys]))), , drop = FALSE]
  rownames(d) <- NULL
  d$x <- d$bun / d$cr / 10                      # BUN/creatinine ratio per 10 units
  d$logcr <- log2(d$cr)
  d$logglu <- log2(d$glu)
  d$hospdays <- log1p((d$m - d$hospstart) / 1440)
  d$y <- as.integer(d$peak > 145)
  d$y150 <- as.integer(d$peak > 150)
  d$delta <- d$peak - d$na
  d$grp <- factor(ifelse(d$x < 1.5, "low", ifelse(d$x < 2.5, "middle", "high")),
                  levels = c("middle", "low", "high"))
  d$riskmin <- d$icuend - d$m
  d$low_o2 <- as.integer(d$po2 < 60)
  d$upper_na <- as.integer(d$na >= 140)
  d$paired <- !is.na(d$cr_m) & !is.na(d$bun_m) & d$cr_m == d$bun_m
  d$x2 <- d$bun2 / d$cr2 / 10                    # ratio from the most recent sample with both analytes
  d$logcr2 <- log2(d$cr2)
  d$logbun <- log2(d$bun)
  d$na_corr <- d$na + 1.6 * pmax(d$glu - 100, 0) / 100   # sodium corrected for glucose (Katz)
  d
}

cohort_stages <- function(d) {
  low <- subset(d, po2 < 80)
  norm <- subset(low, na >= 135 & na <= 145)
  eligible <- subset(norm, paired)
  observed <- subset(eligible, !is.na(y))
  full <- observed[complete.cases(observed[, full_adj]), ]
  list(low = low, norm = norm, eligible = eligible, observed = observed, full = full)
}
