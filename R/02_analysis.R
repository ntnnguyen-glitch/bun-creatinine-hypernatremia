# Association of the BUN/creatinine ratio with subsequent hypernatremia.
# Usage: Rscript R/02_analysis.R PRIVATE_DIR OUTPUT_DIR
args <- commandArgs(TRUE)
if (length(args) != 2) stop("Usage: Rscript R/02_analysis.R PRIVATE_DIR OUTPUT_DIR")
private <- args[1]; out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "00_functions.R"))
suppressPackageStartupMessages({
  library(sandwich)
  library(survival)
})

outputs <- new.env()
save_row <- function(file, row) {
  previous <- outputs[[file]]
  outputs[[file]] <- if (is.null(previous)) row else rbind(previous, row)
}
flush_tables <- function() {
  for (name in ls(outputs)) write.csv(outputs[[name]], file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}

# Logistic (or other GLM) fit with robust covariance:
# MIMIC-IV, patient-level HC0; eICU, hospital-clustered sandwich with small-sample correction.
model <- function(d, y, db, x = "x", adj = full_adj, family = binomial(), w = NULL) {
  vars <- unique(c(y, x, adj, "site"))
  good <- complete.cases(d[, vars, drop = FALSE])
  h <- d[good, , drop = FALSE]
  h$.wt <- if (is.null(w)) 1 else w[good]
  if (!nrow(h) || length(unique(h[[y]])) < 2L) return(NULL)
  f <- glm(reformulate(c(x, adj), y), family = family, data = h, weights = .wt)
  if (!isTRUE(f$converged)) return(NULL)
  V <- if (db == "eicu") {
    vcovCL(f, cluster = h$site, type = "HC0", cadjust = TRUE) * (nrow(h) - 1) / (nrow(h) - f$rank)
  } else vcovHC(f, type = "HC0")
  list(f = f, v = V, h = h, y = y)
}
record <- function(fit, file, key, db, term = "x", ratio = TRUE) {
  if (is.null(fit)) return(invisible(NULL))
  b <- coef(fit$f)[term]; se <- sqrt(fit$v[term, term])
  ci <- b + c(-1, 1) * qnorm(.975) * se
  fn <- if (ratio) exp else identity
  binary <- all(fit$h[[fit$y]] %in% c(0, 1))
  save_row(file, data.frame(source = db, key, term, n = nrow(fit$h),
    events = if (binary) sum(fit$h[[fit$y]]) else NA, sites = length(unique(fit$h$site)),
    est = unname(fn(b)), lo = fn(ci[1]), hi = fn(ci[2]), p = unname(2 * pnorm(-abs(b / se)))))
}
wald <- function(f, terms) {
  b <- coef(f$f)[terms]; v <- f$v[terms, terms, drop = FALSE]
  pchisq(drop(t(b) %*% solve(v, b)), df = length(b), lower.tail = FALSE)
}
standardize <- function(obj, change) {
  h <- obj$h
  for (k in names(change)) h[[k]] <- change[[k]]
  mm <- model.matrix(delete.response(terms(obj$f)), h)
  pr <- plogis(mm %*% coef(obj$f))
  list(p = mean(pr), gradient = colMeans(as.numeric(pr * (1 - pr)) * mm))
}

for (db in c("mimic", "eicu")) {
  dat <- load_cohort(private, db)
  s <- cohort_stages(dat)
  h <- s$full; e <- s$eligible

  # Cohort flow and measurement availability.
  pre <- read.csv(file.path(private, paste0(db, "_counts.csv")))
  v <- c(unlist(pre), nrow(s$low), nrow(s$norm), nrow(s$eligible), nrow(s$observed), nrow(s$full))
  for (i in seq_along(v)) save_row("flow", data.frame(source = db, stage = i, n = unname(v[i])))
  save_row("flow_detail", data.frame(source = db,
    na_missing = sum(is.na(s$low$na)), na_out_of_range = sum(!is.na(s$low$na) & (s$low$na < 135 | s$low$na > 145)),
    not_paired = nrow(s$norm) - nrow(s$eligible), no_followup = nrow(s$eligible) - nrow(s$observed),
    covariate_missing = nrow(s$observed) - nrow(s$full), sites = length(unique(h$site))))
  for (k in c("na", "bun", "cr", "glu", "lac", "fio", "anyorder", "fluidrecord", "salineml"))
    save_row("availability", data.frame(source = db, variable = k, available = sum(!is.na(s$low[[k]])), N = nrow(s$low)))

  # Primary outcome: peak sodium >145 mmol/L after 6 h through 72 h.
  # Models 1 to 3 are fitted in the same patients (complete Model 3 covariates).
  record(model(h, "y", db, adj = character()), "primary", "model1_crude", db)
  record(model(h, "y", db, adj = minimal_adj), "primary", "model2", db)
  f <- model(h, "y", db)
  record(f, "primary", "model3", db)

  pr0 <- standardize(f, list(x = 2)); pr1 <- standardize(f, list(x = 3))
  der <- pr1$gradient - pr0$gradient
  se <- sqrt(as.numeric(t(der) %*% f$v %*% der)); rd <- pr1$p - pr0$p
  save_row("absolute", data.frame(source = db, n = nrow(h), events = sum(h$y), risk20 = pr0$p, risk30 = pr1$p,
    rd, lo = rd - 1.96 * se, hi = rd + 1.96 * se, p = 2 * pnorm(-abs(rd / se))))
  record(model(h, "y", db, family = poisson()), "primary", "adjusted_rr", db)
  grouped <- model(h, "y", db, x = "grp")
  for (term in c("grplow", "grphigh")) record(grouped, "primary", "category", db, term = term)

  # Restricted cubic spline, three knots at the 10th, 50th and 90th percentiles.
  knots <- unname(quantile(h$x, c(.1, .5, .9)))
  spline_term <- function(z) {
    k <- knots
    (pmax(z - k[1], 0)^3 - (k[3] - k[1]) / (k[3] - k[2]) * pmax(z - k[2], 0)^3 +
      (k[2] - k[1]) / (k[3] - k[2]) * pmax(z - k[3], 0)^3) / (k[3] - k[1])^2
  }
  h$nonlinear <- spline_term(h$x)
  sp <- model(h, "y", db, x = c("x", "nonlinear"))
  save_row("spline_tests", data.frame(source = db, n = nrow(h), events = sum(h$y), k1 = 10 * knots[1], k2 = 10 * knots[2],
    k3 = 10 * knots[3], overall = wald(sp, c("x", "nonlinear")), nonlinear = wald(sp, "nonlinear")))
  sel <- c("x", "nonlinear")
  for (pair in list(c(1.5, 2), c(2, 3), c(3, 4))) {
    contrast <- c(diff(pair), diff(spline_term(pair)))
    b <- sum(contrast * coef(sp$f)[sel]); se <- sqrt(drop(t(contrast) %*% sp$v[sel, sel] %*% contrast))
    save_row("spline_contrasts", data.frame(source = db, from = pair[1] * 10, to = pair[2] * 10,
      est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se))))
  }
  for (value in seq(quantile(h$x, .05), quantile(h$x, .95), length.out = 90)) {
    contrast <- c(value - 2, spline_term(value) - spline_term(2))
    b <- sum(contrast * coef(sp$f)[sel]); se <- sqrt(drop(t(contrast) %*% sp$v[sel, sel] %*% contrast))
    save_row("spline_curve", data.frame(source = db, ratio = value * 10, OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se)))
  }
  # Standardized risks at ratios of 20 and 30 from the spline model.
  s0 <- standardize(sp, list(x = 2, nonlinear = spline_term(2))); s1 <- standardize(sp, list(x = 3, nonlinear = spline_term(3)))
  der <- s1$gradient - s0$gradient
  se <- sqrt(as.numeric(t(der) %*% sp$v %*% der)); rd <- s1$p - s0$p
  save_row("absolute_spline", data.frame(source = db, n = nrow(h), events = sum(h$y), risk20 = s0$p, risk30 = s1$p,
    rd, lo = rd - 1.96 * se, hi = rd + 1.96 * se, p = 2 * pnorm(-abs(rd / se))))

  # Ratio and denominator: Model 3 without creatinine, and BUN and creatinine entered separately (log2).
  record(model(h, "y", db, adj = setdiff(full_adj, "logcr")), "coupling", "ratio_without_creatinine", db)
  sep <- model(h, "y", db, x = "logbun")
  record(sep, "coupling", "log2_bun_and_log2_creatinine", db, term = "logbun")
  record(sep, "coupling", "log2_bun_and_log2_creatinine", db, term = "logcr")

  hist_breaks <- seq(0, 100, by = 2)
  hc <- table(cut(pmin(h$x * 10, 99.9), hist_breaks, right = FALSE))
  save_row("ratio_histogram", data.frame(source = db, lower = head(hist_breaks, -1), count = as.integer(hc)))

  # Secondary outcomes.
  if (sum(h$y150) >= 20) record(model(h, "y150", db), "secondary", "peak_gt150", db)
  record(model(h, "delta", db, family = gaussian()), "secondary", "peak_minus_base", db, ratio = FALSE)
  save_row("secondary_descriptive", data.frame(source = db, n = nrow(h), high = sum(h$y150), delta_mean = mean(h$delta),
    delta_sd = sd(h$delta), peak_median = median(h$peak), delta_median = median(h$delta)))

  # Sensitivity analyses.
  tests <- list(timing_2h = subset(h, m - na_m <= 120 & m - bun_m <= 120 & m - cr_m <= 120),
    no_early_high = subset(h, is.na(earlymax) | earlymax <= 145), cr_ge_06 = subset(h, cr >= .6),
    ratio_le_60 = subset(h, x <= 6), documented_orders = subset(h, anyorder == 1),
    lactate = subset(h, !is.na(lac)), comorbidity = h, fio2 = subset(h, !is.na(fio)),
    fluid_records = subset(h, fluidrecord == 1), saline_volume = subset(h, !is.na(salineml)),
    nearest_24h = subset(h, !is.na(at24)), glucose_corrected = subset(h, na_corr <= 145),
    severity = subset(h, !is.na(sev) & !is.na(imv)))
  for (k in names(tests)) {
    g <- tests[[k]]; y <- "y"
    if (k == "nearest_24h") { g$y24 <- as.integer(g$at24 > 145); y <- "y24" }
    g$saline_doc <- as.integer(!is.na(g$salineml)); g$logsaline <- log1p(g$salineml / 1000)
    add <- switch(k, documented_orders = c("loopord", "steroid", "bicarb"), lactate = "lac", comorbidity = c("ckd", "dm", "hf"),
                  fio2 = "fio", fluid_records = "saline_doc", saline_volume = c("logsaline", "hypertonic"),
                  severity = c("sev", "imv"), character())
    keep <- add[vapply(add, function(v) length(unique(na.omit(g[[v]]))) > 1, logical(1))]
    ok <- sum(g[[y]], na.rm = TRUE) >= 20 && sum(1 - g[[y]], na.rm = TRUE) >= 20
    save_row("sensitivity_support", data.frame(source = db, key = k, n = nrow(g), events = sum(g[[y]], na.rm = TRUE),
      estimated = ok, extra = paste(keep, collapse = "+")))
    if (ok) {
      if (length(add)) record(model(g, y, db), "sensitivity", paste0(k, "_same_patients"), db)
      record(model(g, y, db, adj = c(full_adj, keep)), "sensitivity", k, db)
    }
  }
  if (db == "eicu") {
    informative <- names(which(tapply(h$y, h$site, function(v) sum(v) > 0 && sum(1 - v) > 0)))
    g <- h[as.character(h$site) %in% informative, ]
    fe <- clogit(reformulate(c("x", full_adj, "strata(site)"), "y"), data = g, method = "exact")
    b <- coef(fe)["x"]; se <- sqrt(vcov(fe)["x", "x"])
    save_row("sensitivity", data.frame(source = db, key = "within_hospital", term = "x", n = nrow(g), events = sum(g$y),
      sites = length(unique(g$site)), est = unname(exp(b)), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
      p = unname(2 * pnorm(-abs(b / se)))))
  }

  # Alternative pairing: ratio from the most recent sample in which both BUN and creatinine were reported.
  alt <- subset(s$norm, !is.na(x2) & !is.na(y))
  alt <- alt[complete.cases(alt[, c("age", "female", "na", "logcr2", "po2", "ph", "co2", "hospdays", "logglu")]), ]
  record(model(alt, "y", db, x = "x2", adj = c("age", "female", "na", "logcr2", "po2", "ph", "co2", "hospdays", "logglu")),
         "sensitivity", "alt_pairing", db, term = "x2")

  # All patients with a first arterial gas (any PaO2), same sodium, pairing and follow-up criteria.
  ab <- subset(dat, !is.na(na) & na >= 135 & na <= 145 & paired & !is.na(y))
  ab <- ab[complete.cases(ab[, full_adj]), ]
  ab$low80 <- as.integer(ab$po2 < 80); ab$product <- ab$x * ab$low80
  zi <- model(ab, "y", db, x = c("x", "low80", "product"))
  for (v in 0:1) {
    zz <- model(ab[ab$low80 == v, ], "y", db)
    b <- coef(zz$f)["x"]; se <- sqrt(zz$v["x", "x"])
    save_row("all_abg", data.frame(source = db, group = if (v) "PaO2 <80" else "PaO2 >=80", n = nrow(zz$h), events = sum(zz$h$y),
      est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)), p_interaction = wald(zi, "product")))
  }
  zz <- model(ab, "y", db); b <- coef(zz$f)["x"]; se <- sqrt(zz$v["x", "x"])
  save_row("all_abg", data.frame(source = db, group = "All", n = nrow(zz$h), events = sum(zz$h$y),
    est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)), p_interaction = NA))

  # Inverse probability weighting for follow-up sodium measurement among patients still in the ICU at 6 h.
  risk <- e[complete.cases(e[, full_adj]) & e$riskmin > 360, ]
  risk$measured <- as.integer(!is.na(risk$y))
  selection <- glm(reformulate(c("x", full_adj), "measured"), data = risk, family = binomial())
  obs <- risk[risk$measured == 1, ]; w <- mean(risk$measured) / fitted(selection)[risk$measured == 1]
  cut <- quantile(w, c(.01, .99)); wt <- pmax(cut[1], pmin(cut[2], w))
  wfit <- suppressWarnings(model(obs, "y", db, w = wt))
  record(wfit, "sensitivity", "retest_weight", db)
  set.seed(if (db == "mimic") 28011 else 28012)
  units <- if (db == "eicu") split(seq_len(nrow(risk)), risk$site) else as.list(seq_len(nrow(risk)))
  design <- model.matrix(reformulate(c("x", full_adj)), risk)
  boot <- replicate(499, {
    ii <- unlist(units[sample.int(length(units), replace = TRUE)], use.names = FALSE)
    mm <- design[ii, , drop = FALSE]; measured <- risk$measured[ii]
    selp <- suppressWarnings(glm.fit(mm, measured, family = binomial()))$fitted.values
    keep <- measured == 1; ww <- mean(measured) / selp[keep]
    cutb <- quantile(ww, c(.01, .99)); ww <- pmax(cutb[1], pmin(cutb[2], ww))
    bfit <- suppressWarnings(glm.fit(mm[keep, , drop = FALSE], risk$y[ii][keep], weights = ww, family = binomial()))
    if (bfit$converged) unname(bfit$coefficients["x"]) else NA_real_
  })
  seboot <- sd(boot[is.finite(boot)]); b <- coef(wfit$f)["x"]
  save_row("retest_bootstrap", data.frame(source = db, n = nrow(obs), events = sum(obs$y), valid = sum(is.finite(boot)), B = length(boot),
    est = exp(b), lo = exp(b - 1.96 * seboot), hi = exp(b + 1.96 * seboot), p = 2 * pnorm(-abs(b / seboot))))
  save_row("selection", data.frame(source = db, n = nrow(risk), tested = nrow(obs), w01 = unname(cut[1]), w99 = unname(cut[2]),
    ess = sum(wt)^2 / sum(wt^2), early_exit = sum(e$riskmin <= 360), known_early_high = sum(h$earlymax > 145, na.rm = TRUE),
    early_checked = sum(!is.na(h$earlymax))))

  # Effect modification by PaO2 <60 mmHg and baseline sodium >=140 mmol/L.
  for (k in c("low_o2", "upper_na")) {
    h$product <- h$x * h[[k]]
    z <- model(h, "y", db, x = c("x", k, "product"))
    save_row("interactions", data.frame(source = db, key = k, p = wald(z, "product")))
    for (v in 0:1) record(model(h[h[[k]] == v, ], "y", db), "subgroups", paste(k, v, sep = "_"), db)
  }

  # Time to first recorded sodium >145 mmol/L from 6 h, ICU discharge or death as competing event.
  time <- pmin(risk$riskmin, 4320)
  event <- ifelse(!is.na(risk$firsthigh) & risk$firsthigh <= time, 1L, ifelse(risk$riskmin <= 4320, 2L, 0L))
  time[event == 1] <- risk$firsthigh[event == 1]
  risk$hours <- time / 60; risk$event <- event
  cs <- coxph(reformulate(c("x", full_adj), "Surv(hours - 6, event == 1)"), data = risk,
              cluster = if (db == "eicu") risk$site else seq_len(nrow(risk)), ties = "efron")
  b <- coef(cs)["x"]; se <- sqrt(vcov(cs)["x", "x"])
  save_row("time_to_detection", data.frame(source = db, n = nrow(risk), detected = sum(event == 1), icu_exit = sum(event == 2),
    admin = sum(event == 0), HR = unname(exp(b)), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = unname(2 * pnorm(-abs(b / se)))))
  ph_test <- cox.zph(cs)$table
  save_row("ph_check", data.frame(source = db, exposure_p = ph_test["x", "p"], global_p = ph_test["GLOBAL", "p"]))
  evtime <- sort(unique(time[event > 0])); surv <- 1; cif <- 0; est <- numeric(length(evtime))
  for (j in seq_along(evtime)) {
    tt <- evtime[j]; at <- sum(time >= tt); d1 <- sum(time == tt & event == 1); d2 <- sum(time == tt & event == 2)
    cif <- cif + surv * d1 / at; surv <- surv * (1 - (d1 + d2) / at); est[j] <- cif
  }
  for (hour in c(24, 48, 72))
    save_row("cumulative_incidence", data.frame(source = db, hour, cif = tail(c(0, est[evtime <= hour * 60]), 1), n = nrow(risk)))
}
outputs$secondary$p_holm <- ave(outputs$secondary$p, outputs$secondary$source, FUN = function(p) p.adjust(p, "holm", n = 2))
flush_tables()
cat("Analysis finished\n")
