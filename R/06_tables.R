# Formatted tables and a combined inference file, from aggregate outputs only.
# Usage: Rscript R/06_tables.R OUTPUT_DIR
args <- commandArgs(TRUE)
if (length(args) != 1) stop("Usage: Rscript R/06_tables.R OUTPUT_DIR")
out <- args[1]
tab_dir <- file.path(out, "tables"); dir.create(tab_dir, showWarnings = FALSE)
readtab <- function(n) read.csv(file.path(out, paste0(n, ".csv")))
ci <- function(e, l, h, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f \u2013 %.", d, "f)"), e, l, h)
pf <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
ev <- function(e, n) sprintf("%s/%s (%.1f)", format(e, big.mark = ","), format(n, big.mark = ","), 100 * e / n)
prim <- readtab("primary"); sec <- readtab("secondary"); abs_r <- readtab("absolute"); sens <- readtab("sensitivity")
sub <- readtab("subgroups"); inter <- readtab("interactions"); boot <- readtab("retest_bootstrap")
ttd <- readtab("time_to_detection"); cif <- readtab("cumulative_incidence"); spc <- readtab("spline_contrasts")
spt <- readtab("spline_tests"); sel <- readtab("selection"); avail <- readtab("availability"); supp <- readtab("sensitivity_support")
abs_s <- readtab("absolute_spline"); cpl <- readtab("coupling"); aab <- readtab("all_abg")
dbs <- c("mimic", "eicu")
pick <- function(t, db, key, term = "x") t[t$source == db & t$key == key & t$term == term, ]

# Table 2. Primary and secondary outcomes.
t2 <- NULL
add <- function(label, f) {
  vals <- lapply(dbs, f)
  t2 <<- rbind(t2, data.frame(row = label, mimic_est = vals[[1]][1], mimic_p = vals[[1]][2], eicu_est = vals[[2]][1], eicu_p = vals[[2]][2]))
}
add("Primary outcome: peak sodium >145 mmol/L, events/patients (%)", function(db) { r <- pick(prim, db, "model3"); c(ev(r$events, r$n), "") })
add("Model 1, unadjusted, OR per 10 units", function(db) { r <- pick(prim, db, "model1_crude"); c(ci(r$est, r$lo, r$hi), pf(r$p)) })
add("Model 2, minimally adjusted, OR per 10 units", function(db) { r <- pick(prim, db, "model2"); c(ci(r$est, r$lo, r$hi), pf(r$p)) })
add("Model 3, fully adjusted, OR per 10 units", function(db) { r <- pick(prim, db, "model3"); c(ci(r$est, r$lo, r$hi), pf(r$p)) })
add("Model 3, relative risk per 10 units", function(db) { r <- pick(prim, db, "adjusted_rr"); c(ci(r$est, r$lo, r$hi), pf(r$p)) })
add("Standardized risk at ratio 20 vs. 30, %", function(db) { r <- abs_r[abs_r$source == db, ]; c(sprintf("%.1f vs. %.1f", 100 * r$risk20, 100 * r$risk30), "") })
add("Risk difference, ratio 30 vs. 20, percentage points", function(db) { r <- abs_r[abs_r$source == db, ]; c(ci(100 * r$rd, 100 * r$lo, 100 * r$hi, 1), pf(r$p)) })
add("Risk difference from the spline model, percentage points", function(db) { r <- abs_s[abs_s$source == db, ]; c(ci(100 * r$rd, 100 * r$lo, 100 * r$hi, 1), pf(r$p)) })
add("Ratio < 15 vs. 15 to < 25, OR", function(db) { r <- pick(prim, db, "category", "grplow"); c(ci(r$est, r$lo, r$hi), pf(r$p)) })
add("Ratio \u2265 25 vs. 15 to < 25, OR", function(db) { r <- pick(prim, db, "category", "grphigh"); c(ci(r$est, r$lo, r$hi), pf(r$p)) })
add("Secondary outcome: peak sodium >150 mmol/L, events/patients (%)", function(db) { r <- pick(sec, db, "peak_gt150"); c(ev(r$events, r$n), "") })
add("Model 3, OR per 10 units (Holm-adjusted p)", function(db) { r <- pick(sec, db, "peak_gt150"); c(ci(r$est, r$lo, r$hi), pf(r$p_holm)) })
add("Secondary outcome: peak minus baseline sodium, mmol/L", function(db) { c("", "") })
add("Model 3, mean difference per 10 units (Holm-adjusted p)", function(db) { r <- pick(sec, db, "peak_minus_base"); c(ci(r$est, r$lo, r$hi), pf(r$p_holm)) })
write.csv(t2, file.path(tab_dir, "table2.csv"), row.names = FALSE)

# Supplementary table: sensitivity analyses.
lab <- c(timing_2h = "Laboratory values within 2 h of the gas", no_early_high = "Excluding any sodium >145 mmol/L in the first 6 h",
  cr_ge_06 = "Creatinine \u22650.6 mg/dL", ratio_le_60 = "BUN/creatinine ratio \u226460",
  documented_orders_same_patients = "Patients with \u22651 medication order in prior 24 h, Model 3",
  documented_orders = "  + loop diuretic, systemic corticosteroid, sodium bicarbonate orders",
  lactate_same_patients = "Patients with lactate, Model 3", lactate = "  + lactate",
  comorbidity = "+ chronic kidney disease, diabetes, heart failure codes",
  fio2_same_patients = "Patients with FiO2 recorded with the gas, Model 3", fio2 = "  + FiO2",
  fluid_records_same_patients = "Patients with a charted intravenous input, Model 3", fluid_records = "  + any charted 0.9% saline",
  saline_volume_same_patients = "Patients with charted 0.9% saline, Model 3", saline_volume = "  + log saline volume and any 3% saline",
  nearest_24h = "Outcome: single sodium closest to 24 h (18-30 h) >145 mmol/L", retest_weight = "Inverse probability weighting for follow-up sodium testing",
  glucose_corrected = "Glucose-corrected baseline sodium \u2264145 mmol/L", alt_pairing = "Ratio from the most recent sample with both BUN and creatinine",
  severity_same_patients = "Patients with severity score and ventilation status, Model 3", severity = "  + severity score and invasive ventilation (Model 4)",
  within_hospital = "Conditional logistic regression within hospitals")
ts <- NULL
for (k in names(lab)) {
  row <- data.frame(analysis = lab[[k]])
  for (db in dbs) {
    r <- sens[sens$source == db & sens$key == k, ]
    if (k == "retest_weight" && nrow(r)) { b <- boot[boot$source == db, ]; r$lo <- b$lo; r$hi <- b$hi; r$p <- b$p }
    if (nrow(r)) { row[[paste0(db, "_n")]] <- sprintf("%s/%s", format(r$events, big.mark = ","), format(r$n, big.mark = ","))
                   row[[paste0(db, "_or")]] <- ci(r$est, r$lo, r$hi); row[[paste0(db, "_p")]] <- pf(r$p) }
    else { s0 <- supp[supp$source == db & supp$key == sub("_same_patients", "", k), ]
           row[[paste0(db, "_n")]] <- if (nrow(s0)) sprintf("%s/%s", format(s0$events, big.mark = ","), format(s0$n, big.mark = ",")) else "\u2013"
           row[[paste0(db, "_or")]] <- if (nrow(s0)) "Not estimated (<20 events)" else "Not applicable"; row[[paste0(db, "_p")]] <- "" }
  }
  ts <- rbind(ts, row)
}
write.csv(ts, file.path(tab_dir, "tableS_sensitivity.csv"), row.names = FALSE)

# Supplementary table: ratio versus its components, and all patients with a first arterial gas.
tc <- NULL
lab2 <- c(ratio_without_creatinine = "BUN/creatinine ratio, Model 3 without creatinine, OR per 10 units")
for (db in dbs) {
  r <- cpl[cpl$source == db & cpl$key == "ratio_without_creatinine", ]
  tc <- rbind(tc, data.frame(source = db, item = lab2[[1]], n = sprintf("%s/%s", format(r$events, big.mark = ","), format(r$n, big.mark = ",")), value = ci(r$est, r$lo, r$hi), p = pf(r$p)))
  for (tm in c("logbun", "logcr")) {
    r <- cpl[cpl$source == db & cpl$key == "log2_bun_and_log2_creatinine" & cpl$term == tm, ]
    tc <- rbind(tc, data.frame(source = db, item = paste0(if (tm == "logbun") "BUN" else "Creatinine", ", entered separately as log2, OR per doubling"),
      n = sprintf("%s/%s", format(r$events, big.mark = ","), format(r$n, big.mark = ",")), value = ci(r$est, r$lo, r$hi), p = pf(r$p)))
  }
  for (g in c("All", "PaO2 >=80", "PaO2 <80")) {
    r <- aab[aab$source == db & aab$group == g, ]
    tc <- rbind(tc, data.frame(source = db, item = paste0("All first arterial gases: ", sub(">=", "\u2265", g), ", OR per 10 units", if (g == "PaO2 <80") sprintf(" (p for interaction %s)", pf(r$p_interaction)) else ""),
      n = sprintf("%s/%s", format(r$events, big.mark = ","), format(r$n, big.mark = ",")), value = ci(r$est, r$lo, r$hi), p = pf(r$p)))
  }
}
write.csv(tc, file.path(tab_dir, "tableS_components_allabg.csv"), row.names = FALSE)

# Supplementary table: subgroups and interaction.
sl <- c(low_o2_1 = "PaO2 <60 mmHg", low_o2_0 = "PaO2 60-79 mmHg", upper_na_0 = "Baseline sodium 135-139 mmol/L", upper_na_1 = "Baseline sodium 140-145 mmol/L")
tg <- NULL
for (k in names(sl)) {
  row <- data.frame(subgroup = sl[[k]])
  for (db in dbs) {
    r <- sub[sub$source == db & sub$key == k, ]
    row[[paste0(db, "_n")]] <- sprintf("%s/%s", format(r$events, big.mark = ","), format(r$n, big.mark = ",")); row[[paste0(db, "_or")]] <- ci(r$est, r$lo, r$hi)
    ik <- sub("_[01]$", "", k); row[[paste0(db, "_pint")]] <- pf(inter$p[inter$source == db & inter$key == ik])
  }
  tg <- rbind(tg, row)
}
write.csv(tg, file.path(tab_dir, "tableS_subgroups.csv"), row.names = FALSE)

# Supplementary table: dose-response, time to detection and weighting diagnostics.
td <- NULL
for (db in dbs) {
  for (i in seq_len(nrow(spc[spc$source == db, ]))) {
    r <- spc[spc$source == db, ][i, ]
    td <- rbind(td, data.frame(source = db, item = sprintf("Spline contrast, ratio %d vs. %d, OR", r$to, r$from), value = ci(r$est, r$lo, r$hi), p = pf(r$p)))
  }
  r <- spt[spt$source == db, ]
  td <- rbind(td, data.frame(source = db, item = sprintf("Spline knots (10th/50th/90th percentile): %.1f, %.1f, %.1f", r$k1, r$k2, r$k3),
                             value = "", p = ""),
              data.frame(source = db, item = "Wald test, overall association", value = "", p = pf(r$overall)),
              data.frame(source = db, item = "Wald test, nonlinearity", value = "", p = pf(r$nonlinear)))
  r <- ttd[ttd$source == db, ]
  td <- rbind(td, data.frame(source = db, item = sprintf("Cause-specific HR per 10 units (n = %d; detected %d; ICU exit %d; censored at 72 h %d)", r$n, r$detected, r$icu_exit, r$admin),
                             value = ci(r$HR, r$lo, r$hi), p = pf(r$p)))
  for (hh in c(24, 48, 72)) td <- rbind(td, data.frame(source = db, item = sprintf("Cumulative incidence of recorded sodium >145 mmol/L at %d h, %%", hh),
                                                       value = sprintf("%.1f", 100 * cif$cif[cif$source == db & cif$hour == hh]), p = ""))
  r <- sel[sel$source == db, ]
  td <- rbind(td, data.frame(source = db, item = sprintf("Weighting: patients in ICU at 6 h %d, with follow-up sodium %d; weights truncated at %.2f-%.2f; effective sample size %.0f", r$n, r$tested, r$w01, r$w99, r$ess), value = "", p = ""))
}
write.csv(td, file.path(tab_dir, "tableS_doseresponse_time.csv"), row.names = FALSE)

# Combined inference file.
all <- NULL
for (nm in c("primary", "secondary", "sensitivity", "subgroups", "coupling")) {
  x <- readtab(nm); x$table <- nm
  x$scale <- ifelse(x$key == "peak_minus_base", "mmol/L", ifelse(x$key == "adjusted_rr", "RR", "OR"))
  if (is.null(x$p_holm)) x$p_holm <- NA
  all <- rbind(all, x[, c("table", "key", "source", "term", "scale", "n", "events", "sites", "est", "lo", "hi", "p", "p_holm")])
}
a <- abs_s; all <- rbind(all, data.frame(table = "absolute_spline", key = "ratio_30_vs_20", source = a$source, term = NA, scale = "risk difference",
  n = a$n, events = a$events, sites = NA, est = a$rd, lo = a$lo, hi = a$hi, p = a$p, p_holm = NA))
all <- rbind(all, data.frame(table = "all_abg", key = aab$group, source = aab$source, term = NA, scale = "OR",
  n = aab$n, events = aab$events, sites = NA, est = aab$est, lo = aab$lo, hi = aab$hi, p = aab$p, p_holm = NA))
a <- abs_r; all <- rbind(all, data.frame(table = "absolute", key = "ratio_30_vs_20", source = a$source, term = NA, scale = "risk difference",
  n = a$n, events = a$events, sites = NA, est = a$rd, lo = a$lo, hi = a$hi, p = a$p, p_holm = NA))
all <- rbind(all, data.frame(table = "time_to_detection", key = "first_recorded_high", source = ttd$source, term = NA, scale = "cause-specific HR",
  n = ttd$n, events = ttd$detected, sites = NA, est = ttd$HR, lo = ttd$lo, hi = ttd$hi, p = ttd$p, p_holm = NA))
all <- rbind(all, data.frame(table = "retest_bootstrap", key = "retest_weight_bootstrap", source = boot$source, term = NA, scale = "OR",
  n = boot$n, events = boot$events, sites = NA, est = boot$est, lo = boot$lo, hi = boot$hi, p = boot$p, p_holm = NA))
write.csv(all, file.path(out, "all_inference.csv"), row.names = FALSE, na = "")
cat("Tables written\n")
