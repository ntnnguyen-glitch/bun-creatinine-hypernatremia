# Baseline characteristics of the analysis cohorts by BUN/creatinine category (aggregate output only).
# Usage: Rscript R/03_describe.R PRIVATE_DIR OUTPUT_DIR
args <- commandArgs(TRUE)
if (length(args) != 2) stop("Usage: Rscript R/03_describe.R PRIVATE_DIR OUTPUT_DIR")
private <- args[1]; out <- args[2]
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "00_functions.R"))

med_iqr <- function(v, digits) {
  v <- v[!is.na(v)]
  q <- quantile(v, c(.5, .25, .75), names = FALSE)
  f <- function(z) sub("^-", "\u2212", formatC(z, format = "f", digits = digits, big.mark = ","))
  sep <- if (q[2] < 0) " to " else " \u2013 "
  paste0(f(q[1]), " (", f(q[2]), sep, f(q[3]), ")")
}
n_pct <- function(v) {
  v <- v[!is.na(v)]
  paste0(format(as.integer(sum(v)), big.mark = ","), " (", sprintf("%.1f", 100 * mean(v)), ")")
}
rows <- list(
  list("Age, years", function(d) med_iqr(d$age, 0)),
  list("Female sex", function(d) n_pct(d$female == 1)),
  list("Time from hospital admission to index gas, h", function(d) med_iqr((d$m - d$hospstart) / 60, 1)),
  list("PaO2, mmHg", function(d) med_iqr(d$po2, 0)),
  list("PaO2 <60 mmHg", function(d) n_pct(d$po2 < 60)),
  list("pH", function(d) med_iqr(d$ph, 2)),
  list("PaCO2, mmHg", function(d) med_iqr(d$co2, 0)),
  list("FiO2 recorded with index gas", function(d) n_pct(!is.na(d$fio))),
  list("FiO2, %", function(d) if (any(!is.na(d$fio))) med_iqr(100 * d$fio, 0) else "-"),
  list("Sodium, mmol/L", function(d) med_iqr(d$na, 0)),
  list("Sodium 140-145 mmol/L", function(d) n_pct(d$na >= 140)),
  list("BUN, mg/dL", function(d) med_iqr(d$bun, 0)),
  list("Creatinine, mg/dL", function(d) med_iqr(d$cr, 2)),
  list("BUN/creatinine ratio", function(d) med_iqr(10 * d$x, 1)),
  list("Glucose, mg/dL", function(d) med_iqr(d$glu, 0)),
  list("Lactate measured", function(d) n_pct(!is.na(d$lac))),
  list("Lactate, mmol/L", function(d) med_iqr(d$lac, 1)),
  list("Chronic kidney disease code", function(d) n_pct(d$ckd == 1)),
  list("Diabetes mellitus code", function(d) n_pct(d$dm == 1)),
  list("Heart failure code", function(d) n_pct(d$hf == 1)),
  list("Any medication order, prior 24 h", function(d) n_pct(!is.na(d$anyorder) & d$anyorder == 1)),
  list("Loop diuretic order, prior 24 h", function(d) n_pct(!is.na(d$loopord) & d$loopord == 1)),
  list("Systemic corticosteroid order, prior 24 h", function(d) n_pct(!is.na(d$steroid) & d$steroid == 1)),
  list("Sodium bicarbonate order, prior 24 h", function(d) n_pct(!is.na(d$bicarb) & d$bicarb == 1)),
  list("Severity score, ICU day 1", function(d) med_iqr(d$sev, 0)),
  list("Invasive ventilation, ICU day 1", function(d) n_pct(!is.na(d$imv) & d$imv == 1)),
  list("Sodium measurements after 6 h", function(d) med_iqr(d$ntests, 0)),
  list("Peak sodium >145 mmol/L", function(d) n_pct(d$y == 1)),
  list("Peak sodium >150 mmol/L", function(d) n_pct(d$y150 == 1)),
  list("Peak minus baseline sodium, mmol/L", function(d) med_iqr(d$delta, 0))
)
res <- NULL
for (db in c("mimic", "eicu")) {
  h <- cohort_stages(load_cohort(private, db))$full
  groups <- list(Overall = h, `<15` = subset(h, grp == "low"), `15-<25` = subset(h, grp == "middle"), `>=25` = subset(h, grp == "high"))
  tab <- data.frame(variable = c("Patients, n", vapply(rows, `[[`, character(1), 1)))
  for (g in names(groups)) {
    d <- groups[[g]]
    tab[[g]] <- c(format(nrow(d), big.mark = ","), vapply(rows, function(r) r[[2]](d), character(1)))
  }
  tab$source <- db
  res <- rbind(res, tab)
  # Distribution summaries quoted in the text.
  write.csv(data.frame(source = db, n = nrow(h), ratio_median = median(10 * h$x), ratio_q1 = quantile(10 * h$x, .25),
                       ratio_q3 = quantile(10 * h$x, .75), sites = length(unique(h$site)),
                       hosp_hours_median = median((h$m - h$hospstart) / 60)),
            file.path(out, paste0("cohort_summary_", db, ".csv")), row.names = FALSE)
}
write.csv(res, file.path(out, "table1.csv"), row.names = FALSE)
cat("Description finished\n")
