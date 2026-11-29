# Figures from aggregate outputs. Arial, 300 dpi TIFF (LZW) and JPEG.
# Usage: Rscript R/05_figures.R OUTPUT_DIR
args <- commandArgs(TRUE)
if (length(args) != 1) stop("Usage: Rscript R/05_figures.R OUTPUT_DIR")
out <- args[1]
fig_dir <- file.path(out, "figures"); dir.create(fig_dir, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ragg)
})
readtab <- function(n) read.csv(file.path(out, paste0(n, ".csv")))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
base_theme <- theme_classic(base_family = "Arial", base_size = 10) +
  theme(axis.title = element_text(face = "bold", size = 10), axis.text = element_text(size = 9, colour = "black"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
        plot.background = element_rect(fill = "white", colour = NA))
save_fig <- function(p, name, w, h) {
  agg_tiff(file.path(fig_dir, paste0(name, ".tif")), width = w, height = h, units = "in", res = 300, compression = "lzw", background = "white")
  print(p); invisible(dev.off())
  agg_jpeg(file.path(fig_dir, paste0(name, ".jpg")), width = w, height = h, units = "in", res = 300, quality = 100, background = "white")
  print(p); invisible(dev.off())
}

# Figure 1. Cohort assembly.
flow <- readtab("flow"); det <- readtab("flow_detail")
n <- function(db, st) flow$n[flow$source == db & flow$stage == st]
dd <- function(db, k) det[[k]][det$source == db]
pair <- function(a, b) paste0("MIMIC-IV ", fmt(a), "  |  eICU-CRD ", fmt(b))
main_lab <- c("First ICU admission per patient", "Adults with recorded sex and ICU stay >0 min",
              "Without end-stage kidney disease or dialysis dependence", "First arterial blood gas in the first 24 h of ICU",
              "PaO2 <80 mmHg on the first gas", "Sodium 135-145 mmol/L in the 6 h before the gas",
              "BUN and creatinine from the same blood sample", "At least one sodium value >6 to 72 h after the gas")
main_txt <- vapply(1:8, function(i) paste0(main_lab[i], "\n", pair(n("mimic", i), n("eicu", i))), character(1))
main_txt <- c(main_txt, paste0("Analysis cohorts\nMIMIC-IV n = ", fmt(n("mimic", 9)), " (single center)\neICU-CRD n = ",
                               fmt(n("eicu", 9)), " (", dd("eicu", "sites"), " hospitals)"))
ex_lab <- c("Age <18 years, missing sex or ICU stay \u22640 min", "End-stage kidney disease or dialysis codes",
            "No arterial gas with pH, PaCO2 and PaO2", "PaO2 \u226580 mmHg",
            NA, "BUN and creatinine from different samples", "No sodium measured >6 to 72 h", "Missing covariate")
ex_txt <- character(8)
for (i in 1:8) ex_txt[i] <- paste0("Excluded: ", ex_lab[i], "\n", pair(n("mimic", i) - n("mimic", i + 1), n("eicu", i) - n("eicu", i + 1)))
ex_txt[5] <- paste0("Excluded: no sodium in the prior 6 h\n", pair(dd("mimic", "na_missing"), dd("eicu", "na_missing")),
                    "\nExcluded: sodium outside 135-145 mmol/L\n", pair(dd("mimic", "na_out_of_range"), dd("eicu", "na_out_of_range")))
gap <- 0.9; hmain <- c(rep(0.62, 8), 0.95); y <- numeric(9); y[1] <- 0
for (i in 2:9) y[i] <- y[i - 1] - (hmain[i - 1] / 2 + gap + hmain[i] / 2)
boxes <- data.frame(x = 3, y = y, w = 4.4, h = hmain, txt = main_txt)
exy <- (y[1:8] - hmain[1:8] / 2 + y[2:9] + hmain[2:9] / 2) / 2
exh <- ifelse(seq_len(8) == 5, 0.95, 0.55)
ex <- data.frame(x = 8.1, y = exy, w = 4.1, h = exh, txt = ex_txt)
g <- 0.07   # arrowheads stop short of the box border
arr_v <- data.frame(x = 3, xend = 3, y = y[1:8] - hmain[1:8] / 2, yend = y[2:9] + hmain[2:9] / 2 + g)
arr_h <- data.frame(x = 3, xend = ex$x - ex$w / 2 - g, y = exy, yend = exy)
p1 <- ggplot() +
  geom_rect(data = boxes, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2), fill = "white", colour = "black", linewidth = 0.4) +
  geom_rect(data = ex, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2), fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = boxes, aes(x, y, label = txt), family = "Arial", size = 2.75, lineheight = 0.95) +
  geom_text(data = ex, aes(x, y, label = txt), family = "Arial", size = 2.5, lineheight = 0.95) +
  geom_segment(data = arr_v, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.4,
               arrow = arrow(length = unit(0.07, "in"), type = "closed")) +
  geom_segment(data = arr_h, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.4,
               arrow = arrow(length = unit(0.07, "in"), type = "closed")) +
  coord_cartesian(xlim = c(0.7, 10.25), ylim = c(min(y) - 0.55, 0.4), expand = FALSE) +
  theme_void(base_family = "Arial") + theme(plot.background = element_rect(fill = "white", colour = NA))
save_fig(p1, "Figure1", 7.2, 9.2)

# Figure 2. Restricted cubic spline and distribution of the ratio.
s <- readtab("spline_curve"); tests <- readtab("spline_tests"); hist <- readtab("ratio_histogram")
lab_db <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD")
pfmt <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
panels <- list()
for (k in c("mimic", "eicu")) {
  gk <- subset(s, source == k); tk <- tests[tests$source == k, ]
  ylim <- range(c(gk$lo, gk$hi))
  top <- ggplot(gk, aes(ratio, OR)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_line(linewidth = 0.8) + geom_point(data = data.frame(ratio = 20, OR = 1), size = 1.8) +
    scale_y_log10(breaks = c(0.25, 0.35, 0.5, 0.75, 1, 1.5, 2, 3)) +
    scale_x_continuous(breaks = seq(5, 45, 5)) + coord_cartesian(xlim = c(5, 45)) +
    annotate("text", x = 5.5, y = ylim[2], hjust = 0, vjust = 1, family = "Arial", size = 3,
             label = paste0("P overall ", ifelse(tk$overall < 0.001, "<0.001", paste("=", pfmt(tk$overall))),
                            "\nP nonlinearity ", ifelse(tk$nonlinear < 0.001, "<0.001", paste("=", pfmt(tk$nonlinear))))) +
    labs(x = NULL, y = "Adjusted odds ratio", title = lab_db[[k]]) + base_theme +
    theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5), axis.text.x = element_blank())
  hk <- subset(hist, source == k & lower >= 4 & lower < 46)
  bottom <- ggplot(hk, aes(lower + 1, count)) + geom_col(width = 2, fill = "grey60", colour = "black", linewidth = 0.2) +
    scale_x_continuous(breaks = seq(5, 45, 5)) + coord_cartesian(xlim = c(5, 45)) +
    labs(x = "BUN/creatinine ratio", y = "Patients, n") + base_theme
  panels[[k]] <- top / bottom + plot_layout(heights = c(3, 1))
}
p2 <- wrap_elements(panels$mimic) | wrap_elements(panels$eicu)
save_fig(p2, "Figure2", 7.2, 4.2)

# Figure 3. Main and sensitivity analyses.
prim <- readtab("primary"); sens <- readtab("sensitivity"); boot <- readtab("retest_bootstrap"); ttd <- readtab("time_to_detection")
spec <- data.frame(key = c("model3", "model1_crude", "model2", "timing_2h", "no_early_high", "cr_ge_06", "ratio_le_60",
                           "documented_orders", "lactate", "comorbidity", "fio2", "fluid_records", "saline_volume",
                           "nearest_24h", "retest_weight", "glucose_corrected", "alt_pairing", "severity", "within_hospital", "time_to_detection"),
                   label = c("Main model", "Unadjusted", "Minimally adjusted", "Laboratory values within 2 h of gas",
                             "Excluding sodium >145 mmol/L in first 6 h", "Creatinine \u22650.6 mg/dL", "BUN/creatinine \u226460",
                             "+ loop diuretic, corticosteroid, bicarbonate orders", "+ lactate", "+ CKD, diabetes, heart failure codes",
                             "+ FiO2 recorded with gas", "+ any charted 0.9% saline", "+ charted 0.9% saline volume",
                             "Single sodium closest to 24 h", "Weighted for follow-up sodium testing",
                             "Glucose-corrected sodium \u2264145 mmol/L", "Most recent paired BUN and creatinine",
                             "+ severity score and ventilation (Model 4)", "Within-hospital comparison",
                             "Time to first sodium >145 mmol/L (HR)"))
rows <- NULL
for (k in c("mimic", "eicu")) {
  for (i in seq_len(nrow(spec))) {
    key <- spec$key[i]
    r <- if (key %in% prim$key) prim[prim$source == k & prim$key == key, ] else sens[sens$source == k & sens$key == key, ]
    if (key == "retest_weight") r <- boot[boot$source == k, ]
    if (key == "time_to_detection") { r <- ttd[ttd$source == k, ]; r$est <- r$HR }
    if (nrow(r)) rows <- rbind(rows, data.frame(source = k, label = spec$label[i], est = r$est, lo = r$lo, hi = r$hi))
  }
}
rows$label <- factor(rows$label, levels = rev(spec$label))
rows$db <- factor(lab_db[rows$source], levels = lab_db)
p3 <- ggplot(rows, aes(est, label)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, linewidth = 0.4, orientation = "y") +
  geom_point(shape = 15, size = 1.9) +
  scale_x_log10(breaks = c(0.8, 1, 1.25, 1.5, 2, 2.5), limits = c(0.75, 2.6)) +
  facet_wrap(~db) +
  labs(x = "Odds ratio per 10-unit higher BUN/creatinine (95% CI)", y = NULL) + base_theme +
  theme(panel.spacing = unit(1.2, "lines"), axis.text.y = element_text(size = 8.5))
save_fig(p3, "Figure3", 7.2, 5.6)
cat("Figures written\n")
