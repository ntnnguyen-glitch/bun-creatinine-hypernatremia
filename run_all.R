# Run the full workflow: extraction, analysis, description, verification, figures and tables.
# Usage: Rscript run_all.R /path/to/mimic-iv-3.1 /path/to/eicu-crd-2.0 /path/to/empty-output
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: Rscript run_all.R MIMIC_ROOT EICU_ROOT OUTPUT_DIR")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out))) stop("Choose an empty output folder")
Sys.umask("077")
private <- tempfile("bun_na_")              # patient-level files stay in a temporary folder
dir.create(private)
on.exit(unlink(private, recursive = TRUE), add = TRUE)
step <- function(script, ...) {
  status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(here, "R", script)), vapply(c(...), shQuote, character(1))))
  if (status != 0) stop(script, " failed")
}
step("01_extract.R", "mimic", args[1], private)
step("01_extract.R", "eicu", args[2], private)
step("02_analysis.R", private, out)
step("03_describe.R", private, out)
step("04_verify.R", private, out)
step("05_figures.R", out)
step("06_tables.R", out)
pk <- c("DBI", "duckdb", "sandwich", "survival", "ggplot2", "patchwork", "ragg")
writeLines(c(R.version.string, paste(pk, vapply(pk, function(p) as.character(packageVersion(p)), character(1)))),
           file.path(out, "session_info.txt"))
cat("Done. Aggregate outputs are in", out, "\n")
