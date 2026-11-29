# BUN/creatinine ratio and subsequent hypernatremia in hypoxemic ICU patients

R code for the study "Blood urea nitrogen-to-creatinine ratio and subsequent hypernatremia in critically ill adults with low arterial oxygen tension: a retrospective two-cohort study".

The code builds two retrospective cohorts from MIMIC-IV v3.1 and eICU-CRD v2.0, fits the models reported in the paper and writes the tables and figures. The two databases are analyzed separately and are not pooled.

No patient data are included in this repository. Access to MIMIC-IV and eICU-CRD requires credentialed access through PhysioNet:

- MIMIC-IV v3.1: https://physionet.org/content/mimiciv/3.1/
- eICU-CRD v2.0: https://physionet.org/content/eicu-crd/2.0/

## Requirements

R 4.6.1 with the packages DBI, duckdb (2.0.0), sandwich (3.1-3), survival (3.8-6), ggplot2 (4.0.4), patchwork (1.3.2) and ragg (1.5.2). The figures use the Arial font.

```r
install.packages(c("DBI", "duckdb", "sandwich", "survival", "ggplot2", "patchwork", "ragg"))
```

## Running

The MIMIC-IV folder must contain `hosp/` and `icu/` with the original `.csv.gz` files (hosp: patients, admissions, diagnoses_icd, labevents, prescriptions; icu: icustays, inputevents, chartevents, procedureevents, outputevents). The eICU-CRD folder must contain `patient.csv.gz`, `diagnosis.csv.gz`, `lab.csv.gz`, `medication.csv.gz`, `intakeOutput.csv.gz`, `apachePatientResult.csv.gz` and `apachePredVar.csv.gz`.

```bash
Rscript run_all.R /path/to/mimic-iv-3.1 /path/to/eicu-crd-2.0 /path/to/empty_output_folder
```

A full run takes a few minutes on a laptop. Patient-level files are written to a temporary folder that is deleted when the run ends; only aggregate results are kept in the output folder.

## Scripts

| File | Purpose |
|---|---|
| `run_all.R` | Runs all steps in order |
| `R/00_functions.R` | Shared variable definitions and cohort steps |
| `R/01_extract.R` | Reads the PhysioNet files with duckdb and builds one row per patient (index arterial blood gas, baseline chemistry, follow-up sodium, medication orders, charted saline, day-1 severity score and ventilation) |
| `R/02_analysis.R` | Primary, secondary, sensitivity and subgroup analyses |
| `R/03_describe.R` | Baseline characteristics by BUN/creatinine category (Table 1) |
| `R/04_verify.R` | Recomputes the main model with a separately coded estimator and checks it against the reported estimates |
| `R/05_figures.R` | Figures 1 to 3 (TIFF and JPEG, 300 dpi) |
| `R/06_tables.R` | Formatted tables and `all_inference.csv` |

## Main definitions

- Cohort: first ICU admission per adult patient, without end-stage kidney disease or dialysis codes, with a first arterial blood gas (pH, PaCO2, PaO2) in the first 24 h of ICU, PaO2 < 80 mmHg, sodium 135-145 mmol/L in the 6 h before the gas, and BUN and creatinine from the same sample.
- Exposure: BUN (mg/dL) / creatinine (mg/dL), per 10 units.
- Primary outcome: any sodium > 145 mmol/L from more than 6 h to 72 h after the gas, within the ICU stay.
- Secondary outcomes: peak sodium > 150 mmol/L; peak minus baseline sodium.
- Sensitivity analyses include an alternative BUN/creatinine pairing, glucose-corrected baseline sodium, day-1 severity score and invasive ventilation (Model 4), BUN and creatinine entered separately, and all patients with a first arterial gas irrespective of PaO2.
- Main model: logistic regression adjusted for age, sex, baseline sodium, log2 creatinine, PaO2, pH, PaCO2, log2 glucose and log(1 + days from hospital admission to the gas). Robust standard errors in MIMIC-IV; standard errors clustered by hospital in eICU-CRD.

## Output

The output folder contains one CSV file per analysis (`primary.csv`, `secondary.csv`, `sensitivity.csv`, `subgroups.csv`, `absolute.csv`, `spline_*.csv`, `time_to_detection.csv` and others), `table1.csv`, `tables/`, `figures/`, `all_inference.csv` and `session_info.txt`. Cells with small counts should be checked against the PhysioNet data use agreement before results are shared.

## License

MIT License. See `LICENSE`.
