# 02_mimic_depression_cohort.R
# Builds a depression-phenotyping cohort with an ICD-code silver label and a
# chart-reviewed gold label on a subset. The silver-vs-gold pairing is the
# label-source (r) facet of the multivariate G-study.
#
# Gated: this script does not run until the PhysioNet MIMIC-IV DUA is signed
# and a PhysioNet account is linked to a Google Cloud project. After that,
# the script runs against BigQuery.
#
# Targets MIMIC-IV (ICD-10, current recommended version). For MIMIC-III,
# swap the ICD-9 codes in the silver query block as noted below.

# ---- dependencies ---------------------------------------------------------
need <- c("bigrquery", "DBI", "dplyr")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(bigrquery); library(DBI); library(dplyr)

# ---- config: set these to the cloud project tied to the DUA ---------------
gcp_project  <- "your-gcp-project-id"
mimic_hosp   <- "physionet-data.mimiciv_hosp"
out_dir      <- "data/mimic"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
bq_auth()

con <- dbConnect(bigrquery::bigquery(), project = gcp_project, billing = gcp_project)

# ---- 1. silver label: depression by ICD-10 (MIMIC-IV) --------------------
# F32* major depressive episode, F33* recurrent. The silver label is the
# proxy / imputed label, deliberately imperfect to populate the r facet.
# MIMIC-III alternative: ICD-9 in ('2962','2963','3004','311'), mimiciii table.
silver_sql <- sprintf("
  WITH dep AS (
    SELECT DISTINCT subject_id, hadm_id, 1 AS dep_silver
    FROM `%s.diagnoses_icd`
    WHERE icd_version = 10
      AND (icd_code LIKE 'F32%%' OR icd_code LIKE 'F33%%')
  )
  SELECT a.subject_id, a.hadm_id,
         COALESCE(d.dep_silver, 0) AS dep_silver,
         a.race, a.insurance, a.admittime,
         p.gender, p.anchor_age
  FROM `%s.admissions` a
  JOIN `%s.patients` p USING (subject_id)
  LEFT JOIN dep d USING (subject_id, hadm_id)
", mimic_hosp, mimic_hosp, mimic_hosp)

cohort <- dbGetQuery(con, silver_sql)

# ---- 2. protected facets (g) ---------------------------------------------
# Gender from patients; race and insurance from admissions. Race collapsed to
# NIH-style buckets; the D-study will inform whether finer subgroups are
# supportable at the minority-cell sample sizes.
cohort <- cohort |>
  mutate(
    gender = factor(gender),
    race_grp = case_when(
      grepl("^WHITE", race)                      ~ "White",
      grepl("^BLACK", race)                      ~ "Black",
      grepl("^HISPANIC|LATINO", race)            ~ "Hispanic",
      grepl("^ASIAN", race)                      ~ "Asian",
      grepl("UNKNOWN|UNABLE|DECLINED|^$", race)  ~ "Unknown",
      TRUE                                       ~ "Other"
    )
  )

# ---- 3. gold-label slot --------------------------------------------------
# Gold = chart review / adjudication, or an established PheKB depression
# algorithm applied to notes. Caller supplies gold_labels.csv with columns
# (subject_id, hadm_id, dep_gold in {0,1}) for a sampled subset; the rest of
# the cohort remains silver-only. The r facet = {gold, silver} on the
# overlap; the D-study answers how large the gold subset must be per
# protected subgroup.
gold_path <- file.path(out_dir, "gold_labels.csv")
if (file.exists(gold_path)) {
  gold <- read.csv(gold_path)
  cohort <- cohort |>
    left_join(gold, by = c("subject_id", "hadm_id"))
} else {
  message("No gold_labels.csv yet -- silver-only cohort written. ",
          "Define the gold subset before the r-facet G-study.")
  cohort$dep_gold <- NA_integer_
}

# ---- 4. save and sanity --------------------------------------------------
saveRDS(cohort, file.path(out_dir, "mimic_depression_cohort.rds"))
cat("rows:", nrow(cohort), " silver+:", sum(cohort$dep_silver), "\n")
print(table(cohort$race_grp, cohort$gender))
print(prop.table(table(cohort$dep_silver)))
cat("Saved to", normalizePath(out_dir), "\n")
dbDisconnect(con)
