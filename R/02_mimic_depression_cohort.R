# 02_mimic_depression_cohort.R
# Builds the depression phenotyping cohort that stands in for the (private)
# Gao & Gronsbell EHR data: an ICD-code SILVER label + a chart-reviewed GOLD
# label on a subset = the gold-vs-imputed structure the r (label-source)
# facet of the G-study needs.
#
# THIS DOES NOT RUN UNTIL YOUR PHYSIONET DUA IS SIGNED. There is no script
# that legitimately bypasses that, and you would not want one in an auditing
# paper. Sign the MIMIC-IV DUA, link your PhysioNet account to a Google Cloud
# project, then this runs against BigQuery.
#
# Targets MIMIC-IV (ICD-10, current recommended version). MIMIC-III is ICD-9;
# swap the code block as noted.

# ---- dependencies ---------------------------------------------------------
need <- c("bigrquery", "DBI", "dplyr")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(bigrquery); library(DBI); library(dplyr)

# ---- config: set these to YOUR cloud project ------------------------------
gcp_project  <- "your-gcp-project-id"          # the project YOU created
mimic_hosp   <- "physionet-data.mimiciv_hosp"  # public BQ dataset (post-DUA)
out_dir      <- "data/mimic"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
bq_auth()  # opens browser; uses the Google identity tied to your DUA

con <- dbConnect(bigrquery::bigquery(), project = gcp_project, billing = gcp_project)

# ---- 1. SILVER label: depression by ICD-10 (MIMIC-IV) ---------------------
# F32* major depressive episode, F33* recurrent. This is the proxy/imputed
# label -- deliberately imperfect, which is the whole point of the r facet.
# MIMIC-III instead: ICD-9 in ('2962','2963','3004','311'), table mimiciii.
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
# gender from patients; race/insurance from admissions. Collapse race to the
# broad NIH-style buckets up front -- you will justify the bucketing in the
# G-study D-study (small-cell subgroups are exactly where min-n bites).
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

# ---- 3. GOLD label slot ---------------------------------------------------
# True gold = chart review / adjudication, or an established PheKB depression
# algorithm applied to notes. You supply gold_labels (subject_id, hadm_id,
# dep_gold in {0,1}) for a sampled subset; everything else stays silver-only.
# The r facet = {gold, silver} on the overlap; D-study answers how large the
# gold subset must be PER protected subgroup.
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

# ---- 4. save + sanity -----------------------------------------------------
saveRDS(cohort, file.path(out_dir, "mimic_depression_cohort.rds"))
cat("rows:", nrow(cohort), " silver+:", sum(cohort$dep_silver), "\n")
print(table(cohort$race_grp, cohort$gender))
print(prop.table(table(cohort$dep_silver)))
cat("Saved to", normalizePath(out_dir), "\n")
dbDisconnect(con)
