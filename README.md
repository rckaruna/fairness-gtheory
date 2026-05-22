# Reliable fairness auditing via generalizability theory

Reframes fairness-metric instability as a multivariate G-study; the
disparity is a contrast whose dependability (Phi) drives a D-study for
minimum labeled data per protected subgroup.

## Run order
1. `R/01_get_bios.R`  — runs now (Bios, no credential).
2. `R/02_mimic_depression_cohort.R` — only after the PhysioNet DUA.
3. `R/03_load_ddi.R`  — after accepting Stanford AIMI's agreement.

## Hard rule
Nothing under `data/` is ever committed (see .gitignore). MIMIC DUA.

## Framing
See `tex/phase0_framing_note.tex` for the core argument and the three-
papers-as-special-cases table.
