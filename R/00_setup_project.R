# 00_setup_project.R
# Run ONCE from inside Documents/research/fairness-gtheory/ (create that
# folder first, open it as the working dir / RStudio project, then source
# this). Safe to re-run: it never overwrites existing files.

root <- getwd()
message("Scaffolding project in: ", root)

dirs <- c("R", "data/bios", "data/mimic", "data/ddi",
          "tex", "notes", "outputs")
for (d in dirs) dir.create(file.path(root, d),
                            recursive = TRUE, showWarnings = FALSE)

# ---- .gitignore : keep ALL data and build cruft out of version control ----
gi <- file.path(root, ".gitignore")
if (!file.exists(gi)) writeLines(c(
  "# Data is NEVER committed. MIMIC's DUA forbids redistribution; a pushed",
  "# CSV is a real compliance breach. Bios/DDI are restricted too. No",
  "# exceptions, including derived/cohort files.",
  "data/",
  "",
  "# R / RStudio",
  ".Rproj.user/", ".Rhistory", ".RData", ".Ruserdata", "*.Rproj",
  "",
  "# LaTeX build",
  "*.aux", "*.log", "*.out", "*.toc", "*.synctex.gz", "*.fls",
  "*.fdb_latexmk", "*.bbl", "*.blg",
  "",
  "# OS",
  ".DS_Store", "Thumbs.db"
), gi) else message(".gitignore exists — left as is.")

# ---- starter README -------------------------------------------------------
rm_path <- file.path(root, "README.md")
if (!file.exists(rm_path)) writeLines(c(
  "# Reliable fairness auditing via generalizability theory",
  "",
  "Reframes fairness-metric instability as a multivariate G-study; the",
  "disparity is a contrast whose dependability (Phi) drives a D-study for",
  "minimum labeled data per protected subgroup.",
  "",
  "## Run order",
  "1. `R/01_get_bios.R`  — runs now (Bios, no credential).",
  "2. `R/02_mimic_depression_cohort.R` — only after the PhysioNet DUA.",
  "3. `R/03_load_ddi.R`  — after accepting Stanford AIMI's agreement.",
  "",
  "## Hard rule",
  "Nothing under `data/` is ever committed (see .gitignore). MIMIC DUA.",
  "",
  "## Framing",
  "See `tex/phase0_framing_note.tex` for the core argument and the three-",
  "papers-as-special-cases table."
), rm_path) else message("README.md exists — left as is.")

cat("\nStructure ready. Now move the downloaded files:\n",
    " 01_get_bios.R, 02_mimic_depression_cohort.R, 03_load_ddi.R  -> R/\n",
    " phase0_framing_note.tex                                     -> tex/\n",
    "\nThen: git init  (the .gitignore is already protecting data/).\n", sep = "")
