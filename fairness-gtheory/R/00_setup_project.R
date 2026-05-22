# 00_setup_project.R
# One-time bootstrap: creates the directory layout used by 01--07. Safe to
# re-run; it never overwrites existing files. Source this from the project
# root (the directory containing the .Rproj or .here marker).

root <- getwd()
message("Scaffolding project in: ", root)

dirs <- c("R", "data/bios", "data/mimic", "data/ddi",
          "tex", "notes", "outputs")
for (d in dirs) dir.create(file.path(root, d),
                            recursive = TRUE, showWarnings = FALSE)

cat("\nStructure ready. The repository ships with a populated .gitignore and\n",
    "README.md; this script only ensures the data/, outputs/, tex/, notes/\n",
    "directories exist before the analysis scripts are run.\n", sep = "")
