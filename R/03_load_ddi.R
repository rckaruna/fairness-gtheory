# 03_load_ddi.R
# Diverse Dermatology Images (DDI), Stanford AIMI -- the open-access stand-in
# for the (non-existent as a dataset) "HEAL benchmarks". Skin tone is the
# protected facet here.
#
# THIS HAS NO DOWNLOAD STEP ON PURPOSE. DDI sits behind a Stanford AIMI
# click-through research agreement. You must register and accept it yourself
# (I will not accept data-use agreements on your behalf). After you download
# and unzip the release, point ddi_dir at it and this loads + tidies it.

need <- c("readr", "dplyr")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(readr); library(dplyr)

ddi_dir <- "data/ddi"   # folder where you unzipped the DDI release
meta    <- file.path(ddi_dir, "ddi_metadata.csv")  # adjust to released name
stopifnot(dir.exists(ddi_dir))
if (!file.exists(meta))
  stop("Metadata CSV not found. Set 'meta' to the filename in the release.")

ddi <- read_csv(meta, show_col_types = FALSE) |>
  rename_with(tolower) |>
  mutate(
    # DDI ships Fitzpatrick skin-tone groups (typically 12, 34, 56).
    skin_tone = factor(skin_tone),               # the protected facet (g)
    malignant = as.integer(malignant),           # outcome / label
    img_path  = file.path(ddi_dir, basename(.data[[grep("path|file",
                  names(read_csv(meta, n_max = 0, show_col_types = FALSE)),
                  value = TRUE)[1]]]))
  )

saveRDS(ddi, file.path(ddi_dir, "ddi.rds"))
cat("rows:", nrow(ddi), "\n")
print(table(ddi$skin_tone, ddi$malignant))
cat("Saved to", normalizePath(ddi_dir), "\n")
