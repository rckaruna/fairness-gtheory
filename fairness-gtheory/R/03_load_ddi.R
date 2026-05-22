# 03_load_ddi.R
# Diverse Dermatology Images (DDI), Stanford AIMI -- an open-access dataset
# with Fitzpatrick skin-tone groups as the protected facet.
#
# Gated: DDI sits behind a Stanford AIMI click-through research agreement.
# Register and accept it through the AIMI portal, download and unzip the
# release, then point ddi_dir at it; this script then loads and tidies it.

need <- c("readr", "dplyr")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(readr); library(dplyr)

ddi_dir <- "data/ddi"
meta    <- file.path(ddi_dir, "ddi_metadata.csv")  # adjust to released name
stopifnot(dir.exists(ddi_dir))
if (!file.exists(meta))
  stop("Metadata CSV not found. Set 'meta' to the filename in the release.")

ddi <- read_csv(meta, show_col_types = FALSE) |>
  rename_with(tolower) |>
  mutate(
    # DDI ships Fitzpatrick skin-tone groups (typically 12, 34, 56).
    skin_tone = factor(skin_tone),
    malignant = as.integer(malignant),
    img_path  = file.path(ddi_dir, basename(.data[[grep("path|file",
                  names(read_csv(meta, n_max = 0, show_col_types = FALSE)),
                  value = TRUE)[1]]]))
  )

saveRDS(ddi, file.path(ddi_dir, "ddi.rds"))
cat("rows:", nrow(ddi), "\n")
print(table(ddi$skin_tone, ddi$malignant))
cat("Saved to", normalizePath(ddi_dir), "\n")
