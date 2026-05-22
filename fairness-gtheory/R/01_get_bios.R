# 01_get_bios.R
# Bias in Bios (De-Arteaga et al., 2019) -- the only data source in this
# project that can be pulled by a script without credentialing. MIT licensed,
# hosted as Hugging Face dataset LabHC/bias_in_bios.
#
# Strategy: query the stable datasets-server parquet API (not hand-coded file
# URLs, so it keeps working if the backend re-shards), download each split,
# read with arrow, decode the integer codes, verify counts, save.

# ---- dependencies ---------------------------------------------------------
need <- c("jsonlite", "arrow")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)   # arrow may take a few minutes
library(jsonlite)
library(arrow)

# A few scraped bios carry a stray NUL byte. Arrow aborts the R conversion
# unless told to strip them. This drops only the NUL byte and affects a tiny
# number of records.
options(arrow.skip_nul = TRUE)

# ---- config ---------------------------------------------------------------
dataset   <- "LabHC/bias_in_bios"
config    <- "default"
out_dir   <- "data/bios"
raw_dir   <- file.path(out_dir, "raw_parquet")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

# Standard alphabetical De-Arteaga 28-occupation ordering (index 0..27).
profession_levels <- c(
  "accountant","architect","attorney","chiropractor","comedian","composer",
  "dentist","dietitian","dj","filmmaker","interior_designer","journalist",
  "model","nurse","painter","paralegal","pastor","personal_trainer",
  "photographer","physician","poet","professor","psychologist","rapper",
  "software_engineer","surgeon","teacher","yoga_teacher"
)
gender_levels <- c("male", "female")  # 0 = male, 1 = female

# ---- 1. discover parquet files via the datasets-server API ----------------
api <- sprintf("https://datasets-server.huggingface.co/parquet?dataset=%s",
               utils::URLencode(dataset, reserved = TRUE))
message("Querying parquet manifest: ", api)
manifest <- jsonlite::fromJSON(api)

files <- manifest$parquet_files
files <- files[files$config == config, , drop = FALSE]
if (!nrow(files)) stop("No parquet files found for config '", config, "'.")
files <- files[order(files$split, files$filename), ]
message("Found ", nrow(files), " parquet file(s) across splits: ",
        paste(sort(unique(files$split)), collapse = ", "))

# ---- 2. download (skip if already present, size-checked) ------------------
local_paths <- character(nrow(files))
for (i in seq_len(nrow(files))) {
  split <- files$split[i]
  fn    <- sprintf("%s-%s", split, basename(files$filename[i]))
  dest  <- file.path(raw_dir, fn)
  local_paths[i] <- dest
  if (file.exists(dest) && file.info(dest)$size == files$size[i]) {
    message("  cached: ", fn); next
  }
  message("  downloading ", fn, " (",
          format(structure(files$size[i], class = "object_size"),
                 units = "auto"), ")")
  utils::download.file(files$url[i], dest, mode = "wb", quiet = TRUE)
}

# ---- 3. read and combine per split, decode codes -------------------------
read_split <- function(split) {
  options(arrow.skip_nul = TRUE)   # active at conversion time
  ps  <- local_paths[files$split == split]
  tbl <- do.call(rbind, lapply(ps, function(p) as.data.frame(read_parquet(p))))
  tbl$split      <- split
  tbl$profession <- factor(tbl$profession, levels = 0:27,
                           labels = profession_levels)
  tbl$gender     <- factor(tbl$gender, levels = 0:1, labels = gender_levels)
  tbl
}
splits <- sort(unique(files$split))
bios   <- do.call(rbind, lapply(splits, read_split))
rownames(bios) <- NULL

# ---- 4. save (rds for R work, parquet for portability, manifest) ---------
saveRDS(bios, file.path(out_dir, "bios.rds"))
write_parquet(bios, file.path(out_dir, "bios.parquet"))
writeLines(
  c(sprintf("dataset: %s @ %s", dataset, format(Sys.time(), tz = "UTC")),
    sprintf("rows: %d", nrow(bios)),
    sprintf("files: %s", paste(basename(local_paths), collapse = ", "))),
  file.path(out_dir, "MANIFEST.txt")
)

# ---- 5. verification ----------------------------------------------------
# Expected split sizes: train ~257k, test ~99.1k, dev ~39.6k.
cat("\n--- verification ---\n")
print(table(bios$split))
cat("\nProtected facet (gender) x a few professions:\n")
print(addmargins(table(bios$gender,
                        bios$profession)[, c("nurse","surgeon","professor")]))
stopifnot(nlevels(bios$profession) == 28,
          nlevels(bios$gender) == 2,
          nrow(bios) > 3.5e5)
cat("\nOK. Saved to", normalizePath(out_dir), "\n")
