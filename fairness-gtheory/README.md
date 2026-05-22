# Reliable fairness auditing via multivariate generalizability theory

Companion repository to the paper *"Decomposing the uncertainty of AI fairness
audits: a multivariate generalizability framework"* (R. C. Karunanayaka,
RSS: Data Science and Artificial Intelligence, 2026).

## What this code does

This repository contains the R implementation, regression test suite, and
synthetic-validation harness that produce every result reported in the paper.
The library implements:

- A multivariate variance-components estimator (`mv_varcomp_2way`) by exact
  method of moments for balanced two-way designs.
- The contrast quadratic form `c' Sigma c` that the paper's central identity
  turns on (`contrast_qform`).
- The single-audit disparity error and dependability (`disparity_sigma2E`,
  `disparity_Phi`).
- The closed-form Neyman allocation for per-subgroup labelled-data targets
  (`optimal_alloc`).
- The verdict-flip probability of an audit decision under a re-audit
  (`flip_prob`).

All paper-relevant functions live in `R/lib_gstudy.R`; the analysis scripts
source the library, so the code producing the figures is the code under
test.

## Repository structure

```
fairness-gtheory/
  R/
    lib_gstudy.R           # tested library (sourced by 04, 05, 06, 07)
    00_setup_project.R     # one-time directory bootstrap
    01_get_bios.R          # downloads Bias-in-Bios from Hugging Face
    02_mimic_depression_cohort.R   # gated: requires PhysioNet DUA
    03_load_ddi.R          # gated: requires Stanford AIMI agreement
    04_bios_gstudy.R       # G-study on Bios (variance decomposition)
    05_bios_dstudy.R       # D-study sweep over training sizes
    06_recompute_flip.R    # per-profession verdict-flip table
    07_phase2_synthetic.R  # synthetic validation of the multivariate machinery
  tests/testthat/          # regression suite (testthat); covers every lib fn
  outputs/                 # reproducibility artefacts for the paper figures
  data/                    # gitignored; not redistributed (see Data section)
  run_tests.R              # source from project root to run all tests
  .gitignore
  .here                    # sentinel for find_root()
  LICENSE                  # MIT for code
  CITATION.cff
  README.md
```

## Run order

Open the project root in RStudio (the `.here` sentinel marks the root) and
source scripts from there.

1. **Bootstrap** (only needed on a fresh clone with no data/ directory):
   ```r
   source("R/00_setup_project.R")
   ```

2. **Bias-in-Bios** (no credential needed):
   ```r
   source("R/01_get_bios.R")        # ~5 minutes on a fast connection
   source("R/04_bios_gstudy.R")     # G-study at n_train = 15000
   source("R/05_bios_dstudy.R")     # D-study sweep across n_train
   source("R/06_recompute_flip.R")  # per-profession verdict-flip table
   ```

3. **Synthetic validation** (no data dependency, runs immediately):
   ```r
   source("R/07_phase2_synthetic.R")
   ```

4. **Regression tests** (no data dependency):
   ```r
   source("run_tests.R")
   ```

5. **MIMIC and DDI** (gated):
   - `02_mimic_depression_cohort.R` runs only after the PhysioNet MIMIC-IV
     Data Use Agreement is signed and a PhysioNet account is linked to a
     Google Cloud project for BigQuery access.
   - `03_load_ddi.R` runs only after the Stanford AIMI click-through
     research agreement is accepted and the DDI release is downloaded.

   The clinical demonstration referred to in the paper as "future work"
   uses these scripts; they are included for transparency but not required
   to reproduce the paper.

## Dependencies

R version 4.2.0 or later. Required CRAN packages (each script installs its
own dependencies on first run):

- Core library: base R only.
- Bios analysis: `data.table`, `text2vec`, `glmnet`, `Matrix`, `lme4`,
  `ggplot2`, `jsonlite`, `arrow`.
- Tests: `testthat`.
- MIMIC (optional): `bigrquery`, `DBI`, `dplyr`.
- DDI (optional): `readr`, `dplyr`.

The synthetic validation in `07_phase2_synthetic.R` runs on base R alone.

## Reproducing the paper figures

The CSV and PNG artefacts in `outputs/` are committed for transparency. To
regenerate them from a clean clone:

```r
source("R/01_get_bios.R")        # populates data/bios/
source("R/04_bios_gstudy.R")     # writes bios_varcomp_gap.csv, bios_varcomp_tpr.csv
source("R/05_bios_dstudy.R")     # writes dstudy_summary.csv, dstudy_per_profession.csv
source("R/06_recompute_flip.R")  # writes dstudy_per_profession_fixed.csv
source("R/07_phase2_synthetic.R")  # writes phase2_synth_validation.csv
```

Figure 1 in the paper is built from `dstudy_summary.csv` and the verdict-flip
columns of `dstudy_per_profession_fixed.csv`. Figure 2 is built from
`phase2_synth_validation.csv`.

## Data

- **Bias-in-Bios** (De-Arteaga et al., 2019) is MIT-licensed and is pulled
  automatically by `01_get_bios.R` from Hugging Face. The raw parquet files
  it caches under `data/bios/raw_parquet/` are not redistributed here.
- **MIMIC-IV** is restricted by the PhysioNet DUA; nothing derived from
  MIMIC is or will be committed to this repository.
- **DDI** (Diverse Dermatology Images) is restricted by the Stanford AIMI
  research agreement; nothing derived from DDI is or will be committed.

The `data/` directory is gitignored as a hard rule, with no exceptions for
derived or cohort files.

## Tests

The regression suite at `tests/testthat/` covers every function in
`lib_gstudy.R`, including:

- `test-mv-qform.R`: guards the central identity
  `c' Sigma c = Var(between-group difference)` against non-symmetric
  inputs, dimension mismatches, and known common-/differential-mode cases.
- `test-mv-varcomp.R`: recovery of known `Sigma_q`, `Sigma_f`, `Sigma_e`
  from synthetic balanced two-way data.
- `test-alloc.R`: Cauchy-Schwarz optimality of `optimal_alloc`.
- `test-flip.R`: edge cases for `flip_prob`.
- `test-fit-contract.R`: TF-IDF transform-only invariance (guards against
  IDF drift across resamples).
- `test-gap-cell.R`, `test-clean-text.R`, `test-find-root.R`,
  `test-varcomp.R`, `test-fit-contract.R`: per-function unit tests.

Run with `source("run_tests.R")` from the project root.

## Citation

If you use this code, please cite the paper:

```bibtex
@article{karunanayaka2026,
  author  = {Karunanayaka, R. C.},
  title   = {Decomposing the uncertainty of {AI} fairness audits:
             a multivariate generalizability framework},
  journal = {RSS: Data Science and Artificial Intelligence},
  year    = {2026},
  note    = {to appear}
}
```

See also `CITATION.cff` for a machine-readable citation.

## License

The code in this repository is released under the MIT License; see
`LICENSE`. The Bias-in-Bios dataset (downloaded by `01_get_bios.R` and not
included here) is MIT-licensed by its authors. MIMIC and DDI data are
governed by their respective use agreements and are not redistributed.

## Contact

R. C. Karunanayaka, Department of Mathematics and Statistics, University of
the Fraser Valley. `ruwan.karunanayaka@ufv.ca`
