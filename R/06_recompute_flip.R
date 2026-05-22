# 06_recompute_flip.R
# Fixes the flip-probability error in 05. No refit -- this only re-derives a
# column from the saved per-profession table.
#
# The bug: 05 computed Phi((tau-g)/s) + Phi(-(tau+g)/s) with a single pooled
# sigma_E and never switched on the verdict. That returns ~ (1 - flip) for the
# common case, so the reported numbers were inverted. It also used one pooled
# SD for every profession, which understates error for thin cells.
#
# Correct definition. Verdict = FAIL if |gap| > tau else PASS. A re-audit
# draws ghat ~ N(m, s^2), m = signed mean gap, s = that profession's own
# single-audit SD (gap_sd_emp, model-free). Then:
#   PASS verdict (|m| <= tau): flip = P(|ghat| > tau)
#   FAIL verdict (|m|  > tau): flip = P(|ghat| <= tau)

library(data.table); library(ggplot2)

find_root <- function() {
  d <- normalizePath(getwd())
  ok <- function(p) dir.exists(file.path(p, ".git")) ||
    length(list.files(p, "\\.Rproj$")) > 0 ||
    file.exists(file.path(p, ".here")) ||
    (dir.exists(file.path(p, "R")) && dir.exists(file.path(p, "data")))
  while (!ok(d) && dirname(d) != d) d <- dirname(d)
  if (ok(d)) d else normalizePath(getwd())
}
root <- find_root()

# flip_prob now comes from the tested library.
source(file.path(root, "R", "lib_gstudy.R"))

# Be robust to the data living under either <root>/outputs or <root>/R/outputs
cand <- c(file.path(root, "outputs", "dstudy_per_profession.csv"),
          file.path(root, "R", "outputs", "dstudy_per_profession.csv"))
src  <- cand[file.exists(cand)][1]
if (is.na(src)) stop("dstudy_per_profession.csv not found in outputs/.")
out_dir <- dirname(src)
PF <- fread(src)

tau <- 0.05
PF[, g := abs(gap_mean)]                        # kept for CSV schema parity
PF[, s := gap_sd_emp]                           # per-profession single-audit SD
# Tested lib flip_prob. Same case-split formula and clamp as before; it also
# maps NA / s<=0 to 0. No such rows occur in this run (the summary's max_flip
# and n_unstable are finite integers), so output is bit-identical here while
# being robust on an edge that did not arise.
PF[, flip := flip_prob(gap_mean, gap_sd_emp, tau)]

fwrite(PF, file.path(out_dir, "dstudy_per_profession_fixed.csv"))

# Where does instability actually live? It concentrates where |gap| ~ tau.
cat("\n--- corrected verdict-flip, focus professions ---\n")
print(PF[profession %in% c("professor","surgeon","nurse"),
         .(profession, n_train, gap_mean = round(gap_mean,4),
           s = round(s,4), flip = round(flip,4))][order(profession, n_train)])

cat("\n--- the genuinely unstable cases (flip > 0.10 at any n) ---\n")
unst <- PF[flip > 0.10, .(profession, n_train,
            gap_mean = round(gap_mean,4), s = round(s,4),
            flip = round(flip,3))][order(-flip)]
print(if (nrow(unst)) unst else "none -- every profession's verdict is stable")

# Corrected headline: max verdict-flip across professions, vs training size.
summ <- PF[, .(max_flip = max(flip),
               n_unstable = sum(flip > 0.10)), by = n_train][order(n_train)]
fwrite(summ, file.path(out_dir, "dstudy_flip_summary_fixed.csv"))
cat("\n--- corrected D-study summary ---\n"); print(summ)

fig <- ggplot(PF, aes(factor(n_train), flip)) +
  geom_boxplot(outlier.size = 0.6) +
  geom_hline(yintercept = 0.10, linetype = 2) +
  labs(x = "training instances", y = "P(verdict reverses on re-audit)",
       title = "Corrected: per-profession audit verdict instability",
       subtitle = "Bios; dashed line = 10% flip. Instability concentrates near |gap| = tau") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "dstudy_flip_fixed.png"), fig,
       width = 7, height = 4.5, dpi = 150)
cat("\nSaved corrected outputs to", out_dir, "\n")
