# 06_recompute_flip.R
# Computes per-profession verdict-flip probabilities at threshold tau, using
# each profession's own empirical single-audit SD rather than a pooled
# sigma_E. Reads the per-profession table from 05, applies the tested
# flip_prob from lib_gstudy.R, writes the corrected per-profession table,
# and renders the summary figure of verdict instability vs training size.
#
# Verdict = FAIL if |gap| > tau else PASS. A re-audit draws ghat ~ N(m, s^2)
# where m is the signed mean gap and s is that profession's single-audit SD.
# Then flip = P(re-audit reverses the verdict); see lib_gstudy::flip_prob.

library(data.table); library(ggplot2)

source(file.path(getwd(), "R", "lib_gstudy.R"))  # find_root, flip_prob
root <- find_root()

# Locate the per-profession CSV under outputs/.
cand <- c(file.path(root, "outputs", "dstudy_per_profession.csv"),
          file.path(root, "R", "outputs", "dstudy_per_profession.csv"))
src  <- cand[file.exists(cand)][1]
if (is.na(src)) stop("dstudy_per_profession.csv not found in outputs/.")
out_dir <- dirname(src)
PF <- fread(src)

tau <- 0.05
PF[, g := abs(gap_mean)]
PF[, s := gap_sd_emp]                           # per-profession single-audit SD
PF[, flip := flip_prob(gap_mean, gap_sd_emp, tau)]

fwrite(PF, file.path(out_dir, "dstudy_per_profession_fixed.csv"))

# Where instability concentrates: |gap| ~ tau.
cat("\n--- verdict-flip, focus professions ---\n")
print(PF[profession %in% c("professor","surgeon","nurse"),
         .(profession, n_train, gap_mean = round(gap_mean,4),
           s = round(s,4), flip = round(flip,4))][order(profession, n_train)])

cat("\n--- genuinely unstable cases (flip > 0.10 at any n) ---\n")
unst <- PF[flip > 0.10, .(profession, n_train,
            gap_mean = round(gap_mean,4), s = round(s,4),
            flip = round(flip,3))][order(-flip)]
print(if (nrow(unst)) unst else "none -- every profession's verdict is stable")

# Headline: max verdict-flip across professions, by training size.
summ <- PF[, .(max_flip = max(flip),
               n_unstable = sum(flip > 0.10)), by = n_train][order(n_train)]
fwrite(summ, file.path(out_dir, "dstudy_flip_summary_fixed.csv"))
cat("\n--- D-study summary ---\n"); print(summ)

fig <- ggplot(PF, aes(factor(n_train), flip)) +
  geom_boxplot(outlier.size = 0.6) +
  geom_hline(yintercept = 0.10, linetype = 2) +
  labs(x = "training instances", y = "P(verdict reverses on re-audit)",
       title = "Per-profession audit verdict instability",
       subtitle = "Bios; dashed line at 10% flip. Instability concentrates near |gap| = tau") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "dstudy_flip_fixed.png"), fig,
       width = 7, height = 4.5, dpi = 150)
cat("\nSaved outputs to", out_dir, "\n")
