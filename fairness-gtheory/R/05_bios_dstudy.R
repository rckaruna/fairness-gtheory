# 05_bios_dstudy.R
# The D-study. Answers the audit-relevant question: for a single audit
# (one training run, one seed, one test set), how unreliable is a given
# profession's gender gap, and how does that change as training size varies?
#
# Deliverables:
#   (1) per-profession single-audit gap SD,
#       sigma_E = sqrt(s^2(prof:s) + s^2(prof:es) + residual), divisors = 1.
#   (2) verdict-flip probability against a fairness threshold tau:
#       P(an independent re-audit reverses the |gap| > tau verdict).
#   (3) both as a function of n_train -- the decay curve is the headline figure.
#
# Design choices:
#   - Vocabulary, IDF, and lambda are frozen once on the full training pool,
#     outside the sweep. The sweep isolates the effect of training SIZE; re-
#     tuning the feature map or lambda per n_train would confound size with
#     feature-map drift. The practitioner-realistic variant (re-tune per n) is
#     a later robustness check, not this study.
#   - Object stays profession (random) so the components are identified, but
#     only the within-profession error terms at divisors = 1 are used; the
#     pooled profile Erho^2 is reported only as a caveated aside.
#   - min_cell lowered to 10 and cell coverage reported per n_train. Thin
#     cells are the subject; their dropping out at small n_train is itself a
#     finding, not a defect to hide.

need <- c("data.table","text2vec","glmnet","Matrix","lme4","ggplot2")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(data.table); library(text2vec); library(glmnet)
library(Matrix); library(lme4); library(ggplot2)

source(file.path(getwd(), "R", "lib_gstudy.R"))  # find_root, clean_txt, fit_one, gap_cell
root    <- find_root()
out_dir <- file.path(root, "outputs"); dir.create(out_dir, showWarnings = FALSE)

cfg <- list(
  n_grid   = c(500, 1000, 2000, 5000, 15000),  # the D-study sweep
  n_s      = 10,        # training subsamples per n_train
  n_e      = 3,         # instantiations within s (e:s)
  n_t      = 30,        # test bootstraps
  min_cell = 10,
  vocab_min   = 25,     # drop very rare terms (main memory lever)
  vocab_dpmax = 0.5,    # drop terms in >50% of docs
  vocab_max   = 30000,  # hard cap on feature count: bounds glmnet memory
  lambda_n    = 6000,   # subsample for lambda selection only
  lambda_path = 30,
  tau      = 0.05,      # fairness threshold: |TPR gap| > 0.05 is "fail"
  focus    = c("professor","surgeon","nurse"),
  master_seed = 20260518
)

# Modest memory ceiling on Unix sessions; not a substitute for the bounded
# feature footprint above.
if (.Platform$OS.type == "unix")
  try(mem.maxVSize(64 * 1024), silent = TRUE)   # 64 GiB, MiB units

# ---- load and clean ------------------------------------------------------
bios <- as.data.table(readRDS(file.path(root, "data", "bios", "bios.rds")))
bios[, hard_text := clean_txt(hard_text)]
train_pool <- bios[split == "train"]
test_set   <- bios[split == "test"]
profs <- levels(bios$profession)

# ---- freeze vocab, IDF, lambda once on the full pool --------------------
vocab <- prune_vocabulary(
  create_vocabulary(itoken(train_pool$hard_text, prep, word_tokenizer,
                           progressbar = FALSE)),
  term_count_min     = cfg$vocab_min,
  doc_proportion_max = cfg$vocab_dpmax,
  vocab_term_max     = cfg$vocab_max)
message(sprintf("Vocabulary: %d terms (capped at %d)",
                nrow(vocab), cfg$vocab_max))
vec   <- vocab_vectorizer(vocab)
tfidf <- TfIdf$new()
tfidf$fit_transform(create_dtm(
  itoken(train_pool$hard_text, prep, word_tokenizer, progressbar = FALSE), vec))
dtm <- function(txt)
  tfidf$transform(create_dtm(
    itoken(txt, prep, word_tokenizer, progressbar = FALSE), vec))

X_test <- dtm(test_set$hard_text)
y_test <- test_set$profession
g_test <- test_set$gender

set.seed(cfg$master_seed)
warm <- train_pool[sample(.N, cfg$lambda_n)]
lambda_fixed <- cv.glmnet(dtm(warm$hard_text), warm$profession,
                          family = "multinomial", alpha = 0,
                          nlambda = cfg$lambda_path, nfolds = 3)$lambda.min
message(sprintf("Frozen lambda = %.4g (held across the entire sweep)",
                lambda_fixed))

# ---- single design at given n_train -------------------------------------
fit_one_dt <- function(dat)
  fit_one(
    dat$hard_text, as.character(dat$profession), dtm_fn = dtm,
    fit_fn  = function(X, y) suppressWarnings(glmnet(
      X, y, family = "multinomial", alpha = 0,
      lambda = sort(unique(lambda_fixed * c(8, 4, 2, 1)),
                    decreasing = TRUE))),
    pred_fn = function(m, X) suppressWarnings(
      predict(m, X, s = lambda_fixed, type = "class")[, 1]),
    X_eval = X_test, all_levels = profs, min_class = 5L, min_rows = 50L)

gap_cell_dt <- function(pred, idx)
  as.data.table(gap_cell(as.character(pred)[idx], as.character(y_test)[idx],
                         as.character(g_test)[idx], min_cell = cfg$min_cell))

run_design <- function(n_train) {
  seeds <- matrix(sample.int(1e8, cfg$n_s * cfg$n_e), cfg$n_s, cfg$n_e)
  tboot <- replicate(cfg$n_t,
                     sample.int(nrow(X_test), replace = TRUE), simplify = FALSE)
  rows <- list(); k <- 1L
  for (s in seq_len(cfg$n_s)) {
    set.seed(seeds[s, 1]); sub_s <- train_pool[sample(.N, n_train)]
    for (e in seq_len(cfg$n_e)) {
      set.seed(seeds[s, e]); boot <- sub_s[sample(.N, .N, replace = TRUE)]
      fo <- fit_one_dt(boot)
      if (is.null(fo)) next                      # draw too class-starved to fit
      for (t in seq_len(cfg$n_t)) {
        g <- gap_cell_dt(fo$pred, tboot[[t]])
        g <- g[profession %in% fo$modeled]
        if (nrow(g)) { g[, `:=`(s = s, es = paste(s, e, sep = "."), t = t)]
                       rows[[k]] <- g; k <- k + 1L }
      }
    }
    message(sprintf("  n_train=%d  s=%d/%d done", n_train, s, cfg$n_s))
  }
  rbindlist(rows)
}

# ---- sweep --------------------------------------------------------------
set.seed(cfg$master_seed + 7)
res <- list(); pf <- list()
for (nt in cfg$n_grid) {
  G <- run_design(nt)

  # Designs that come back too sparse to model are themselves a finding
  # ("below this size the audit is not even possible"). Record as a row.
  if (nrow(G) < 50 || uniqueN(G$profession) < 3 || uniqueN(G$s) < 3) {
    message(sprintf("  n_train=%d: design too sparse to fit -- recorded as degenerate", nt))
    res[[as.character(nt)]] <- data.table(
      n_train = nt, coverage = if (nrow(G)) uniqueN(G$profession) else 0L,
      sigmaE = NA_real_, flip_professor = NA_real_,
      flip_surgeon = NA_real_, flip_nurse = NA_real_)
    next
  }
  G[, `:=`(profession = factor(profession), s = factor(s), es = factor(es))]

  # Variance components with profession as object; report only within-
  # profession error at divisors = 1.
  m <- lmer(gap ~ 1 + (1|profession) + (1|s) + (1|es) +
              (1|profession:s) + (1|profession:es),
            data = G, REML = TRUE, control = lmerControl(optimizer = "bobyqa"))
  sigmaE <- sigma_E_from_varcomp(as.data.table(VarCorr(m)))

  # Per-profession: mean gap, model-free single-audit SD across the design,
  # and verdict-flip probability against tau (normal approximation).
  ps <- G[, .(gap_mean = mean(gap), gap_sd_emp = sd(gap), n_obs = .N),
          by = profession]
  ps[, sigmaE := sigmaE]
  ps[, flip := pnorm(-(abs(gap_mean) - cfg$tau) / sigmaE) +
                pnorm(-(cfg$tau + abs(gap_mean)) / sigmaE)]
  ps[, n_train := nt]
  pf[[as.character(nt)]] <- ps

  res[[as.character(nt)]] <- data.table(
    n_train  = nt,
    coverage = uniqueN(G$profession),
    sigmaE   = sigmaE,
    flip_professor = ps[profession=="professor", flip][1],
    flip_surgeon   = ps[profession=="surgeon",   flip][1],
    flip_nurse     = ps[profession=="nurse",     flip][1])
}
R  <- rbindlist(res)
PF <- rbindlist(pf)
fwrite(R,  file.path(out_dir, "dstudy_summary.csv"))
fwrite(PF, file.path(out_dir, "dstudy_per_profession.csv"))

# ---- headline figure ----------------------------------------------------
fig <- ggplot(R, aes(n_train, sigmaE)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  scale_x_log10() +
  labs(x = "training instances (log scale)",
       y = expression("single-audit gap error  "*sigma[E]),
       title = "Reliability of a single fairness audit vs training size",
       subtitle = "Bios; one training run, one seed, one test set") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "dstudy_curve.png"), fig,
       width = 7, height = 4.5, dpi = 150)

# ---- report -------------------------------------------------------------
cat("\n================ D-study (Bios) =================\n")
print(R)
cat(sprintf(
"\nsigma_E is the SD of a single profession's measured gap across one-shot
audits, compared to the fairness threshold tau = %.2f. Where sigma_E is an
appreciable fraction of tau, a single audit's pass/fail verdict is unreliable.
'coverage' tracks how many professions clear the min_cell filter at each
n_train; professions dropping out at small n_train is the small-sample
failure made explicit.\n", cfg$tau))
cat("Saved: dstudy_summary.csv, dstudy_per_profession.csv, dstudy_curve.png in",
    out_dir, "\n")
