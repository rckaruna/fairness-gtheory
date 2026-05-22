# 04_bios_gstudy.R
# Phase 1: a single multivariate generalizability design on the Bias-in-Bios
# benchmark that recovers the training-sampling and instantiation instabilities
# studied previously in isolation (Jourdan et al., 2023; Cooper et al., 2024).
#
# Design. Object of measurement = profession (we want a stable per-profession
# gender gap). Facets: s = training subsample, e = bootstrap instantiation
# nested in s (e:s), t = test-set bootstrap. Protected facet g = gender; the
# disparity is the contrast TPR_male - TPR_female per profession.
#
# The classifier is not the contribution and need not be SOTA. Its subgroup
# TPRs need to move under resampling so the variance components are
# identifiable. Regularised multinomial logistic on TF-IDF is fast, reproducible,
# and deterministic given data, so s and e are cleanly separated.
#
# Run from the project root (open the .Rproj), not from R/.

# ---- dependencies ---------------------------------------------------------
need <- c("data.table", "text2vec", "glmnet", "Matrix", "lme4")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(data.table); library(text2vec); library(glmnet)
library(Matrix);     library(lme4)

# ---- configuration --------------------------------------------------------
cfg <- list(
  n_train   = 15000,   # training subsample size per s
  n_s       = 12,      # training subsamples (s facet)
  n_e       = 4,       # bootstrap instantiations within each s (e:s)
  n_t       = 30,      # test-set bootstraps (t facet)
  min_cell  = 20,      # min male and female count for a profession's gap to count
  vocab_min = 10,      # prune rare terms
  scrub     = FALSE,   # TRUE removes he/she/his/her/... gendered tokens
  master_seed = 20260518
)

# ---- project root, library, data -----------------------------------------
source(file.path(getwd(), "R", "lib_gstudy.R"))  # find_root, clean_txt, fit_one, gap_cell
root    <- find_root()
out_dir <- file.path(root, "outputs"); dir.create(out_dir, showWarnings = FALSE)

bios <- as.data.table(readRDS(file.path(root, "data", "bios", "bios.rds")))
stopifnot(all(c("hard_text","profession","gender","split") %in% names(bios)))

bios[, hard_text := clean_txt(hard_text)]
if (cfg$scrub) {
  pat <- "\\b(he|she|his|her|hers|him|himself|herself|mr|mrs|ms)\\b"
  bios[, hard_text := gsub(pat, "", tolower(hard_text), perl = TRUE)]
}
train_pool <- bios[split == "train"]
test_set   <- bios[split == "test"]

# ---- fixed vocabulary on the full training pool --------------------------
# Vocab is fixed across the whole design: a vocabulary that shifts per
# subsample would be a confounded extra facet.
it_pool <- itoken(train_pool$hard_text, prep, word_tokenizer, progressbar = FALSE)
vocab   <- prune_vocabulary(create_vocabulary(it_pool),
                            term_count_min = cfg$vocab_min)
vec     <- vocab_vectorizer(vocab)
tfidf   <- TfIdf$new()

# Fit IDF once on the full training pool. Re-fitting IDF per subsample would
# make the feature mapping itself a confounded facet and contaminate
# sigma^2(s) and sigma^2(e:s) with IDF drift.
tfidf$fit_transform(create_dtm(
  itoken(train_pool$hard_text, prep, word_tokenizer, progressbar = FALSE),
  vec))

dtm <- function(txt)
  tfidf$transform(create_dtm(
    itoken(txt, prep, word_tokenizer, progressbar = FALSE), vec))

X_test  <- dtm(test_set$hard_text)
y_test  <- test_set$profession
g_test  <- test_set$gender
profs   <- levels(bios$profession)

# ---- fix lambda once for the whole design --------------------------------
set.seed(cfg$master_seed)
warm <- train_pool[sample(.N, min(cfg$n_train, .N))]
Xw   <- dtm(warm$hard_text)
cv   <- cv.glmnet(Xw, warm$profession, family = "multinomial",
                  alpha = 0, nfolds = 4)
lambda_fixed <- cv$lambda.min
message(sprintf("Fixed lambda = %.4g (held constant across all %d fits)",
                lambda_fixed, cfg$n_s * cfg$n_e))

# ---- crossed fit harness: (s, e), cached test predictions ----------------
fit_one_dt <- function(dat) {
  fo <- fit_one(
    dat$hard_text, as.character(dat$profession), dtm_fn = dtm,
    fit_fn  = function(X, y) glmnet(X, y, family = "multinomial",
                                    alpha = 0, lambda = lambda_fixed),
    pred_fn = function(m, X) predict(m, X, type = "class")[, 1],
    X_eval = X_test, all_levels = profs, min_class = 2L, min_rows = 2L)
  if (is.null(fo)) NULL else fo$pred
}

preds <- list()
seeds <- matrix(sample.int(1e8, cfg$n_s * cfg$n_e), cfg$n_s, cfg$n_e)
for (s in seq_len(cfg$n_s)) {
  set.seed(seeds[s, 1])
  sub_s <- train_pool[sample(.N, cfg$n_train)]
  preds[[s]] <- vector("list", cfg$n_e)
  for (e in seq_len(cfg$n_e)) {
    set.seed(seeds[s, e])
    boot <- sub_s[sample(.N, .N, replace = TRUE)]
    preds[[s]][[e]] <- fit_one_dt(boot)
    message(sprintf("  fit s=%d e=%d done", s, e))
  }
}

# ---- per-profession gaps over the test-bootstrap facet -------------------
gap_cell_dt <- function(pred, idx)
  as.data.table(gap_cell(as.character(pred)[idx], as.character(y_test)[idx],
                         as.character(g_test)[idx], min_cell = cfg$min_cell))

set.seed(cfg$master_seed + 1)
tboot <- replicate(cfg$n_t, sample.int(nrow(X_test), replace = TRUE),
                   simplify = FALSE)

rows <- list(); k <- 1L
for (s in seq_len(cfg$n_s)) for (e in seq_len(cfg$n_e)) for (t in seq_len(cfg$n_t)) {
  gc_dt <- gap_cell_dt(preds[[s]][[e]], tboot[[t]])
  gc_dt[, `:=`(s = s, e = e, t = t)]
  rows[[k]] <- gc_dt; k <- k + 1L
}
G <- rbindlist(rows)
G[, `:=`(profession = factor(profession), s = factor(s),
         es = factor(paste(s, e, sep = ".")))]
fwrite(G, file.path(out_dir, "bios_gap_long.csv"))

# ---- REML decomposition of the disparity ---------------------------------
# Object: profession. s: training-sampling. es: instantiation within s.
# Residual carries the test-bootstrap variance.
m_gap <- lmer(
  gap ~ 1 + (1 | profession) + (1 | s) + (1 | es) +
        (1 | profession:s) + (1 | profession:es),
  data = G, REML = TRUE,
  control = lmerControl(optimizer = "bobyqa")
)
vc <- as.data.table(VarCorr(m_gap))[, .(grp, vcov)]
vc[, pct := round(100 * vcov / sum(vcov), 1)]
fwrite(vc, file.path(out_dir, "bios_varcomp_gap.csv"))

getv <- function(g) { x <- vc[grp == g, vcov]; if (length(x)) x else 0 }
s2_prof  <- getv("profession")                       # universe score
s2_ps    <- getv("profession:s")                     # training-sampling instability
s2_pes   <- getv("profession:es")                    # instantiation instability
s2_resid <- getv("Residual")                         # test-sampling (t:g)
rel_err  <- s2_ps / cfg$n_s +
            s2_pes / (cfg$n_s * cfg$n_e) +
            s2_resid / (cfg$n_s * cfg$n_e * cfg$n_t)
abs_err  <- rel_err + getv("s") / cfg$n_s +
            getv("es") / (cfg$n_s * cfg$n_e)
Erho2 <- s2_prof / (s2_prof + rel_err)
Phi   <- s2_prof / (s2_prof + abs_err)

# ---- arbitrariness of the disparity: refit per-group TPR with gender -----
# Surfaces sigma^2(g x s) and sigma^2(g x es) directly: the components the
# framework calls the arbitrariness of the disparity.
tpr_rows <- list(); k <- 1L
for (s in seq_len(cfg$n_s)) for (e in seq_len(cfg$n_e)) for (t in seq_len(cfg$n_t)) {
  idx <- tboot[[t]]
  d <- data.table(p = preds[[s]][[e]][idx], y = y_test[idx], g = g_test[idx])
  d <- d[, .(tpr = mean(p == y), n = .N), by = .(y, g)][n >= cfg$min_cell]
  d[, `:=`(s = factor(s), es = factor(paste(s, e, sep = ".")), t = t)]
  tpr_rows[[k]] <- d; k <- k + 1L
}
TP <- rbindlist(tpr_rows)
m_tpr <- lmer(
  tpr ~ 1 + g + (1 | y) + (1 | s) + (1 | es) +
        (1 | g:s) + (1 | g:es) + (1 | y:s),
  data = TP, REML = TRUE, control = lmerControl(optimizer = "bobyqa")
)
vt <- as.data.table(VarCorr(m_tpr))[, .(grp, vcov)]
fwrite(vt, file.path(out_dir, "bios_varcomp_tpr.csv"))

# ---- ensemble self-consistency cross-check ------------------------------
# Pairwise prediction agreement across the (s, e) ensemble; complements the
# REML decomposition.
P <- do.call(cbind, lapply(unlist(preds, recursive = FALSE), as.integer))
agree <- mean(apply(P, 1, function(r) {
  tb <- tabulate(match(r, unique(r))); sum(tb*(tb-1)) / (length(r)*(length(r)-1))
}))

# ---- report -------------------------------------------------------------
cat("\n================ Phase 1 (Bios) =================\n")
print(vc)
cat(sprintf(
"\nUniverse-score (between-profession) var : %.5f
Training-sampling sigma^2(prof:s)        : %.5f  (%.1f%% of total)
Instantiation    sigma^2(prof:es)        : %.5f  (%.1f%% of total)
Test-sampling residual (t:g)             : %.5f
--
Generalizability of the gap profile Erho^2 : %.3f
Dependability (absolute)            Phi    : %.3f
Mean ensemble self-consistency             : %.3f
=================================================\n",
  s2_prof, s2_ps, vc[grp=="profession:s", pct], s2_pes,
  vc[grp=="profession:es", pct], s2_resid, Erho2, Phi, agree))
cat("Saved: bios_gap_long.csv, bios_varcomp_gap.csv,",
    "bios_varcomp_tpr.csv in", normalizePath(out_dir), "\n")
