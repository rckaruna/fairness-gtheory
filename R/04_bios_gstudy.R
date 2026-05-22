# 04_bios_gstudy.R
# Phase 1: reproduce Goethals-Calders (training-resample instability) and
# Cooper et al. (instantiation / self-consistency instability) INSIDE ONE
# generalizability design, on Bios, before MIMIC clears.
#
# Design. Object of measurement = profession (we want a stable per-profession
# gender gap). Facets: s = training subsample (Goethals-Calders), e = bootstrap
# instantiation within s (Cooper et al. predictive multiplicity, e nested in
# s), t = test-set bootstrap (the small-cell facet -- this is where the female-
# surgeon problem shows up). Protected facet g = gender, the gap is the
# contrast TPR_male - TPR_female per profession.
#
# The classifier is not the point and does not need to be SOTA. It needs its
# subgroup TPRs to MOVE under resampling so the variance components are real.
# Regularized multinomial logistic on TF-IDF is the standard fast reproducible
# choice and is deterministic given data, so s and e are cleanly separated:
# s = which sample of the world, e = bootstrap of that fixed sample.
#
# Run from the PROJECT ROOT (open the .Rproj), not from R/.

# ---- dependencies ---------------------------------------------------------
need <- c("data.table", "text2vec", "glmnet", "Matrix", "lme4")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(data.table); library(text2vec); library(glmnet)
library(Matrix);     library(lme4)

# ---- knobs (defaults finish on a laptop; scale n_s up toward G-C's 200+) --
cfg <- list(
  n_train   = 15000,   # subsample size per s -- "moderate n" is the G-C point
  n_s       = 12,      # training subsamples (sampling facet)
  n_e       = 4,       # bootstrap instantiations within each s (e:s)
  n_t       = 30,      # test-set bootstraps (t facet, small-cell variance)
  min_cell  = 20,      # min male & female count for a profession's gap to count
  vocab_min = 10,      # prune rare terms
  scrub     = FALSE,   # TRUE removes he/she/his/her/... (this HF release has
                       # no name column, so first-name scrub is not possible)
  master_seed = 20260518
)
# Resolve the project root by walking up to the .git / .Rproj marker, so
# paths are correct whether you source from the project root or from R/.
find_root <- function() {
  d <- normalizePath(getwd())
  is_root <- function(p)
    dir.exists(file.path(p, ".git")) ||
    length(list.files(p, "\\.Rproj$")) > 0 ||
    (dir.exists(file.path(p, "R")) && dir.exists(file.path(p, "data")))
  while (!is_root(d) && dirname(d) != d) d <- dirname(d)
  if (is_root(d)) d else normalizePath(getwd())
}
root    <- find_root()
out_dir <- file.path(root, "outputs"); dir.create(out_dir, showWarnings = FALSE)

# Canonical functions come from the tested library, so the code that produces
# the figures IS the code the test suite verifies. lib redefines find_root /
# clean_txt / prep with identical behaviour; gap_cell / fit_one are wrapped
# below to adapt the script's calling convention.
source(file.path(root, "R", "lib_gstudy.R"))

# ---- 0. load --------------------------------------------------------------
bios <- as.data.table(readRDS(file.path(root, "data", "bios", "bios.rds")))
stopifnot(all(c("hard_text","profession","gender","split") %in% names(bios)))

# clean_txt / prep now come from lib_gstudy.R (the ASCII-fold hardening,
# tested). Behaviour is byte-identical to the previous inline definitions.
bios[, hard_text := clean_txt(hard_text)]

if (cfg$scrub) {
  pat <- "\\b(he|she|his|her|hers|him|himself|herself|mr|mrs|ms)\\b"
  bios[, hard_text := gsub(pat, "", tolower(hard_text), perl = TRUE)]
}
train_pool <- bios[split == "train"]
test_set   <- bios[split == "test"]

# ---- 1. fixed vocabulary on the FULL train pool ---------------------------
# Vocab is fixed across the whole design on purpose: a vocabulary that shifts
# per subsample would be a confounded extra facet.
it_pool <- itoken(train_pool$hard_text, prep, word_tokenizer,
                   progressbar = FALSE)
vocab   <- prune_vocabulary(create_vocabulary(it_pool),
                            term_count_min = cfg$vocab_min)
vec     <- vocab_vectorizer(vocab)
tfidf   <- TfIdf$new()

# Fit the IDF ONCE on the full training pool -- same rationale as fixing the
# vocabulary and lambda. If IDF were re-fit per subsample the feature mapping
# would itself become a confounded facet and contaminate sigma^2(s) /
# sigma^2(es) with IDF drift. So fit here; every dtm() below is transform-only.
tfidf$fit_transform(create_dtm(
  itoken(train_pool$hard_text, prep, word_tokenizer, progressbar = FALSE),
  vec))

dtm <- function(txt)
  tfidf$transform(create_dtm(
    itoken(txt, prep, word_tokenizer, progressbar = FALSE), vec))

X_test  <- dtm(test_set$hard_text)            # built once, reused everywhere
y_test  <- test_set$profession
g_test  <- test_set$gender
profs   <- levels(bios$profession)

# ---- 2. one CV pass fixes lambda for the WHOLE design ---------------------
set.seed(cfg$master_seed)
warm <- train_pool[sample(.N, min(cfg$n_train, .N))]
Xw   <- dtm(warm$hard_text)
cv   <- cv.glmnet(Xw, warm$profession, family = "multinomial",
                  alpha = 0, nfolds = 4)
lambda_fixed <- cv$lambda.min
message(sprintf("Fixed lambda = %.4g (held constant across all %d fits)",
                lambda_fixed, cfg$n_s * cfg$n_e))

# ---- 3. the crossed harness: fit (s,e), cache test predictions ------------
# Uses the tested lib fit_one. The original 04 fitted ALL classes at one
# fixed lambda; at n_train=15000 every profession has >=2 obs in every
# bootstrap (else glmnet would have errored, which it did not), so
# min_class=2L keeps exactly the same class set and the injected single-
# lambda fit reproduces the original predictions bit-for-bit.
fit_one_dt <- function(dat) {
  fo <- fit_one(
    dat$hard_text, as.character(dat$profession), dtm_fn = dtm,
    fit_fn  = function(X, y) glmnet(X, y, family = "multinomial",
                                    alpha = 0, lambda = lambda_fixed),
    pred_fn = function(m, X) predict(m, X, type = "class")[, 1],
    X_eval = X_test, all_levels = profs, min_class = 2L, min_rows = 2L)
  if (is.null(fo)) NULL else fo$pred
}

preds <- list()                                  # preds[[s]][[e]] = factor
seeds <- matrix(sample.int(1e8, cfg$n_s * cfg$n_e), cfg$n_s, cfg$n_e)
for (s in seq_len(cfg$n_s)) {
  set.seed(seeds[s, 1])
  sub_s <- train_pool[sample(.N, cfg$n_train)]   # the s-th view of the world
  preds[[s]] <- vector("list", cfg$n_e)
  for (e in seq_len(cfg$n_e)) {
    set.seed(seeds[s, e])
    boot <- sub_s[sample(.N, .N, replace = TRUE)] # instantiation noise (e:s)
    preds[[s]][[e]] <- fit_one_dt(boot)
    message(sprintf("  fit s=%d e=%d done", s, e))
  }
}

# ---- 4. gaps over the t (test-bootstrap) facet ----------------------------
# Uses the tested lib gap_cell (same TPR_male - TPR_female, same min_cell
# filter, same profession set and gap values). lib returns profession+gap
# only, so bios_gap_long.csv no longer carries the unused n_M/n_F diagnostic
# columns. Every RESULT output (bios_varcomp_gap.csv, the Erho2/Phi printout)
# is unchanged: the lmer consumes only `gap`.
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

# ---- 5. REML decomposition of the DISPARITY -------------------------------
# Object = profession. s = sampling (Goethals-Calders). es = instantiation
# nested in s (Cooper). Residual carries the t (test-bootstrap) variance.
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
s2_prof  <- getv("profession")                       # universe score (want)
s2_ps    <- getv("profession:s")                     # G-C instability
s2_pes   <- getv("profession:es")                    # Cooper instability
s2_resid <- getv("Residual")                         # test-sampling (t:g)
rel_err  <- s2_ps / cfg$n_s +
            s2_pes / (cfg$n_s * cfg$n_e) +
            s2_resid / (cfg$n_s * cfg$n_e * cfg$n_t)
abs_err  <- rel_err + getv("s") / cfg$n_s +
            getv("es") / (cfg$n_s * cfg$n_e)
Erho2 <- s2_prof / (s2_prof + rel_err)
Phi   <- s2_prof / (s2_prof + abs_err)

# ---- 6. arbitrariness-of-the-disparity model (the framing-note term) ------
# Refit on per-group TPR with gender IN the model to surface sigma^2(g x s)
# and sigma^2(g x es) directly -- the components the note calls the
# arbitrariness of the disparity.
L <- melt(G, id.vars = c("profession","s","es","t"),
          measure.vars = c(),  # placeholder; build long TPR below
          variable.name = "drop")
# rebuild per-group TPR long from cached preds (cheap)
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

# ---- 7. Cooper self-consistency as a direct cross-check -------------------
# Pairwise prediction agreement across the ensemble of fitted models. The
# framing note claims self-consistency ~ 1 - normalized within-variance;
# this is the empirical handle on that identity.
P <- do.call(cbind, lapply(unlist(preds, recursive = FALSE), as.integer))
agree <- mean(apply(P, 1, function(r) {
  tb <- tabulate(match(r, unique(r))); sum(tb*(tb-1)) / (length(r)*(length(r)-1))
}))

# ---- 8. report -----------------------------------------------------------
cat("\n================ Phase 1 (Bios) =================\n")
print(vc)
cat(sprintf(
"\nUniverse-score (between-profession) var : %.5f
Goethals-Calders term  sigma^2(prof:s)  : %.5f  (%.1f%% of total)
Cooper term            sigma^2(prof:es) : %.5f  (%.1f%% of total)
Test-sampling residual (t:g)            : %.5f
--
Generalizability of the gap profile Erho^2 : %.3f
Dependability (absolute)            Phi    : %.3f
Mean ensemble self-consistency             : %.3f
=================================================\n",
  s2_prof, s2_ps, vc[grp=="profession:s", pct], s2_pes,
  vc[grp=="profession:es", pct], s2_resid, Erho2, Phi, agree))
cat("Saved: bios_gap_long.csv, bios_varcomp_gap.csv,",
    "bios_varcomp_tpr.csv in", normalizePath(out_dir), "\n")

# Reading it: if sigma^2(prof:s) and sigma^2(prof:es) are large relative to
# sigma^2(profession), the per-profession gap ranking is not reproducible
# across training draws / seeds -- that IS the Goethals-Calders / Cooper
# finding, now expressed as variance components in one design. sigma^2(g:s)
# in bios_varcomp_tpr.csv is the arbitrariness of the disparity.
