# lib_gstudy.R
# Canonical pure functions for the fairness-G-theory pipeline. Both the
# analysis scripts (04/05/06) and the test suite source THIS file, so the
# logic that produces paper numbers exists in exactly one place. Migrating
# 04/05/06 to `source("R/lib_gstudy.R")` instead of redefining these inline
# is the intended follow-up; signatures are kept compatible for that.
#
# Design rule: everything here is pure and dependency-light. fit_one takes an
# injected transform function, so this module does not import text2vec/glmnet;
# the test helper supplies a tiny real one.

# ---- project root resolution ---------------------------------------------
find_root <- function(start = getwd()) {
  d <- normalizePath(start)
  ok <- function(p)
    dir.exists(file.path(p, ".git")) ||
    length(list.files(p, "\\.Rproj$")) > 0 ||
    file.exists(file.path(p, ".here")) ||
    (dir.exists(file.path(p, "R")) && dir.exists(file.path(p, "data")))
  while (!ok(d) && dirname(d) != d) d <- dirname(d)
  if (ok(d)) d else normalizePath(start)
}

# ---- text hardening -------------------------------------------------------
# Folds to ASCII: removes invalid UTF-8 byte sequences AND valid-but-
# pathological code points (e.g. U+FFFF noncharacters) that abort
# tolower()/utf8towcs. NOTE: embedded NUL bytes are handled UPSTREAM by
# options(arrow.skip_nul = TRUE) at the parquet read -- they never reach an
# R string, so they are deliberately out of scope here.
clean_txt <- function(x) {
  x <- iconv(enc2utf8(as.character(x)), "UTF-8", "ASCII", sub = "")
  x[is.na(x)] <- ""
  x
}
prep <- function(s) tolower(clean_txt(s))

# ---- verdict-flip probability (the unit that had the sign bug) ------------
# Verdict = FAIL if |gap| > tau else PASS. A re-audit draws ghat ~ N(m, s^2),
# m = signed mean gap, s = that profession's single-audit SD. flip is the
# probability the re-audit reverses the verdict. s <= 0 means no measurement
# error, so the verdict cannot flip (returns 0).
flip_prob <- function(gap_mean, s, tau) {
  m <- gap_mean
  out <- ifelse(
    abs(m) <= tau,
    (1 - pnorm((tau - m) / s)) + pnorm((-tau - m) / s),   # PASS -> FAIL
    pnorm((tau - m) / s) - pnorm((-tau - m) / s))          # FAIL -> PASS
  out[is.na(out) | s <= 0] <- 0
  pmin(pmax(out, 0), 1)
}

# ---- per-cell gap from predictions ---------------------------------------
# Returns one row per profession whose BOTH gender cells clear min_cell, with
# gap = TPR_male - TPR_female. Pure: takes vectors, no globals.
gap_cell <- function(pred, truth, gender, min_cell = 10,
                     male = "male", female = "female") {
  ok <- !is.na(pred) & !is.na(truth) & !is.na(gender)
  pred <- pred[ok]; truth <- truth[ok]; gender <- gender[ok]
  profs <- sort(unique(as.character(truth)))
  res <- lapply(profs, function(p) {
    is_p <- truth == p
    mm <- is_p & gender == male
    ff <- is_p & gender == female
    if (sum(mm) < min_cell || sum(ff) < min_cell) return(NULL)
    data.frame(profession = p,
               gap = mean(pred[mm] == p) - mean(pred[ff] == p),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}

# ---- single-audit error from a VarCorr-style table -----------------------
# v: data.frame/data.table with columns `grp`, `vcov` (as from
# as.data.frame(VarCorr(lmer_fit))). sigma_E pools the within-profession
# error; a missing component contributes 0.
sigma_E_from_varcomp <- function(v,
    parts = c("profession:s", "profession:es", "Residual")) {
  v <- as.data.frame(v)
  getv <- function(g) { x <- v$vcov[v$grp == g]; if (length(x)) sum(x) else 0 }
  tot <- sum(vapply(parts, getv, numeric(1)))
  if (tot < 0) stop("negative variance sum; check the model")
  sqrt(tot)
}

# ---- fit contract --------------------------------------------------------
# Parameterized fit_one. dtm_fn: function(character) -> feature matrix.
# fit_fn(X, y) -> model; pred_fn(model, X_eval) -> character predictions.
# Drops classes with < min_class rows IN THIS DRAW; returns NULL for a
# degenerate draw, else list(pred = factor over all_levels, modeled = kept).
fit_one <- function(dat_text, dat_class, dtm_fn, fit_fn, pred_fn, X_eval,
                    all_levels, min_class = 5, min_rows = 50) {
  tab  <- table(dat_class)
  keep <- names(tab)[tab >= min_class]
  idx  <- dat_class %in% keep
  if (length(unique(dat_class[idx])) < 2 || sum(idx) < min_rows) return(NULL)
  out <- tryCatch({
    m  <- fit_fn(dtm_fn(dat_text[idx]), droplevels(factor(dat_class[idx])))
    pr <- as.character(pred_fn(m, X_eval))
    factor(pr, levels = all_levels)
  }, error = function(e) NULL)
  if (is.null(out)) return(NULL)
  stopifnot(length(out) == nrow(X_eval))         # the contract, enforced
  list(pred = out, modeled = keep)
}

# ==========================================================================
# Phase 2: multivariate disparity machinery
# ==========================================================================

# Contrast quadratic form c' Sigma c. Sigma is G x G: a facet's cross-group
# covariance, or diag(per-group test variances). The paper's central identity
# -- c'Sigma c = Var(between-group difference) -- lives or dies on this, so it
# is deliberately the smallest, most-tested unit.
contrast_qform <- function(Sigma, cc) {
  Sigma <- as.matrix(Sigma)
  stopifnot(nrow(Sigma) == ncol(Sigma), length(cc) == nrow(Sigma))
  if (max(abs(Sigma - t(Sigma))) > 1e-8 * max(1, max(abs(Sigma))))
    stop("Sigma must be symmetric")
  as.numeric(crossprod(cc, Sigma %*% cc))
}

# Single-audit error variance of the disparity Delta = c' mu, assembled from
# the component covariance matrices and an allocation. comp$t is the VECTOR of
# per-group test variances (block-diagonal Sigma_{t:g}); every other component
# is a full G x G matrix. Encodes the Phase 2 sigma^2_E(Delta) formula exactly.
disparity_sigma2E <- function(comp, cc, alloc) {
  G  <- length(cc)
  qf <- function(M) contrast_qform(M, cc)
  s2 <- 0
  if (!is.null(comp$s))    s2 <- s2 + qf(comp$s)    / alloc$n_s
  if (!is.null(comp$es))   s2 <- s2 + qf(comp$es)   / (alloc$n_s * alloc$n_e)
  if (!is.null(comp$r))    s2 <- s2 + qf(comp$r)    / alloc$n_r
  if (!is.null(comp$qs))   s2 <- s2 + qf(comp$qs)   / alloc$n_s
  if (!is.null(comp$q_es)) s2 <- s2 + qf(comp$q_es) / (alloc$n_s * alloc$n_e)
  if (!is.null(comp$qr))   s2 <- s2 + qf(comp$qr)   / alloc$n_r
  nt <- alloc$n_t; if (length(nt) == 1L) nt <- rep(nt, G)   # per-group test n
  nz <- cc != 0                       # zero-weight groups: skip (avoid 0/0)
  s2 + sum((cc[nz]^2 * comp$t[nz]) / nt[nz])  # block-diagonal test term
}

disparity_Phi <- function(comp, cc, alloc, Sigma_q) {
  sT <- contrast_qform(Sigma_q, cc)
  sT / (sT + disparity_sigma2E(comp, cc, alloc))
}

# Closed-form Neyman allocation: minimise sum_g c_g^2 sigma_{t,g}^2 / n_g
# subject to sum_g kappa_g n_g = B. Optimum n*_g proportional to
# |c_g| sigma_{t,g} / sqrt(kappa_g); achieved error equals the Cauchy-Schwarz
# lower bound (sum_g |c_g| sigma_{t,g} sqrt(kappa_g))^2 / B.
optimal_alloc <- function(sigma_t, cc, kappa = rep(1, length(cc)), B) {
  stopifnot(length(sigma_t) == length(cc), length(kappa) == length(cc),
            all(sigma_t >= 0), all(kappa > 0), B > 0)
  w     <- abs(cc) * sigma_t
  denom <- sum(w * sqrt(kappa))
  if (denom == 0) stop("degenerate: contrast puts no weight on any group")
  n   <- B * w / (sqrt(kappa) * denom)
  pos <- n > 0
  list(n_t        = n,
       achieved   = sum((cc^2 * sigma_t^2)[pos] / n[pos]),
       bound      = denom^2 / B,
       budget_used = sum(kappa * n))
}

# Balanced single-rep two-way multivariate variance components (exact MoM /
# SSCP-EMS, Brennan Ch.9-10 in matrix form). Y: N x G; q,f index vectors with
# exactly one row per (q,f) cell. This is the VALIDATED core the synthetic
# harness checks. The unbalanced multi-facet REML/Bayesian estimator for the
# real EHR cohort is a scoped Phase 2 extension -- not implemented here, and
# deliberately not pretended to be.
mv_varcomp_2way <- function(Y, q, f, nearest_pd = FALSE) {
  Y <- as.matrix(Y); q <- factor(q); f <- factor(f)
  Q <- nlevels(q); F <- nlevels(f); G <- ncol(Y)
  if (nrow(Y) != Q * F || any(table(q, f) != 1))
    stop("expected a balanced single-rep two-way design (one row per q x f)")
  gm <- colMeans(Y)
  mq <- t(sapply(split(as.data.frame(Y), q), colMeans))   # Q x G, level order
  mf <- t(sapply(split(as.data.frame(Y), f), colMeans))   # F x G, level order
  sscp <- function(M, w) { Mc <- sweep(M, 2, gm); w * crossprod(Mc) }
  SS_q <- sscp(mq, F); SS_f <- sscp(mf, Q)
  fit  <- mq[as.integer(q), ] + mf[as.integer(f), ] -
          matrix(gm, nrow(Y), G, byrow = TRUE)
  SS_e <- crossprod(Y - fit)
  M_q <- SS_q / (Q - 1); M_f <- SS_f / (F - 1)
  M_e <- SS_e / ((Q - 1) * (F - 1))
  Sig_e <- M_e
  Sig_q <- (M_q - M_e) / F
  Sig_f <- (M_f - M_e) / Q
  pd <- function(S) { S <- (S + t(S)) / 2; e <- eigen(S, symmetric = TRUE)
                      e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors) }
  if (nearest_pd) { Sig_q <- pd(Sig_q); Sig_f <- pd(Sig_f); Sig_e <- pd(Sig_e) }
  list(Sigma_q = Sig_q, Sigma_f = Sig_f, Sigma_e = Sig_e, Q = Q, F = F, G = G)
}

# Cholesky multivariate-normal sampler (no extra dependency).
rmvn <- function(n, Sigma) matrix(rnorm(n * nrow(Sigma)), n) %*% chol(Sigma)
