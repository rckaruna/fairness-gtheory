# 07_phase2_synthetic.R
# Validates the multivariate-disparity apparatus against known ground truth:
# the central identity, the variance-component estimator, and the optimal
# allocation rule. The script self-checks via stopifnot at the end, so the
# harness doubles as a regression test on the lib_gstudy functions used here.
# No data dependency; runs standalone.

source(file.path(getwd(), "R", "lib_gstudy.R"))  # find_root, mv_varcomp_2way, contrast_qform, disparity_Phi, optimal_alloc, rmvn
root    <- find_root()
out_dir <- file.path(root, "outputs"); dir.create(out_dir, showWarnings = FALSE)

set.seed(20260518)
G  <- 3                                  # groups A, B, C; disparity = A - B
cc <- c(1, -1, 0)
Q  <- 300                                # objects (phenotypes/conditions)
Fl <- 80                                 # facet levels (e.g. training draws)
grid <- expand.grid(q = 1:Q, f = 1:Fl)

Sq <- matrix(c(.020, .008, .003,
               .008, .026, .005,
               .003, .005, .022), 3, byrow = TRUE)   # universe-score cov (PD)
Se <- diag(c(0.040, 0.055, 0.045))       # residual (group-heteroscedastic)
sc <- 0.0009                             # facet variance scale (sigma ~ 0.03)

# ---- 1. central identity on data with known truth -----------------------
# COMMON-MODE: one shared shock per facet level, replicated across groups
# -> true Sigma_f = sc * 11' (rank 1) -> c'Sigma_f c = 0 exactly.
shock <- rnorm(Fl, 0, sqrt(sc))
aq    <- rmvn(Q, Sq)
b_com <- matrix(shock, Fl, G)
Y_com <- aq[grid$q, ] + b_com[grid$f, ] + rmvn(nrow(grid), Se)
est_com <- mv_varcomp_2way(Y_com, grid$q, grid$f)
qf_com  <- contrast_qform(est_com$Sigma_f, cc)

# DIFFERENTIAL-MODE: independent per-group shock -> Sigma_f = sc * I ->
# c'Sigma_f c = 2 * sc.
b_dif <- rmvn(Fl, sc * diag(G))
Y_dif <- aq[grid$q, ] + b_dif[grid$f, ] + rmvn(nrow(grid), Se)
est_dif <- mv_varcomp_2way(Y_dif, grid$q, grid$f)
qf_dif  <- contrast_qform(est_dif$Sigma_f, cc)

cat(sprintf(
"\n--- central identity (truth known) ---\n  common-mode  c'Sigma_f c = %.3e  (true 0)\n  differential c'Sigma_f c = %.3e  (true %.3e)\n  separation factor          = %.0fx\n",
  qf_com, qf_dif, 2 * sc, qf_dif / max(abs(qf_com), 1e-12)))

# ---- 2. estimator recovery accuracy -------------------------------------
relerr <- function(A, B) norm(A - B, "F") / norm(B, "F")
rec_q  <- relerr(est_dif$Sigma_q, Sq)
rec_e  <- relerr(est_dif$Sigma_e, Se)
cat(sprintf("\n--- recovery (differential scenario) ---\n  Sigma_q rel.err = %.3f\n  Sigma_e rel.err = %.3f\n",
            rec_q, rec_e))

# ---- 3. disparity dependability and the allocation rule -----------------
# Group B is the minority: noisier test estimate and costlier to label.
comp <- list(
  s    = 0.6e-4 * matrix(c(1,.8,.5, .8,1,.5, .5,.5,1), 3),  # mostly common-mode
  es   = 0.3e-4 * diag(G),                                   # differential
  r    = 0.5e-4 * diag(G),                                   # label-source
  t    = c(A = 0.0016, B = 0.0064, C = 0.0020))              # per-group test var
sigma_t <- sqrt(comp$t)
kappa   <- c(A = 1, B = 3, C = 1)        # chart review costlier for minority B
B_budget <- 1500

alloc0 <- list(n_s = 20, n_e = 4, n_r = 2, n_t = c(200, 200, 200))
Phi0   <- disparity_Phi(comp, cc, alloc0, Sq)

opt <- optimal_alloc(sigma_t, cc, kappa, B_budget)
alloc1 <- list(n_s = 20, n_e = 4, n_r = 2, n_t = opt$n_t)
Phi1   <- disparity_Phi(comp, cc, alloc1, Sq)

cat(sprintf(
"\n--- disparity dependability ---\n  Phi (flat 200/200/200)      = %.3f\n  Phi (optimal allocation)    = %.3f\n\n--- optimal labelled-n per subgroup (budget %d) ---\n  A=%.1f  B=%.1f  C=%.1f   (share B = %.1f%%)\n  achieved test-error = %.3e  Cauchy-Schwarz bound = %.3e\n",
  Phi0, Phi1, B_budget, opt$n_t[1], opt$n_t[2], opt$n_t[3],
  100 * opt$n_t[2] / sum(opt$n_t), opt$achieved, opt$bound))

# ---- 4. self-checks ------------------------------------------------------
stopifnot(
  abs(qf_com) < 0.15 * qf_dif,                       # identity: common ~ 0
  abs(qf_dif - 2 * sc) < 0.25 * (2 * sc),            # identity: diff ~ 2sc
  rec_q < 0.25, rec_e < 0.10,                        # estimator recovers truth
  abs(opt$achieved - opt$bound) < 1e-8,              # allocation optimal
  abs(opt$budget_used - B_budget) < 1e-6,            # budget binds
  opt$n_t[2] > opt$n_t[1],                           # noisier B gets more
  Phi1 > Phi0)                                       #   even though costlier

# ---- 5. artifact ---------------------------------------------------------
summary_dt <- data.frame(
  metric = c("qform_common","qform_diff","qform_diff_true",
             "recover_Sigma_q_relerr","recover_Sigma_e_relerr",
             "Phi_flat","Phi_optimal",
             "nt_A","nt_B","nt_C","achieved_err","cs_bound"),
  value  = c(qf_com, qf_dif, 2*sc, rec_q, rec_e, Phi0, Phi1,
             opt$n_t[1], opt$n_t[2], opt$n_t[3], opt$achieved, opt$bound))
write.csv(summary_dt, file.path(out_dir, "phase2_synth_validation.csv"),
          row.names = FALSE)
cat("\nAll synthetic self-checks passed. Summary ->",
    file.path(out_dir, "phase2_synth_validation.csv"), "\n")
