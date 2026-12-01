# Run from any working directory:
# Rscript /path/to/MRcMLinf/examples/small_example.R
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg)) {
  script <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)
  checkout <- dirname(dirname(script))
} else checkout <- getwd()
if (file.exists(file.path(checkout, "load.R"))) {
  source(file.path(checkout, "load.R"))
} else {
  library(MRcMLinf)
}

# Seed 3 is an illustrative exact-recovery example, not a performance study.
# Three independent GWAS samples: exposure estimation, exposure screening,
# and outcome estimation. All three pleiotropy scenarios are generated together.
sim <- simulate_mr_data(
  p_total = 200, p_null = 100, block_size = 20, rho = 0,
  n_x = 3000, n_select = 3000, n_y = 3000,
  n_outlying = 5, theta = 0.3, seed = 3
)
selected <- select_mr_data(sim, scenario = "mixed", lambda = 1)
d <- selected$data

# n is the GWAS sample size; p is the number of screened candidates before
# trimming. The default penalty is K * log(log(n)) * log(p).
fit <- mr_cMLinf(
  b_exp = d$b_exp, b_out = d$b_out,
  se_exp = d$se_exp, se_out = d$se_out,
  n = selected$n, K_vec = 0:10,
  penalty = "loglogn_logp",
  random_start = 2, random_seed = 2026, keep_fits = TRUE
)

# Compare against ALL true outlying SNPs in the original pool, not just
# the subset that happens to pass screening.
true_ids <- sim$data$mixed$SNP[sim$truth$outlying_indices$mixed]
estimated_ids <- d$SNP[fit$BIC_invalid]
recovery <- data.frame(
  SNP = true_ids,
  passes_screening = true_ids %in% d$SNP,
  identified_as_outlying = true_ids %in% estimated_ids
)
TP <- length(intersect(true_ids, estimated_ids))
FP <- length(setdiff(estimated_ids, true_ids))
FN <- length(setdiff(true_ids, estimated_ids))
exact_recovery <- setequal(true_ids, estimated_ids)
stopifnot(length(true_ids) == 5L, all(recovery$passes_screening),
  exact_recovery, FP == 0L, FN == 0L,
  fit$BIC_converged, fit$BIC_inference_ok)

cat("True causal effect:", selected$theta_true, "\n")
cat("Independently selected SNPs:", nrow(d), "\n")
cat("True outlying SNPs in the full pool:", length(true_ids), "\n")
cat("True outlying SNPs passing screening:", length(selected$outlying_local), "\n")
print(mr_cMLinf_summary(fit), row.names = FALSE)
print(recovery, row.names = FALSE)
cat("True positives:", TP, "False positives:", FP, "False negatives:", FN, "\n")
cat("True positive rate:", TP / length(true_ids), "\n")
cat("False discovery proportion:", if (length(estimated_ids)) FP / length(estimated_ids) else 0, "\n")
cat("Exact recovery of all outlying SNPs:", exact_recovery, "\n")
cat("Per-K diagnostic flags remain available in fit$diagnostics.\n")

# Optional: the same fitted model with the within-GWAS covariance adjustment.
# With rho=0, there is no off-diagonal LD contribution.
adjusted <- mr_cMLinf_se(fit, d$b_exp, d$b_out, d$se_exp, d$se_out,
  ld = selected$ld, n_X = selected$n_x, n_Y = selected$n_y, use_ss = TRUE)
cat("SE with same-GWAS adjustment:", adjusted$se, "\n")

# Alternative penalty on the same fitted per-K models, without refitting.
fit_2logp <- mr_cMLinf_reselect(fit, penalty = "2logp", eta = 0)
cat("Selected K under 2K log(p):", fit_2logp$BIC_K, "\n")
