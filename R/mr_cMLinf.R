# MR-cML-inf. Source load.R or load library(MRcMLinf) for the public API.
# penalty='loglogn_logp': K log(log(n)) log(p) (default)
# penalty='2logp':       2(1+eta) K log(p), eta>=0 (eta=0 gives 2K log(p))
# penalty='bic':         K log(n), using the revised likelihood/trimming
# p is the input candidate SNP count, before trimming; tau is a variance.
# BIC_* and MA_BIC_* field names are retained for every penalty.
mr_cMLinf <- function(b_exp, b_out, se_exp, se_out,
                     K_vec = 0:(length(b_exp) - 2), random_start = 0,
                     maxit = 100, random_seed = 0, print.ind = NULL, n,
                     blocks = NULL, R_list = NULL, n_X = NULL, n_Y = NULL,
                     r2_threshold = 0, use_ss = TRUE,
                     penalty = c('loglogn_logp', '2logp', 'bic'), eta = 0,
                     keep_fits = FALSE, warn_convergence = TRUE) {
  p <- cMLinf_validate_input(b_exp, b_out, se_exp, se_out, K_vec, random_start, maxit)
  if (!is.logical(use_ss) || length(use_ss) != 1L || is.na(use_ss))
    stop('use_ss must be TRUE or FALSE.')
  if (!is.numeric(r2_threshold) || length(r2_threshold) != 1L ||
      !is.finite(r2_threshold) || r2_threshold < 0 || r2_threshold > 1)
    stop('r2_threshold must be between 0 and 1.')
  if (!is.null(blocks) || !is.null(R_list)) {
    if (is.null(blocks) || is.null(R_list) || is.null(n_X) || is.null(n_Y))
      stop('LD inference requires blocks, R_list, n_X, and n_Y together.')
    validate_mr_ld(list(blocks=blocks,R_list=R_list),p)
  }
  penalty <- match.arg(penalty)
  if (missing(n)) {
    if (is.null(n_X) || is.null(n_Y)) stop('Supply n=min(n_X,n_Y), or both n_X and n_Y.')
    n <- min(n_X, n_Y)
  }
  if (!is.null(n_X) && !is.null(n_Y)) {
    if (length(n_X) != 1L || length(n_Y) != 1L || !is.finite(n_X) || !is.finite(n_Y) ||
        n_X <= 1 || n_Y <= 1) stop('n_X and n_Y must be positive scalar GWAS sample sizes >1.')
    if (length(n) != 1L || !is.finite(n) || abs(n - min(n_X, n_Y)) > 1e-8)
      stop('n must equal min(n_X,n_Y); it is not the SNP count.')
  }
  cMLinf_penalty_coefficient(penalty, n, p, eta)
  if (!is.logical(keep_fits) || length(keep_fits) != 1L || is.na(keep_fits) ||
      !is.logical(warn_convergence) || length(warn_convergence) != 1L || is.na(warn_convergence))
    stop('keep_fits and warn_convergence must be TRUE or FALSE.')
  if (length(random_seed) != 1L || is.na(random_seed) || !is.finite(random_seed))
    stop('random_seed must be a finite scalar (0 leaves RNG unchanged).')
  if (random_seed) set.seed(random_seed)

  fit <- data.frame(K = as.integer(K_vec), theta = NA_real_, se = NA_real_,
    tau2 = NA_real_, se_tau2 = NA_real_, loss = Inf, converged = FALSE,
    outer_ok = FALSE, inner_ok = FALSE, rank_stable = FALSE, refit_ok = FALSE, error = '')
  invalid <- vector('list', length(K_vec))
  r_est <- matrix(NA_real_, nrow = length(K_vec), ncol = p)
  starts <- vector('list', length(K_vec))
  for (j in seq_along(K_vec)) {
    ans <- tryCatch(cMLinf_estimate_random(b_exp, b_out, se_exp, se_out, n,
      K = K_vec[j], random_start = random_start, maxit = maxit, print.ind = print.ind,
      blocks = blocks, R_list = R_list, n_X = n_X, n_Y = n_Y,
      r2_threshold = r2_threshold, use_ss = use_ss),
      error = function(e) list(error = conditionMessage(e)))
    if (!is.null(ans$error)) {
      fit$error[j] <- ans$error
      invalid[[j]] <- integer(0)
      next
    }
    fit[j, c('theta', 'se', 'tau2', 'se_tau2', 'loss', 'converged')] <-
      list(ans$theta, ans$se, ans$tau, ans$se_tau, ans$l, ans$converged)
    fit[j, c('outer_ok', 'inner_ok', 'rank_stable', 'refit_ok')] <-
      ans$diagnostics[c('outer_ok', 'inner_ok', 'rank_stable', 'refit_ok')]
    r_est[j, ] <- ans$r_est
    invalid[[j]] <- ans$invalid
    starts[[j]] <- ans$diagnostics$start_diagnostics
  }
  answer <- cMLinf_select_model(fit, r_est, invalid, n, p, penalty, eta,
                                keep_fits, warn_convergence)
  if (keep_fits) answer$start_diagnostics <- starts
  answer
}

# Select another penalty on already fitted per-K models; no APS/SE recomputation.
mr_cMLinf_reselect <- function(object, penalty = c('loglogn_logp', '2logp', 'bic'),
                              eta = 0, warn_convergence = TRUE) {
  penalty <- match.arg(penalty)
  if (is.null(object$per_K) || is.null(object$r_est_by_K) || is.null(object$invalid_by_K))
    stop('Reselection requires an object fitted with keep_fits=TRUE.')
  answer <- cMLinf_select_model(object$per_K, object$r_est_by_K, object$invalid_by_K,
    object$n, object$p, penalty, eta, keep_fits = TRUE, warn_convergence = warn_convergence)
  answer$start_diagnostics <- object$start_diagnostics
  answer
}
