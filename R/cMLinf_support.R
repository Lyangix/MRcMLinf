# profile-loss and model-selection helpers.
cMLinf_trimming_score <- function(b_exp, b_out, se_exp, se_out, theta, tau2) {
  e <- b_out - theta * b_exp
  v <- se_out^2 + theta^2 * se_exp^2 + tau2
  e^2 / v + log1p(tau2 / se_out^2)
}

cMLinf_reduced_loss <- function(b_exp, b_out, se_exp, se_out, theta, tau2, invalid) {
  retained <- setdiff(seq_along(b_exp), invalid)
  sum(cMLinf_trimming_score(b_exp, b_out, se_exp, se_out, theta, tau2)[retained])
}

cMLinf_penalty_coefficient <- function(penalty = c('loglogn_logp', '2logp', 'bic'),
                                      n, p, eta = 0) {
  penalty <- match.arg(penalty)
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(n) || n <= 1) stop('n must be a finite GWAS sample size greater than 1.')
  if (!scalar(p) || p < 3 || p != as.integer(p)) stop('p must be the candidate SNP count (>=3).')
  if (!scalar(eta) || eta < 0) stop('eta must be a finite nonnegative scalar; eta=0 gives 2K log(p).')
  if (penalty == 'loglogn_logp' && n <= exp(1)) stop('loglogn_logp requires n > exp(1).')
  switch(penalty, loglogn_logp = log(log(n)) * log(p),
         '2logp' = 2 * (1 + eta) * log(p), bic = log(n))
}

cMLinf_validate_input <- function(b_exp, b_out, se_exp, se_out, K_vec,
                                 random_start, maxit) {
  v <- list(b_exp, b_out, se_exp, se_out)
  p <- length(b_exp)
  if (p < 3L || !all(vapply(v, is.numeric, logical(1))) ||
      !all(lengths(v) == p) || !all(vapply(v, function(x) all(is.finite(x)), logical(1))))
    stop('Effects and SEs must be finite numeric vectors of equal length, with at least 3 SNPs.')
  if (any(se_exp <= 0) || any(se_out <= 0)) stop('Sampling SEs must be positive.')
  if (!is.numeric(K_vec) || !length(K_vec) || any(!is.finite(K_vec)) ||
      any(K_vec != floor(K_vec)) || any(K_vec < 0 | K_vec > p - 2L) || anyDuplicated(K_vec))
    stop('K_vec must contain distinct integers between 0 and p-2, in the desired tie-breaking order.')
  if (length(random_start) != 1L || !is.finite(random_start) || random_start < 0 ||
      random_start != floor(random_start)) stop('random_start must be a nonnegative integer.')
  if (length(maxit) != 1L || !is.finite(maxit) || maxit < 1 || maxit != floor(maxit))
    stop('maxit must be a positive integer.')
  invisible(p)
}

cMLinf_select_model <- function(fit, r_est, invalid, n, p, penalty, eta,
                               keep_fits, warn_convergence) {
  penalty <- match.arg(penalty, c('loglogn_logp', '2logp', 'bic'))
  coefficient <- cMLinf_penalty_coefficient(penalty, n, p, eta)
  eligible <- is.finite(fit$loss) & is.finite(fit$theta) & is.finite(fit$tau2)
  criterion <- fit$loss + coefficient * fit$K
  criterion[!eligible] <- Inf
  if (!any(eligible)) stop('No finite per-K fit; inspect the inputs and optimization limits.')
  chosen <- which.min(criterion)
  weights <- numeric(nrow(fit))
  weights[eligible] <- exp(-0.5 * (criterion[eligible] - min(criterion[eligible])))
  weights <- weights / sum(weights)
  active <- which(weights > 0)
  ma_theta <- sum(weights[active] * fit$theta[active])
  ma_se <- sum(weights[active] * sqrt(fit$se[active]^2 + (fit$theta[active] - ma_theta)^2),
               na.rm = TRUE)
  finite_se <- is.finite(fit$se) & fit$se > 0
  selected_ok <- fit$converged[chosen] && finite_se[chosen]
  if (any(!finite_se[active]) || !is.finite(ma_se) || ma_se <= 0) ma_se <- NA_real_
  ma_ok <- all(fit$converged[active] & finite_se[active]) && is.finite(ma_se)
  bad_roots <- sum(!fit$converged & eligible)
  failures <- sum(!eligible)
  if (warn_convergence && (bad_roots || failures || !selected_ok || !ma_ok)) {
    warning(sprintf(paste0('%d per-K fits failed, %d finite fits failed convergence/stability checks; ',
      'selected fit valid=%s, model-average checks passed=%s. See diagnostics.'),
      failures, bad_roots, selected_ok, ma_ok), call. = FALSE)
  }
  answer <- list(BIC_theta = fit$theta[chosen], BIC_se = fit$se[chosen],
    BIC_tau = fit$tau2[chosen], BIC_tau2 = fit$tau2[chosen], BIC_se_tau = fit$se_tau2[chosen],
    BIC_p = if (finite_se[chosen]) 2 * pnorm(-abs(fit$theta[chosen] / fit$se[chosen])) else NA_real_,
    BIC_invalid = invalid[[chosen]], BIC_valid = setdiff(seq_len(p), invalid[[chosen]]),
    BIC_r_est = r_est[chosen, ], BIC_vec = criterion, BIC_K = fit$K[chosen],
    MA_BIC_theta = ma_theta, MA_BIC_se = ma_se, MA_BIC_p = 2 * pnorm(-abs(ma_theta / ma_se)),
    penalty = penalty, eta = eta, penalty_per_snp = coefficient,
    penalty_formula = switch(penalty, loglogn_logp = 'K*log(log(n))*log(p)',
      '2logp' = '2*(1+eta)*K*log(p)', bic = 'K*log(n)'),
    n = n, p = p, K_vec = fit$K, BIC_converged = fit$converged[chosen],
    BIC_inference_ok = selected_ok, MA_BIC_checks_ok = ma_ok,
    weights = weights, diagnostics = cbind(fit[, c('K', 'converged', 'outer_ok', 'inner_ok',
      'rank_stable', 'refit_ok', 'error')], finite_loss = eligible, finite_se = finite_se, weight = weights))
  if (keep_fits) {
    answer$per_K <- fit
    answer$r_est_by_K <- r_est
    answer$invalid_by_K <- invalid
  }
  answer
}
