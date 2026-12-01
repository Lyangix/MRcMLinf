# retained-set APS and sandwich formulas are retained from cML_inf_Cov.
cMLinf_estimate_random <- function(b_exp, b_out, se_exp, se_out, n,
                                  K, random_start = 0, print.ind = NULL, maxit = 100,
                                  blocks = NULL, R_list = NULL, n_X = NULL, n_Y = NULL,
                                  r2_threshold = 0, use_ss = TRUE) {
  use_sparseLD <- !is.null(blocks) && !is.null(R_list) && !is.null(n_X) && !is.null(n_Y)
  p <- length(b_exp)
  ratios <- (b_out / b_exp)[is.finite(b_out / b_exp)]
  if (random_start > 0 && !length(ratios)) stop('Random starts require at least one finite outcome/exposure ratio.')
  fits <- vector('list', random_start + 1L)
  start_diagnostics <- data.frame(start = seq_len(random_start + 1L),
    theta = NA_real_, tau2 = NA_real_, loss = Inf, converged = FALSE, error = '')
  for (s in seq_len(random_start + 1L)) {
    initial_theta <- if (s == 1L) 0 else runif(1, min(ratios), max(ratios))
    initial_tau <- if (s == 1L) 0 else runif(1, 0, 1)
    fit <- tryCatch(cMLinf_estimate(b_exp, b_out, se_exp, se_out, K,
                     initial_theta = initial_theta, initial_tau = initial_tau, maxit = maxit),
                    error = function(e) list(error = conditionMessage(e)))
    fits[[s]] <- fit
    if (!is.null(fit$error)) {
      start_diagnostics$error[s] <- fit$error
      next
    }
    loss <- cMLinf_reduced_loss(b_exp, b_out, se_exp, se_out,
                                fit$theta, fit$tau, fit$invalid)
    if (!is.finite(loss)) {
      start_diagnostics$error[s] <- 'Nonfinite revised loss.'
      next
    }
    start_diagnostics[s, c('theta', 'tau2', 'loss', 'converged')] <-
      list(fit$theta, fit$tau, loss, fit$converged)
  }
  if (!any(is.finite(start_diagnostics$loss)))
    stop('Every starting point failed: ', paste(unique(start_diagnostics$error), collapse = '; '))
  selected_start <- which.min(start_diagnostics$loss)
  chosen <- fits[[selected_start]]
  invalid <- chosen$invalid
  r_est <- chosen$r_vec
  zero_ind <- setdiff(seq_len(p), invalid)
  # Inlined mr.raps.overdispersed with safe bound (same as in cMLinf_estimate)
  bi_exp = b_exp[zero_ind]; bi_out = b_out[zero_ind]
  si_exp = se_exp[zero_ind]; si_out = se_out[zero_ind]

  raps_profile_fixbeta <- function(beta, tau2) {
    -(1/2) * sum(si_exp^2 * log(tau2 + si_out^2 + si_exp^2 * beta^2)) -
      (1/2) * sum(si_exp^2 * (bi_out - bi_exp * beta)^2 / (tau2 + si_out^2 + si_exp^2 * beta^2))
  }
  raps_profile_fixtau <- function(beta, tau2) {
    -(1/2) * sum((bi_out - bi_exp * beta)^2 / (tau2 + si_out^2 + si_exp^2 * beta^2))
  }

  raps_bound_beta <- quantile(abs(bi_out / bi_exp), 0.95, na.rm = TRUE) * 10
  raps_bound_tau2 <- quantile(si_out^2, 0.95) * 10
  if (!is.finite(raps_bound_beta) || raps_bound_beta == 0) {
    raps_bound_beta <- median(si_out / si_exp, na.rm = TRUE) * 10
  }
  if (!is.finite(raps_bound_beta) || raps_bound_beta == 0) raps_bound_beta <- 1

  # Inlined mr.raps.simple initialization with safe bound
  raps_simple_ll <- function(beta) {
    -(1/2) * sum((bi_out - bi_exp * beta)^2 / (si_out^2 + si_exp^2 * beta^2))
  }
  raps_init_bound <- quantile(abs(bi_out / bi_exp), 0.95, na.rm = TRUE) * 2
  if (!is.finite(raps_init_bound) || raps_init_bound == 0) {
    raps_init_bound <- raps_bound_beta
  }
  raps_beta <- optimize(raps_simple_ll, raps_init_bound * c(-1, 1),
                        maximum = TRUE, tol = .Machine$double.eps^0.5)$maximum
  while (abs(raps_beta) > 0.95 * raps_init_bound) {
    raps_init_bound <- raps_init_bound * 2
    raps_beta <- optimize(raps_simple_ll, raps_init_bound * c(-1, 1),
                          maximum = TRUE, tol = .Machine$double.eps^0.5)$maximum
  }
  raps_tau2 <- 0
  for (raps_iter in 1:1000) {
    raps_beta_old <- raps_beta; raps_tau2_old <- raps_tau2
    raps_tau2 <- optimize(function(t2) raps_profile_fixbeta(raps_beta, t2),
                          raps_bound_tau2 * c(0, 1), maximum = TRUE,
                          tol = .Machine$double.eps^0.5)$maximum
    raps_beta <- optimize(function(b) raps_profile_fixtau(b, raps_tau2),
                          raps_bound_beta * c(-1, 1), maximum = TRUE,
                          tol = .Machine$double.eps^0.5)$maximum
    raps_ext <- 0
    while (abs(raps_beta) > 0.95 * raps_bound_beta && raps_ext <= 1000) {
      raps_ext <- raps_ext + 1
      raps_bound_beta <- raps_bound_beta * 2
      raps_beta <- optimize(function(b) raps_profile_fixtau(b, raps_tau2),
                            raps_bound_beta * c(-1, 1), maximum = TRUE,
                            tol = .Machine$double.eps^0.5)$maximum
    }
    if (abs(raps_beta_old - raps_beta) / abs(raps_beta + 1e-10) +
        abs(raps_tau2_old - raps_tau2) / abs(raps_tau2 + 1e-10) <= 1e-5) break
  }

  # SE helpers interpret r_vec as a partition indicator. Keep explicit indices
  # even when an unrestricted departure happens to be exactly zero.
  r_mask <- numeric(p)
  r_mask[invalid] <- 1
  # Compute SE: sparse-LD + same-sample sandwich if LD args supplied,
  # otherwise the diagonal (no-LD, no-SS) mr.raps.overdispersed sandwich.
  if (use_sparseLD) {
    se_res <- cMLinf_SdTheta_sparseLD(b_exp, b_out, se_exp, se_out,
                                      theta = raps_beta, psi = raps_tau2,
                                      r_vec = r_mask,
                                      blocks = blocks, R_list = R_list,
                                      n_X = n_X, n_Y = n_Y,
                                      r2_threshold = r2_threshold,
                                      use_ss = use_ss)
    out <- list(beta.hat = raps_beta, tau2.hat = raps_tau2,
                beta.se = se_res$se, tau2.se = se_res$se_tau)
  } else {
    score_var <- diag(c(
      sum(((bi_exp^2 - si_exp^2) * (raps_tau2 + si_out^2) +
           (bi_out^2 - raps_tau2 - si_out^2) * si_exp^2 +
           si_exp^2 * (raps_tau2 + si_out^2)) /
          (raps_tau2 + si_out^2 + si_exp^2 * raps_beta^2)^2),
      sum(2 * si_exp^4 / (raps_tau2 + si_out^2 + si_exp^2 * raps_beta^2)^2)
    ))
    I_mat <- matrix(c(
      -sum(((bi_exp^2 - si_exp^2) * (raps_tau2 + si_out^2) +
            (bi_out^2 - raps_tau2 - si_out^2) * si_exp^2) /
           (raps_tau2 + si_out^2 + si_exp^2 * raps_beta^2)^2),
      0,
      -sum(si_exp^2 * raps_beta / (raps_tau2 + si_out^2 + si_exp^2 * raps_beta^2)^2),
      -sum(si_exp^2 / (raps_tau2 + si_out^2 + si_exp^2 * raps_beta^2)^2)
    ), 2, 2)
    asymp_var <- tryCatch(solve(I_mat) %*% score_var %*% t(solve(I_mat)),
                          error = function(e) matrix(Inf, 2, 2))
    out <- list(beta.hat = raps_beta, tau2.hat = raps_tau2,
                beta.se = sqrt(asymp_var[1, 1]),
                tau2.se = sqrt(asymp_var[2, 2]))
  }

  refit_error <- abs(raps_beta_old - raps_beta) / abs(raps_beta + 1e-10) +
    abs(raps_tau2_old - raps_tau2) / abs(raps_tau2 + 1e-10)
  refit_ok <- is.finite(refit_error) && refit_error <= 1e-5 &&
    abs(raps_beta) <= 0.95 * raps_bound_beta
  # Evaluate the loss at the returned parameters, not the pre-refit parameters.
  r_est[invalid] <- b_out[invalid] - out$beta.hat * b_exp[invalid]
  final_score <- cMLinf_trimming_score(b_exp, b_out, se_exp, se_out,
                                      out$beta.hat, out$tau2.hat)
  expected <- if (K > 0) sort(order(final_score, decreasing = TRUE)[seq_len(K)]) else integer(0)
  rank_stable <- identical(as.integer(invalid), as.integer(expected))
  diagnostics <- chosen$diagnostics
  diagnostics$rank_stable <- rank_stable
  diagnostics$refit_ok <- refit_ok
  diagnostics$refit_error <- refit_error
  diagnostics$refit_iterations <- raps_iter
  diagnostics$selected_start <- selected_start
  diagnostics$start_diagnostics <- start_diagnostics
  list(theta = out$beta.hat, tau = out$tau2.hat, se = out$beta.se,
       se_tau = out$tau2.se,
       l = cMLinf_reduced_loss(b_exp, b_out, se_exp, se_out,
                               out$beta.hat, out$tau2.hat, invalid),
       r_est = r_est, invalid = invalid,
       converged = chosen$converged && refit_ok && rank_stable,
       diagnostics = diagnostics)
}
