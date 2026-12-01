#' Estimate theta, b vector, r vector
#'
#' @param b_exp Vector of estimated effects for exposure.
#' @param b_out Vector or estimated effects for outcome.
#' @param se_exp Vector of standard errors for exposure.
#' @param se_out Vector of standard errors for outcome.
#' @param K Constraint parameter, number of invalid IVs.
#' @param initial_theta Starting point for theta.
#' @param initial_mu Starting point for mu.
#' @param maxit Maximum number of iteration.
#'
#' @return A list contains: theta is the estimate causal effect,
#' b_vec is the estimated vector of b,
#' r_vec is the estimated vector of r.
#' @export
#'
#' @examples
#'
#'


cMLinf_estimate <- function(b_exp,b_out,
                         se_exp,se_out,
                         K,initial_theta = 0,
                         initial_tau = 0,
                         maxit = 500)
{
  p = length(b_exp)
  ### initialize
  theta = initial_theta
  theta_old = theta-1
  tau = initial_tau
  tau_old = tau - 1

  # profile.loglike.fixtheta <- function(tau2, theta, r, b_exp, b_out, se_exp, se_out, alpha) {
  #   zero_ind = which(v_bg==0)
  #   - (1/2) * sum(se_exp[zero_ind]^2 * (log(tau2 + se_out[zero_ind]^2 + se_exp[zero_ind]^2 * theta^2))) - (1/2) * sum(se_exp[zero_ind]^2 * (b_out[zero_ind] - b_exp[zero_ind] * theta)^2 / (tau2 + se_out[zero_ind]^2 + se_exp[zero_ind]^2 * theta^2))
  # }

  # profile.loglike.fixtau <- function(theta, tau2, r, b_exp, b_out, se_exp, se_out, alpha) {
  #   - (1/2) * sum((b_out - b_exp * theta - r - alpha)^2 / (tau2 + se_out^2 + se_exp^2 * theta^2))
  # }

  bound.theta <- quantile(abs(b_out / b_exp), 0.95, na.rm = TRUE) * 10
  bound.tau2 <- quantile(se_out^2, 0.95) * 10
  # print(bound.tau2)
  ###
  ite_ind = 0


    # print(1)
  while( (abs(theta_old - theta) / abs(theta + 1e-10) +
            abs(tau_old - tau) / abs(tau + 1e-10) > 1e-6) &
           (ite_ind<maxit))
  {
    theta_old = theta
    tau_old = tau
    ite_ind = ite_ind + 1

    ### first, update v_bg
    if(K>0){
      v_importance = (b_out - theta*b_exp)^2 / (se_out^2 + tau + se_exp^2 * theta^2) +
        log1p(tau / se_out^2)
      nonzero_bg_ind = sort((order(v_importance,decreasing = T))[1:K])
      v_bg = rep(0,p)
      v_bg[nonzero_bg_ind] = (b_out - theta*b_exp)[nonzero_bg_ind]
    } else{
      nonzero_bg_ind = integer(0)
      v_bg = rep(0,p)
    }
      # # print(v_bg)

      # # alpha = mean(b_out - theta_old*b_exp - v_bg)
      # alpha = 0

      # ### second, update tau and theta
      # tau = optimize(profile.loglike.fixtheta, bound.tau2*c(0, 1),
      #                theta = theta_old, r = v_bg, b_exp = b_exp, b_out = b_out,
      #                se_exp = se_exp, se_out = se_out, alpha = alpha, maximum = TRUE,
      #                tol = .Machine$double.eps^0.5)$maximum
      # if (tau > bound.tau2 * 0.95) {
      #   warning("Estimated overdispersion seems abnormaly large.")
      # }

      # theta = optimize(profile.loglike.fixtau, bound.theta*c(-1, 1),
      #                  tau2 = tau, r = v_bg, b_exp = b_exp, b_out = b_out,
      #                  se_exp = se_exp, se_out = se_out, alpha = alpha, maximum = TRUE,
      #                  tol = .Machine$double.eps^0.5)$maximum
      # int.extend = 0
      # while(abs(theta) > 0.95 * bound.theta && int.extend < maxit) {
      #   int.extend <- int.extend + 1
      #   bound.theta = bound.theta*2
      #   theta = optimize(profile.loglike.fixtau, bound.theta*c(-1, 1),
      #                    tau2 = tau, r = v_bg, b_exp = b_exp, b_out = b_out,
      #                    se_exp = se_exp, se_out = se_out, alpha = alpha, maximum = TRUE,
      #                    tol = .Machine$double.eps^0.5)$maximum
      # }
      # if (int.extend == maxit) {
      #   stop("Failed to find theta.")
      # }

      zero_ind = setdiff(seq_len(p), nonzero_bg_ind)
      # Inlined mr.raps.overdispersed with safe bound: when quantile-based
      # bound.beta is 0 (>=95% of b_out are zero), fall back to a reasonable
      # default so optimize() does not crash.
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
      # Floor: use median SE ratio as a safe initial search range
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
      theta = raps_beta
      tau = raps_tau2
  }

  ## one more step for v_bg and mu
  if(K>0)
  {
    nonzero_ind = nonzero_bg_ind
    v_bg[nonzero_ind] = (b_out - theta*b_exp)[nonzero_ind]
  }

  # tau is a variance (tau^2), following the original implementation.
  # Keep the original bounds/tolerances/iteration limits; report failed checks.
  outer_error = abs(theta_old - theta) / abs(theta + 1e-10) +
    abs(tau_old - tau) / abs(tau + 1e-10)
  inner_error = abs(raps_beta_old - raps_beta) / abs(raps_beta + 1e-10) +
    abs(raps_tau2_old - raps_tau2) / abs(raps_tau2 + 1e-10)
  final_score = cMLinf_trimming_score(b_exp, b_out, se_exp, se_out, theta, tau)
  expected = if (K > 0) sort(order(final_score, decreasing = TRUE)[seq_len(K)]) else integer(0)
  rank_stable = identical(as.integer(nonzero_bg_ind), as.integer(expected))
  outer_ok = is.finite(outer_error) && outer_error <= 1e-6
  inner_ok = is.finite(inner_error) && inner_error <= 1e-5 &&
    abs(raps_beta) <= 0.95 * raps_bound_beta
  return(list(theta = theta, tau = tau, r_vec = v_bg,
              invalid = nonzero_bg_ind,
              converged = outer_ok && inner_ok && rank_stable,
              diagnostics = list(outer_ok = outer_ok, inner_ok = inner_ok,
                rank_stable = rank_stable, outer_iterations = ite_ind,
                inner_iterations = raps_iter, outer_error = outer_error,
                inner_error = inner_error)))
}
