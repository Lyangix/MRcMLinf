#' Returns sqrt(V[1,1]) as the SE of beta and sqrt(V[2,2]) as the SE of psi.
#'
#' @param b_exp,b_out,se_exp,se_out Summary statistics (length p).
#' @param theta,psi Estimated causal effect and overdispersion.
#' @param r_vec cMLinf-style invalid-IV indicator (length p, 0 = valid).
#' @param blocks Integer vector of LD block IDs (length p).
#' @param R_list Named list of per-block LD correlation matrices; row/col
#'   order matches \code{which(blocks == b)}.
#' @param n_X,n_Y Exposure / outcome GWAS sample sizes.
#' @param r2_threshold Optional within-block r^2 threshold; default 0.
#' @param use_ss If TRUE (default), add same-sample correction to B_{bb}.
#' @param truncate_ss If TRUE (default), enforce B^SS >= 0.
#' @param return_components If TRUE, return a list with A, B, V_eta, etc.;
#'   else return list(se = se_beta, se_tau = se_psi).
#'
#' @return A list with \code{se} (SE of beta) and \code{se_tau} (SE of psi),
#'   or a richer list of components if \code{return_components = TRUE}.
#' @export
cMLinf_SdTheta_sparseLD <- function(b_exp, b_out, se_exp, se_out,
                                    theta, psi, r_vec,
                                    blocks, R_list,
                                    n_X, n_Y,
                                    r2_threshold = 0,
                                    use_ss = TRUE,
                                    truncate_ss = TRUE,
                                    return_components = FALSE)
{
  p <- length(b_exp)
  if (length(b_out) != p || length(se_exp) != p || length(se_out) != p ||
      length(r_vec) != p || length(blocks) != p) {
    stop("b_exp, b_out, se_exp, se_out, r_vec, blocks must all have length p")
  }
  nan_out <- list(se = NaN, se_tau = NaN)
  zero_ind <- which(r_vec == 0)
  if (length(zero_ind) < 2L) return(if (return_components) NULL else nan_out)

  x_all <- se_exp^2
  y_all <- se_out^2
  v_all <- y_all + psi
  d_all <- v_all + theta^2 * x_all

  bxv <- b_exp[zero_ind]; byv <- b_out[zero_ind]
  xv  <- x_all[zero_ind]; yv  <- y_all[zero_ind]
  vv  <- v_all[zero_ind]; dv  <- d_all[zero_ind]

  # --- Sensitivity A (consistent moment estimator)
  A11 <- sum(((bxv^2 - xv) * vv + (byv^2 - vv) * xv) / dv^2)
  A12 <- theta * sum(xv / dv^2)
  A22 <- sum(xv / dv^2)
  A_mat <- matrix(c(A11, 0, A12, A22), nrow = 2, ncol = 2)  # column-fill

  if (!is.finite(A11) || A11 <= 0 || !is.finite(A22) || A22 <= 0) {
    return(if (return_components) list(se = NaN, se_tau = NaN, A = A_mat) else nan_out)
  }

  # --- B diagonal (j = k)
  B11 <- sum(((bxv^2 - xv) * vv + (byv^2 - vv) * xv + xv * vv) / dv^2)
  B12 <- 0
  B22 <- sum(2 * xv^2 / dv^2)

  # --- B off-diagonal LD pairs within blocks (both endpoints valid)
  is_valid <- logical(p); is_valid[zero_ind] <- TRUE
  # Cache indices once; preserve the original block order and all formulas.
  block_members <- split(seq_len(p), as.character(blocks))
  for (b in unique(blocks[zero_ind])) {
    block_all <- block_members[[as.character(b)]]
    if (length(block_all) < 2L) next
    keep <- is_valid[block_all]
    if (sum(keep) < 2L) next

    R_block <- R_list[[as.character(b)]]
    if (is.null(R_block)) {
      stop(sprintf("R_list missing LD matrix for block '%s'", b))
    }
    if (nrow(R_block) != length(block_all) ||
        ncol(R_block) != length(block_all)) {
      stop(sprintf("R_list[['%s']] has dim %dx%d but block has %d SNPs",
                   b, nrow(R_block), ncol(R_block), length(block_all)))
    }

    R_sub <- R_block[keep, keep, drop = FALSE]
    if (r2_threshold > 0) R_sub[R_sub^2 < r2_threshold] <- 0
    diag(R_sub) <- 0
    if (all(R_sub == 0)) next

    block_v <- block_all[keep]
    bx_b <- b_exp[block_v]; by_b <- b_out[block_v]
    sx_b <- se_exp[block_v]; sy_b <- se_out[block_v]
    x_b  <- sx_b^2; y_b <- sy_b^2; v_b <- y_b + psi
    d_b  <- v_b + theta^2 * x_b

    # Off-diagonal Sigma's (psi affects only the diagonal of Sigma_Y)
    SX <- outer(sx_b, sx_b) * R_sub
    SY <- outer(sy_b, sy_b) * R_sub

    Omega <- SY + theta^2 * SX
    Xi    <- theta^2 * outer(x_b, x_b) * SY + outer(v_b, v_b) * SX

    x_col <- matrix(x_b, length(x_b), length(x_b), byrow = TRUE)
    v_col <- matrix(v_b, length(v_b), length(v_b), byrow = TRUE)
    C_jk  <- theta * (x_col * SY - v_col * SX)
    C_kj  <- t(C_jk)

    gamma_pair <- outer(bx_b, bx_b) - SX
    dd <- outer(d_b, d_b)

    # beta-beta off-diagonal
    B11_pair <- gamma_pair * Omega / dd + (Omega * Xi + C_jk * C_kj) / dd^2
    # beta-psi off-diagonal (cMLinf weighting: factor x_k from u_k^raps)
    B12_pair <- 2 * x_col * Omega * C_kj / (outer(d_b^2, d_b^2))
    # psi-psi off-diagonal (cMLinf weighting: factor x_j x_k / (d_j d_k))
    B22_pair <- 2 * outer(x_b, x_b) * Omega^2 / dd^2

    B11 <- B11 + sum(B11_pair)
    B12 <- B12 + sum(B12_pair)
    B22 <- B22 + sum(B22_pair)
  }

  # --- B^SS (beta-beta only)
  B_SS <- 0
  if (use_ss) {
    if (is.null(n_X) || is.null(n_Y) ||
        !is.finite(n_X) || !is.finite(n_Y) || n_X <= 0 || n_Y <= 0) {
      stop("n_X and n_Y must be positive finite scalars when use_ss = TRUE")
    }
    h <- bxv^2 - xv
    q <- bxv^4 - 6 * xv * bxv^2 + 3 * xv^2
    T1_hat <- sum(h / dv)
    T2_hat <- sum(q / dv^2)
    B_SS <- theta^2 * (1 / n_X + 1 / n_Y) * (T1_hat^2 - T2_hat)
    if (truncate_ss) B_SS <- max(0, B_SS)
    B11 <- B11 + B_SS
  }

  B_mat <- matrix(c(B11, B12, B12, B22), nrow = 2, ncol = 2)

  # --- Sandwich V_eta = A^{-1} B A^{-T}
  V_eta <- tryCatch({
    A_inv <- solve(A_mat)
    A_inv %*% B_mat %*% t(A_inv)
  }, error = function(e) matrix(NaN, 2, 2))

  se_beta <- if (is.finite(V_eta[1,1]) && V_eta[1,1] >= 0) sqrt(V_eta[1,1]) else NaN
  se_psi  <- if (is.finite(V_eta[2,2]) && V_eta[2,2] >= 0) sqrt(V_eta[2,2]) else NaN

  if (return_components) {
    list(se = se_beta, se_tau = se_psi,
         A = A_mat, B = B_mat, V = V_eta,
         B_SS = B_SS, B11 = B11, B12 = B12, B22 = B22)
  } else {
    list(se = se_beta, se_tau = se_psi)
  }
}
