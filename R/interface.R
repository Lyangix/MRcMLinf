# Public convenience functions.
mr_cMLinf_summary <- function(object, level = 0.95) {
  if (!is.list(object) || is.null(object$BIC_theta) || is.null(object$BIC_K))
    stop("object must be a result from mr_cMLinf().")
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be between 0 and 1.")
  z <- qnorm((1 + level) / 2)
  data.frame(estimate = object$BIC_theta, se = object$BIC_se,
    ci_lower = object$BIC_theta - z * object$BIC_se,
    ci_upper = object$BIC_theta + z * object$BIC_se,
    p_value = object$BIC_p, K = object$BIC_K,
    n_retained = object$p - object$BIC_K, tau2 = object$BIC_tau2,
    n = object$n, p = object$p, penalty = object$penalty,
    penalty_per_snp = object$penalty_per_snp,
    converged = object$BIC_converged, inference_ok = object$BIC_inference_ok,
    K_at_upper_boundary = object$BIC_K == max(object$K_vec),
    row.names = NULL)
}

validate_mr_ld <- function(ld, p) {
  if (!is.list(ld) || is.null(ld$blocks) || is.null(ld$R_list) ||
      !is.numeric(ld$blocks) || length(ld$blocks) != p ||
      any(!is.finite(ld$blocks)) || any(ld$blocks != floor(ld$blocks)))
    stop("ld must contain integer block IDs aligned to the input SNPs and a named R_list.")
  if (!is.list(ld$R_list) || is.null(names(ld$R_list))) stop("ld$R_list must be a named list.")
  members <- split(seq_len(p), as.character(ld$blocks))
  for (name in names(members)) {
    R <- ld$R_list[[name]]
    k <- length(members[[name]])
    if (!is.matrix(R) || !is.numeric(R) || !identical(dim(R), c(k, k)) ||
        any(!is.finite(R)) || any(abs(R) > 1 + 1e-8) ||
        max(abs(R - t(R))) > 1e-8 || max(abs(diag(R) - 1)) > 1e-8)
      stop("Invalid correlation matrix for LD block ", name, ".")
  }
  invisible(ld)
}

subset_mr_ld <- function(ld, indices) {
  validate_mr_ld(ld, length(ld$blocks))
  if (!is.numeric(indices) || !length(indices) || any(!is.finite(indices)) ||
      any(indices != floor(indices)) || any(indices < 1 | indices > length(ld$blocks)) ||
      anyDuplicated(indices)) stop("indices must be distinct, valid, 1-based SNP indices.")
  blocks <- ld$blocks[indices]
  R_list <- lapply(unique(blocks), function(b) {
    original <- which(ld$blocks == b)
    within <- match(indices[blocks == b], original)
    ld$R_list[[as.character(b)]][within, within, drop = FALSE]
  })
  names(R_list) <- as.character(unique(blocks))
  list(blocks = blocks, R_list = R_list)
}

mr_cMLinf_se <- function(object, b_exp, b_out, se_exp, se_out,
                        ld = NULL, n_X = NULL, n_Y = NULL,
                        use_ss = FALSE, r2_threshold = 0) {
  p <- length(b_exp)
  cMLinf_validate_input(b_exp, b_out, se_exp, se_out, 0L, 0L, 1L)
  if (is.null(object$p) || object$p != p || is.null(object$BIC_invalid))
    stop("object must be the fit for these SNPs, in exactly the same order.")
  if (!is.logical(use_ss) || length(use_ss) != 1L || is.na(use_ss))
    stop("use_ss must be TRUE or FALSE.")
  if (!is.numeric(r2_threshold) || length(r2_threshold) != 1L ||
      !is.finite(r2_threshold) || r2_threshold < 0 || r2_threshold > 1)
    stop("r2_threshold must be between 0 and 1.")
  if (use_ss && (is.null(n_X) || is.null(n_Y) || length(n_X) != 1L ||
      length(n_Y) != 1L || !is.finite(n_X) || !is.finite(n_Y) || n_X <= 1 || n_Y <= 1))
    stop("Supply positive scalar n_X and n_Y for the same-GWAS covariance term.")
  if (is.null(ld)) {
    # Independent blocks avoid dense p x p identity matrices.
    ld <- list(blocks = seq_len(p), R_list = setNames(rep(list(matrix(1)), p), as.character(seq_len(p))))
  }
  validate_mr_ld(ld, p)
  mask <- numeric(p)
  mask[object$BIC_invalid] <- 1
  cMLinf_SdTheta_sparseLD(b_exp, b_out, se_exp, se_out,
    theta = object$BIC_theta, psi = object$BIC_tau2, r_vec = mask,
    blocks = ld$blocks, R_list = ld$R_list, n_X = n_X, n_Y = n_Y,
    use_ss = use_ss, r2_threshold = r2_threshold)
}
