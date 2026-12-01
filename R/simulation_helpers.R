# Numerical genotype/GWAS helpers extracted from the study trajectory generator.

radius_label <- function(bp) {
    bp <- as.integer(bp)
    if (bp%%1000000L == 0L)
        sprintf("%dmb", as.integer(bp/1000000L))
    else sprintf("%dkb", as.integer(bp/1000L))
}

ar1_R <- function(k, rho) rho^abs(outer(seq_len(k), seq_len(k), "-"))

maf_to_geno_probs <- function(maf) {
    q <- maf
    p <- 1 - q
    c(p * p, 2 * p * q, q * q)
}

rblock_ar1 <- function(n, D, geno_probs, rho) {
    Z <- matrix(0L, n, D)
    Z[, 1] <- sample(0:2, n, replace = TRUE, prob = geno_probs)
    if (D >= 2L) {
        for (j in 2:D) {
            inherit <- rbinom(n, 1L, rho) == 1L
            fresh <- sample(0:2, n, replace = TRUE, prob = geno_probs)
            Z[, j] <- ifelse(inherit, Z[, j - 1L], fresh)
        }
    }
    Z
}

standardize_cols <- function(Z) {
    cm <- colMeans(Z)
    csd <- apply(Z, 2, sd)
    csd[!is.finite(csd) | csd <= 0] <- 1
    sweep(sweep(Z, 2, cm, "-"), 2, csd, "/")
}

make_oracle_ld <- function(p_total, block_size, rho, radius_bp) {
    n_blocks <- p_total%/%block_size
    if (n_blocks * block_size != p_total) {
        stop(sprintf("P_TOTAL=%d must be a multiple of BLOCK_SIZE=%d.", p_total, block_size))
    }
    spacing_bp <- max(1L, floor(radius_bp/max(1L, block_size - 1L)))
    pos_within <- (seq_len(block_size) - 1L) * spacing_bp
    R_full <- ar1_R(block_size, rho)
    dist_b <- abs(outer(pos_within, pos_within, "-"))
    R_radius <- R_full
    R_radius[dist_b > radius_bp] <- 0
    diag(R_radius) <- 1
    blocks <- rep(seq_len(n_blocks), each = block_size)
    R_list <- setNames(replicate(n_blocks, R_radius, simplify = FALSE), as.character(seq_len(n_blocks)))
    list(blocks = blocks, R_list = R_list, n_blocks = n_blocks, spacing_bp = spacing_bp, radius_bp = radius_bp,
        radius = radius_label(radius_bp))
}

block_quad <- function(beta, blocks, R_list) {
    out <- 0
    for (nm in names(R_list)) {
        idx <- which(blocks == as.integer(nm))
        b <- beta[idx]
        out <- out + as.numeric(crossprod(b, R_list[[nm]] %*% b))
    }
    out
}

block_R_times <- function(beta, blocks, R_list) {
    out <- numeric(length(beta))
    for (nm in names(R_list)) {
        idx <- which(blocks == as.integer(nm))
        out[idx] <- as.numeric(R_list[[nm]] %*% beta[idx])
    }
    out
}

block_R_solve <- function(delta, blocks, R_list) {
    out <- numeric(length(delta))
    for (nm in names(R_list)) {
        idx <- which(blocks == as.integer(nm))
        out[idx] <- as.numeric(solve(R_list[[nm]], delta[idx]))
    }
    out
}

simulate_marginal_summary <- function(beta_mat, maf_per_block, blocks, rho, n, residual_var, seed_base) {
    beta_mat <- as.matrix(beta_mat)
    p <- nrow(beta_mat)
    m <- ncol(beta_mat)
    unique_blocks <- sort(unique(blocks))
    genetic <- matrix(0, nrow = n, ncol = m)
    zz <- numeric(p)
    for (b in unique_blocks) {
        set.seed(seed_base + b)
        idx <- which(blocks == b)
        Z <- rblock_ar1(n, length(idx), maf_to_geno_probs(maf_per_block[b]), rho)
        Z <- standardize_cols(Z)
        genetic <- genetic + Z %*% beta_mat[idx, , drop = FALSE]
        zz[idx] <- colSums(Z^2)
    }
    y <- genetic
    for (j in seq_len(m)) {
        set.seed(seed_base + 100000L + j)
        y[, j] <- y[, j] + rnorm(n, sd = sqrt(residual_var[j]))
    }
    y_var <- apply(y, 2, var)
    b_hat <- matrix(NA_real_, nrow = p, ncol = m)
    for (b in unique_blocks) {
        set.seed(seed_base + b)
        idx <- which(blocks == b)
        Z <- rblock_ar1(n, length(idx), maf_to_geno_probs(maf_per_block[b]), rho)
        Z <- standardize_cols(Z)
        b_hat[idx, ] <- crossprod(Z, y)/zz[idx]
    }
    se_hat <- matrix(NA_real_, nrow = p, ncol = m)
    for (j in seq_len(m)) se_hat[, j] <- sqrt(y_var[j]/zz)
    list(beta_hat = b_hat, se_hat = se_hat, y_var = y_var)
}
