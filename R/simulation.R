with_simulation_rng <- function(code) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(list = ".Random.seed", envir = .GlobalEnv)
  })
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  force(code)
}

simulate_mr_data <- function(p_total = 200L, p_null = 100L,
                             n_x = 2000L, n_select = 2000L, n_y = 2000L,
                             theta = 0.3, rho = 0, block_size = 20L,
                             n_outlying = 5L, exposure_h2 = 0.2375,
                             diffuse_variance = 0.0296875,
                             outlying_variance = 0.2,
                             scenarios = c("baseline", "balanced", "mixed"),
                             variance_regime = c("fixed_total", "original"), seed = 1L) {
  variance_regime <- match.arg(variance_regime)
  integer_scalar <- function(x, lower) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x == floor(x) && x >= lower && x <= .Machine$integer.max
  for (name in c("p_total", "block_size"))
    if (!integer_scalar(get(name), 1)) stop(name, " must be a positive integer.")
  if (!integer_scalar(p_null, 0) || p_null >= p_total)
    stop("p_null must be an integer between 0 and p_total-1.")
  if (p_total %% block_size != 0) stop("p_total must be a multiple of block_size.")
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) || rho < 0 || rho >= 1)
    stop("rho must be between 0 (inclusive) and 1 (exclusive).")
  if (rho > 0 && p_null %% block_size != 0)
    stop("With LD, p_null must be a multiple of block_size so null SNPs occupy whole blocks.")
  for (name in c("n_x", "n_select", "n_y"))
    if (!integer_scalar(get(name), 100)) stop(name, " must be an integer >=100.")
  if (!integer_scalar(seed, 1) || seed > 1000000L) stop("seed must be an integer from 1 to 1000000.")
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta)) stop("theta must be finite.")
  if (!integer_scalar(n_outlying, 0) || n_outlying > p_total - p_null)
    stop("n_outlying must not exceed the number of signal SNPs.")
  if (!is.numeric(exposure_h2) || length(exposure_h2) != 1L || !is.finite(exposure_h2) ||
      exposure_h2 <= 0 || exposure_h2 >= 1) stop("exposure_h2 must be between 0 and 1.")
  for (name in c("diffuse_variance", "outlying_variance")) {
    x <- get(name)
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0)
      stop(name, " must be a finite nonnegative variance.")
  }
  if (n_outlying == 0 && outlying_variance > 0 && "mixed" %in% scenarios)
    stop("Positive outlying_variance in the mixed scenario requires n_outlying > 0.")
  allowed <- c("baseline", "balanced", "mixed")
  if (!is.character(scenarios) || !length(scenarios) || anyNA(scenarios) ||
      any(!scenarios %in% allowed) || anyDuplicated(scenarios)) stop("Invalid or duplicated scenarios.")
  p_signal <- p_total - p_null
  if (p_signal < 3L) stop("At least three signal SNPs are needed to normalize genetic effects.")

  with_simulation_rng({
    ld <- make_oracle_ld(p_total, block_size, rho, 1000000L)
    quad <- function(x) block_quad(x, ld$blocks, ld$R_list)
    set.seed(20260709L + p_total + block_size)
    maf <- runif(ld$n_blocks, 0.1, 0.4)
    set.seed(6000000L + seed)
    gamma <- c(rnorm(p_signal, 0, sqrt(5e-5)), rep(0, p_null))
    if (variance_regime == "fixed_total") gamma <- gamma * sqrt(exposure_h2 / quad(gamma))
    alpha_base <- c(rnorm(p_signal), rep(0, p_null))
    alpha_bal <- if (variance_regime == "fixed_total") {
      alpha_base * sqrt(diffuse_variance / quad(alpha_base))
    } else 0.25 / sqrt(n_y) * alpha_base
    invalid <- if (n_outlying) sample.int(p_signal, n_outlying) else integer(0)
    delta <- numeric(p_total)
    if (n_outlying) delta[invalid] <- runif(n_outlying, 0.2, 0.3) * sign(gamma[invalid])
    alpha_dir <- if (n_outlying && outlying_variance > 0) {
      raw <- block_R_solve(delta, ld$blocks, ld$R_list)
      raw * sqrt(outlying_variance / quad(raw))
    } else numeric(p_total)
    # Four phenotype columns preserve the original trajectory residual seeds:
    # baseline, balanced, directional-only (internal), and mixed.
    alpha4 <- cbind(numeric(p_total), alpha_bal, alpha_dir, alpha_bal + alpha_dir)
    beta_y <- sweep(alpha4, 1, theta * gamma, "+")
    gx <- quad(gamma)
    gy <- apply(beta_y, 2, quad)
    residual_x <- if (variance_regime == "fixed_total") 1 - exposure_h2 else max(1 - gx, 0.5)
    residual_y <- pmax(1 - gy, 0.5)
    x <- simulate_marginal_summary(matrix(gamma, ncol = 1), maf, ld$blocks,
      rho, n_x, residual_x, 100000000L + 1000L * seed)
    screen <- simulate_marginal_summary(matrix(gamma, ncol = 1), maf, ld$blocks,
      rho, n_select, residual_x, 300000000L + 1000L * seed)
    y <- simulate_marginal_summary(beta_y, maf, ld$blocks,
      rho, n_y, residual_y, 200000000L + 1000L * seed)
    column <- c(baseline = 1L, balanced = 2L, mixed = 4L)
    SNP <- sprintf("sim_snp%06d", seq_len(p_total))
    data <- lapply(scenarios, function(scenario) {
      j <- column[[scenario]]
      data.frame(SNP = SNP, b_exp = as.numeric(x$beta_hat[, 1]),
        b_out = as.numeric(y$beta_hat[, j]), se_exp = as.numeric(x$se_hat[, 1]),
        se_out = as.numeric(y$se_hat[, j]), b_select = as.numeric(screen$beta_hat[, 1]),
        se_select = as.numeric(screen$se_hat[, 1]), stringsAsFactors = FALSE)
    })
    names(data) <- scenarios
    invalid_by_scenario <- setNames(lapply(scenarios, function(scenario)
      if (scenario == "mixed" && outlying_variance > 0) invalid else integer(0)), scenarios)
    checks <- do.call(rbind, lapply(scenarios, function(scenario) {
      j <- column[[scenario]]
      data.frame(scenario = scenario, exposure_genetic_variance = gx,
        exposure_residual_variance = residual_x, exposure_h2 = gx / (gx + residual_x),
        diffuse_genetic_variance = if (scenario == "baseline") 0 else quad(alpha_bal),
        outlying_genetic_variance = if (scenario == "mixed") quad(alpha_dir) else 0,
        outcome_genetic_variance = gy[j], outcome_residual_variance = residual_y[j],
        outcome_h2 = gy[j] / (gy[j] + residual_y[j]), stringsAsFactors = FALSE)
    }))
    list(data = data, ld = list(blocks = ld$blocks, R_list = ld$R_list),
      truth = list(theta = theta, gamma_joint = gamma,
        beta_x_marginal = block_R_times(gamma, ld$blocks, ld$R_list),
        alpha_bal_joint = alpha_bal, alpha_dir_joint = alpha_dir,
        outlying_marginal = block_R_times(alpha_dir, ld$blocks, ld$R_list),
        outlying_indices = invalid_by_scenario,
        beta_y_joint = setNames(lapply(scenarios, function(s) beta_y[, column[[s]]]), scenarios)),
      checks = checks,
      settings = list(p_total = p_total, p_null = p_null, p_signal = p_signal,
        n_x = n_x, n_select = n_select, n_y = n_y, theta = theta, rho = rho,
        block_size = block_size, n_outlying = n_outlying,
        exposure_h2 = exposure_h2, diffuse_variance = diffuse_variance,
        outlying_variance = outlying_variance, variance_regime = variance_regime,
        seed = seed, scenarios = scenarios, maf_per_block = maf,
        rng_kind = RNGkind()))
  })
}

select_mr_data <- function(simulation, scenario = "mixed", lambda = 0) {
  if (!is.list(simulation) || is.null(simulation$data) ||
      !is.character(scenario) || length(scenario) != 1L || is.na(scenario) ||
      !scenario %in% names(simulation$data)) stop("Choose a scenario present in simulation$data.")
  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0)
    stop("lambda must be a finite, nonnegative absolute-Z threshold; zero uses the full set.")
  d <- simulation$data[[scenario]]
  indices <- if (lambda == 0) seq_len(nrow(d)) else which(abs(d$b_select / d$se_select) > lambda)
  if (length(indices) < 3L) stop("Fewer than three SNPs pass independent screening; lower lambda.")
  truth <- simulation$truth$outlying_indices[[scenario]]
  list(data = d[indices, , drop = FALSE], indices = indices,
    ld = subset_mr_ld(simulation$ld, indices),
    n_x = simulation$settings$n_x, n_y = simulation$settings$n_y,
    n_select = simulation$settings$n_select, n = min(simulation$settings$n_x, simulation$settings$n_y),
    scenario = scenario, lambda = lambda, theta_true = simulation$truth$theta,
    outlying_local = which(indices %in% truth), outlying_pool = truth)
}
