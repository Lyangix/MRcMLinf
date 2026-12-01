#!/usr/bin/env Rscript
# Study trajectory setting: 10,000 SNPs, 5,000 null SNPs, no LD or RB.
# Three independent GWAS samples: n_x = n_select = n_y = 20,000.
# Scenarios: baseline, balanced, mixed (50 outlying SNPs in mixed).
# Fixed component genetic variances: exposure 0.2375, diffuse 0.0296875,
# outlying 0.2. True causal effect 0.3.
# Penalty: K * log(log(n)) * log(p).
# Default: 1,000 repetitions, Full set plus lambda = 0.5, 0.75, ..., 4.
# K search: 0:50 for baseline/balanced and 0:150 for mixed.
# Requires MRcMLinf >= 0.1.1 or the MRcMLinf source checkout (base R only).
# Run: Rscript run_simulation.R
# For a replicate chunk: --first=1 --replicates=10 --out=results/chunk001
# Source provenance and upstream licenses: see the MRcMLinf package notices.
arg_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script <- normalizePath(sub("^--file=", "", arg_file[1]), mustWork = TRUE)
locations <- unique(c(dirname(script), dirname(dirname(script)), getwd()))
source_roots <- locations[file.exists(file.path(locations, "load.R")) &
  dir.exists(file.path(locations, "R"))]
checkout <- length(source_roots) > 0L
if (checkout) {
  root <- source_roots[1L]
  source(file.path(root, "load.R"))
} else {
  if (!requireNamespace("MRcMLinf", quietly = TRUE) ||
      utils::packageVersion("MRcMLinf") < "0.1.1")
    stop("Install MRcMLinf >= 0.1.1, or place this script in its source checkout.")
  library(MRcMLinf)
}
args <- commandArgs(TRUE)
if (any(!grepl("^--[^=]+=.+$", args))) stop("Arguments use --name=value syntax.")
keys <- sub("=.*$", "", sub("^--", "", args))
if (anyDuplicated(keys)) stop("Duplicate command-line options.")
allowed <- c("replicates", "first", "p", "null", "n", "n-x", "n-select", "n-y",
  "block-size", "rho", "outliers", "kmax", "lambdas", "theta", "out", "variance")
if (any(!keys %in% allowed)) stop("Unknown options: ", paste(setdiff(keys, allowed), collapse = ", "))
values <- setNames(sub("^[^=]*=", "", args), keys)
option <- function(name, default) if (name %in% names(values)) values[[name]] else default
integer_option <- function(name, default) {
  value <- suppressWarnings(as.numeric(option(name, default)))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) ||
      abs(value) > .Machine$integer.max) stop("--", name, " must be an integer.")
  as.integer(value)
}
reps <- integer_option("replicates", "1000")
first <- integer_option("first", "1")
p <- integer_option("p", "10000"); null <- integer_option("null", "5000")
n <- integer_option("n", "20000")
nx <- integer_option("n-x", n); ns <- integer_option("n-select", n); ny <- integer_option("n-y", n)
block <- integer_option("block-size", "50"); rho <- as.numeric(option("rho", "0"))
outliers <- integer_option("outliers", "50")
theta <- as.numeric(option("theta", "0.3"))
lambdas <- as.numeric(strsplit(option("lambdas", paste(c(0, seq(0.5, 4, 0.25)), collapse = ",")), ",", fixed = TRUE)[[1]])
kmax_option <- if ("kmax" %in% names(values)) integer_option("kmax", NULL) else NULL
out <- option("out", if (checkout) file.path(root, "simulation", "output") else
  file.path(getwd(), "MRcMLinf-simulation-output"))
variance <- option("variance", "fixed_total")
if (!is.finite(reps) || reps < 1 || !is.finite(first) || first < 1 ||
    first + reps - 1 > 1000000L) stop("Invalid replicate range.")
if (any(!is.finite(lambdas)) || any(lambdas < 0) || anyDuplicated(lambdas)) stop("Invalid lambda grid.")
if (!is.null(kmax_option) && (!is.finite(kmax_option) || kmax_option < 0)) stop("Invalid kmax.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rows <- list(); checks <- list()
fit_warning <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(tryCatch(force(expr), error = identity),
    warning = function(w) { messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(value = value, warnings = paste(unique(messages), collapse = " | "))
}
for (replicate in seq.int(first, length.out = reps)) {
  sim <- simulate_mr_data(p_total=p, p_null=null, n_x=nx, n_select=ns, n_y=ny,
    theta=theta, rho=rho, block_size=block, n_outlying=outliers,
    variance_regime=variance, seed=replicate)
  check <- sim$checks;check$replicate <- replicate;checks[[length(checks)+1L]] <- check
  for (scenario in names(sim$data)) for (lambda in lambdas) {
    selected <- tryCatch(select_mr_data(sim, scenario, lambda), error=identity)
    fit <- NULL; error <- ""; warning <- ""; reference_tau2 <- NA_real_; reference_converged <- NA
    if (inherits(selected, "error")) error <- conditionMessage(selected) else {
      d <- selected$data
      cap <- if (!is.null(kmax_option)) kmax_option else if (p <= 200L) 10L else
        if (scenario=="mixed") 150L else 50L
      result <- fit_warning(mr_cMLinf(d$b_exp,d$b_out,d$se_exp,d$se_out,
        n=selected$n,K_vec=0:min(cap,nrow(d)-2L),penalty="loglogn_logp",keep_fits=TRUE))
      warning <- result$warnings
      if (inherits(result$value,"error")) error <- conditionMessage(result$value) else fit <- result$value
      # Oracle APS reference on the true SELECTED inliers, not one nominal tau2.
      inliers <- setdiff(seq_len(nrow(d)),selected$outlying_local)
      if (!length(selected$outlying_local) && !is.null(fit)) {
        zero <- fit$per_K[fit$per_K$K==0L,,drop=FALSE]
        reference_tau2 <- zero$tau2;reference_converged <- zero$converged
      } else if (length(inliers)>=3L) {
        oracle <- fit_warning(mr_cMLinf(d$b_exp[inliers],d$b_out[inliers],
          d$se_exp[inliers],d$se_out[inliers],n=selected$n,K_vec=0L))$value
        if (!inherits(oracle,"error")) {reference_tau2<-oracle$BIC_tau2;reference_converged<-oracle$BIC_converged}
      }
    }
    adjusted <- NULL
    if (!is.null(fit)) {
      adjusted <- tryCatch(mr_cMLinf_se(fit,d$b_exp,d$b_out,d$se_exp,d$se_out,
        ld=selected$ld,n_X=nx,n_Y=ny,use_ss=TRUE),error=identity)
    }
    for (flavor in c("naive",if(rho==0)"same_gwas" else "ld_same_gwas")) {
      se_hat <- if(is.null(fit))NA_real_ else if(flavor=="naive")fit$BIC_se else
        if(inherits(adjusted,"error"))NA_real_ else adjusted$se
      bh <- if(is.null(fit))NA_real_ else fit$BIC_theta
      valid <- is.finite(bh)&&is.finite(se_hat)&&se_hat>0
      pv <- if(valid)2*pnorm(-abs(bh/se_hat)) else NA_real_
      nsel <- if(inherits(selected,"error"))0L else nrow(selected$data)
      truth <- if(inherits(selected,"error"))integer(0) else selected$outlying_local
      estimated <- if(is.null(fit))integer(0) else fit$BIC_invalid
      rows[[length(rows)+1L]] <- data.frame(replicate=replicate,scenario=scenario,
        theta_true=theta,lambda=lambda,se_flavor=flavor,n_selected=nsel,
        estimate=bh,se=se_hat,p_value=pv,valid=valid,
        covered=if(valid)abs(bh-theta)<=qnorm(.975)*se_hat else NA,
        reject_005=if(valid)pv<.05 else NA,
        K=if(is.null(fit))NA_integer_ else fit$BIC_K,
        tau2=if(is.null(fit))NA_real_ else fit$BIC_tau2,
        converged=if(is.null(fit))FALSE else fit$BIC_converged,
        exact_recovery=!is.null(fit)&&setequal(truth,estimated),
        TPR=if(is.null(fit)||!length(truth))NA_real_ else length(intersect(truth,estimated))/length(truth),
        FDP=if(is.null(fit))NA_real_ else if(!length(estimated))0 else length(setdiff(estimated,truth))/length(estimated),
        oracle_tau2=reference_tau2,oracle_converged=reference_converged,
        oracle_reference="APS on true selected inliers",error=error,warnings=warning,
        stringsAsFactors=FALSE)
    }
    cat("replicate",replicate,scenario,"lambda",lambda,"selected",nsel,"\n")
  }
  write.csv(do.call(rbind,rows),file.path(out,"fits.csv"),row.names=FALSE)
  write.csv(do.call(rbind,checks),file.path(out,"dgp_checks.csv"),row.names=FALSE)
}
fits <- do.call(rbind,rows)
groups <- split(fits,interaction(fits$scenario,fits$lambda,fits$se_flavor,drop=TRUE))
summaries <- lapply(groups,function(x) {
  valid <- x$valid
  data.frame(scenario=x$scenario[1],theta_true=x$theta_true[1],lambda=x$lambda[1],
    se_flavor=x$se_flavor[1],n_total=nrow(x),n_valid=sum(valid),n_invalid=sum(!valid),
    n_nonconverged=sum(!x$converged),mean_n_selected=mean(x$n_selected),
    mean_K=mean(x$K,na.rm=TRUE),mean_bias=mean(x$estimate-theta,na.rm=TRUE),
    coverage_among_valid=if(any(valid))mean(x$covered[valid]) else NA_real_,
    covered_fraction_all_repetitions=sum(x$covered,na.rm=TRUE)/nrow(x),
    rejection_among_valid=if(any(valid))mean(x$reject_005[valid]) else NA_real_,
    rejection_label=if(theta==0)"type_I_error_among_valid" else "power_among_valid",
    exact_recovery_all_repetitions=mean(x$exact_recovery),
    mean_TPR=if(all(is.na(x$TPR)))NA_real_ else mean(x$TPR,na.rm=TRUE),
    mean_FDP=if(all(is.na(x$FDP)))NA_real_ else mean(x$FDP,na.rm=TRUE))
})
write.csv(do.call(rbind,summaries),file.path(out,"summary.csv"),row.names=FALSE)
saveRDS(list(options=as.list(values),simulation_settings=sim$settings,
  first=first,replicates=reps,lambdas=lambdas,kmax=kmax_option,
  default_kmax_rule="10 for p<=200; otherwise 150 for mixed and 50 for baseline/balanced",
  R=R.version.string,session=capture.output(sessionInfo())),file.path(out,"metadata.rds"))
cat("Wrote fits.csv, summary.csv, dgp_checks.csv and metadata.rds to",normalizePath(out),"\n")
