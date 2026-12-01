\name{mr_cMLinf}
\alias{mr_cMLinf}
\alias{mr_cMLinf_reselect}
\title{Fit MR-cML-inf or reselect its model-size penalty}
\usage{
mr_cMLinf(b_exp, b_out, se_exp, se_out,
  K_vec = 0:(length(b_exp) - 2), random_start = 0,
  maxit = 100, random_seed = 0, print.ind = NULL, n,
  blocks = NULL, R_list = NULL, n_X = NULL, n_Y = NULL,
  r2_threshold = 0, use_ss = TRUE,
  penalty = c("loglogn_logp", "2logp", "bic"), eta = 0,
  keep_fits = FALSE, warn_convergence = TRUE)

mr_cMLinf_reselect(object,
  penalty = c("loglogn_logp", "2logp", "bic"),
  eta = 0, warn_convergence = TRUE)
}
\arguments{
\item{b_exp, b_out}{Finite numeric vectors of harmonized exposure and outcome effects.}
\item{se_exp, se_out}{Positive finite sampling standard errors in matching SNP order.}
\item{K_vec}{Distinct candidate trimmed counts between zero and \code{length(b_exp)-2}.
Specify a tractable grid for large SNP sets; no automatic statistical cap is imposed.}
\item{random_start}{Additional random starts beyond the deterministic start.
For example, five means six starts per candidate K.}
\item{maxit}{Maximum outer iterations; convergence and final-set stability are reported.}
\item{random_seed}{Positive seed for randomized starting values; zero leaves the RNG unchanged.}
\item{print.ind}{Compatibility argument passed to the fitting routine.}
\item{n}{GWAS sample size \code{min(n_X,n_Y)}, never the SNP count.
May be omitted when both sample sizes are supplied.}
\item{blocks}{Integer LD block IDs aligned to the input SNP order.}
\item{R_list}{Named list of symmetric correlation matrices, one per block.
Rows and columns follow input order within that block.}
\item{n_X, n_Y}{Exposure and outcome GWAS sample sizes. Supply both with LD arguments.}
\item{r2_threshold}{Optionally zero LD entries whose squared correlation is smaller.}
\item{use_ss}{Include the same-GWAS cross-SNP covariance component when the full
LD/sample-size interface is supplied. This is distinct from exposure-outcome overlap.}
\item{penalty}{Per-trimmed-SNP coefficient: \code{loglogn_logp} uses
\eqn{\log(\log n)\log p}; \code{2logp} uses \eqn{2(1+\eta)\log p};
\code{bic} uses \eqn{\log n}. All logarithms are natural.}
\item{eta}{Nonnegative multiplier parameter for \code{2logp}; zero gives \eqn{2K\log p}.}
\item{keep_fits}{Retain per-K fits, partitions and start diagnostics for reselection.
The dense per-K departure matrix costs about \eqn{8p|K\_vec|} bytes.}
\item{warn_convergence}{Warn about failed or nonconverged candidates and invalid inference.}
\item{object}{A fit generated with \code{keep_fits=TRUE} for penalty reselection.}
}
\description{Uses revised trimming scores, retained-set adjusted profile-score
refits and high-dimensional model selection. Reselection changes the penalty
without refitting the per-K models.}
\details{
For residual \eqn{e_i=b_{Yi}-\theta b_{Xi}} and working variance
\eqn{v_i=se_{Yi}^2+\theta^2se_{Xi}^2+\tau^2}, trimming ranks
\eqn{e_i^2/v_i+\log(1+\tau^2/se_{Yi}^2)}. Model selection minimizes its sum
over retained SNPs plus the total K penalty.

\code{bic} changes only the penalty; it still uses the revised likelihood and
trimming and does not reproduce the earlier MR-cML-inf implementation.

Without a complete LD interface the returned SE is diagonal, even when
sample sizes were supplied only to infer n. Use \code{\link{mr_cMLinf_se}} to
obtain chosen-model LD or same-GWAS SEs without repeating all per-K fits.
The underlying estimator assumes non-overlapping exposure and outcome GWASs.

Finite nonconverged candidates remain eligible, matching the study implementation.
Check \code{BIC_converged}, \code{BIC_inference_ok} and \code{diagnostics}.
The package does not silently filter failed convergence checks. Invalid SEs
give missing P-values. Model averaging retains the existing formula; its
coverage is not established by the example.
}
\value{A list retaining the study's compatibility names, including
\code{BIC_theta}, \code{BIC_se}, \code{BIC_p}, \code{BIC_K},
\code{BIC_invalid}, \code{BIC_valid}, \code{BIC_tau2}, \code{BIC_vec},
\code{penalty_per_snp}, \code{diagnostics}, \code{BIC_converged}, and
\code{BIC_inference_ok}. Indices refer to the supplied SNP order.
\code{BIC_tau} is an alias of the heterogeneity variance, not its SD.
The \code{BIC_*} names apply to the selected criterion for every penalty.}
\seealso{\code{\link{mr_cMLinf_summary}}, \code{\link{mr_cMLinf_se}}}
\examples{
sim <- simulate_mr_data(p_total=40, p_null=20, block_size=10,
  n_x=500, n_select=500, n_y=500, n_outlying=2,
  scenarios="baseline", seed=1)
d <- select_mr_data(sim, "baseline", lambda=0)
fit <- mr_cMLinf(d$data$b_exp, d$data$b_out,
  d$data$se_exp, d$data$se_out, n=d$n, K_vec=0:2,
  penalty="loglogn_logp", keep_fits=TRUE, warn_convergence=FALSE)
mr_cMLinf_summary(fit)
other <- mr_cMLinf_reselect(fit, "2logp", warn_convergence=FALSE)
other$penalty_per_snp
}
