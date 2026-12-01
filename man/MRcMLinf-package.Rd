\name{MRcMLinf-package}
\alias{MRcMLinf-package}
\alias{MRcMLinf}
\docType{package}
\title{MR-cML-inf with revised trimming and high-dimensional model selection}
\description{Robust random-effects constrained maximum likelihood for harmonized
two-sample Mendelian randomization summary statistics, with a portable
genotype-based simulation generator.}
\details{Start with \code{\link{mr_cMLinf}} for estimation and
\code{\link{simulate_mr_data}} for simulated data. The default total model-size
penalty is \eqn{K\log(\log n)\log p}; \eqn{n} is the minimum GWAS sample size
and \eqn{p} is the candidate count before trimming.}
\author{Yang Liu and Wei Pan. See the package DESCRIPTION and license notices
for contributors and upstream acknowledgments.}
\seealso{\code{\link{mr_cMLinf_summary}}, \code{\link{mr_cMLinf_se}}}
