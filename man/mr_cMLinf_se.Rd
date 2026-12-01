\name{mr_cMLinf_se}
\alias{mr_cMLinf_se}
\alias{subset_mr_ld}
\title{Chosen-model covariance adjustment and aligned LD subsetting}
\usage{
mr_cMLinf_se(object, b_exp, b_out, se_exp, se_out,
  ld = NULL, n_X = NULL, n_Y = NULL,
  use_ss = FALSE, r2_threshold = 0)

subset_mr_ld(ld, indices)
}
\arguments{
\item{object}{A fit from \code{\link{mr_cMLinf}} for these exact inputs.}
\item{b_exp, b_out, se_exp, se_out}{Summary statistics in exactly the fitted SNP order.}
\item{ld}{A list with aligned integer \code{blocks} and named base-R correlation
matrices \code{R_list}. NULL gives independent SNPs.}
\item{n_X, n_Y}{GWAS sample sizes, required when \code{use_ss=TRUE}.}
\item{use_ss}{Include the same-GWAS covariance term, distinct from cross-GWAS overlap.}
\item{r2_threshold}{Squared-correlation threshold between zero and one.}
\item{indices}{Distinct 1-based pool indices, optionally reordered.}
}
\description{Calculates a sandwich SE on the selected retained set without
changing the point estimate or K. Subsetting preserves correlation-matrix
alignment under selection and reordering.}
\details{The SE helper does not replace fields in \code{object}; it returns the
new SE separately. With \code{ld=NULL}, \code{use_ss=TRUE} adds only the
within-GWAS covariance term. Supplied correlation matrices must be symmetric,
have unit diagonal, and follow the current SNP ordering within each block.}
\value{\code{mr_cMLinf_se} returns \code{se} and \code{se_tau}, the SEs of the
causal estimate and heterogeneity variance. \code{subset_mr_ld} returns a new
\code{blocks}/\code{R_list} list aligned to the requested index order.}
