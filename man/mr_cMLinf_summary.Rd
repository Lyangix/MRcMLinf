\name{mr_cMLinf_summary}
\alias{mr_cMLinf_summary}
\title{Summarize a selected MR-cML-inf model}
\usage{mr_cMLinf_summary(object, level = 0.95)}
\arguments{
\item{object}{A result from \code{\link{mr_cMLinf}}.}
\item{level}{Normal-Wald confidence level between zero and one.}
}
\description{Returns selected-model estimates, normal-Wald confidence limits,
trimmed model size, heterogeneity variance, penalty and diagnostic flags.}
\value{A one-row data frame. The upper-boundary flag indicates that the selected
K is the largest searched K, including when the search grid is restricted.}
\details{A finite confidence interval is not itself evidence of convergence.
Inspect the \code{converged} and \code{inference_ok} columns.}
