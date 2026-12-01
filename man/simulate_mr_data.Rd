\name{simulate_mr_data}
\alias{simulate_mr_data}
\alias{select_mr_data}
\title{Generate paired study scenarios with independent exposure screening}
\usage{
simulate_mr_data(p_total = 200L, p_null = 100L,
  n_x = 2000L, n_select = 2000L, n_y = 2000L,
  theta = 0.3, rho = 0, block_size = 20L,
  n_outlying = 5L, exposure_h2 = 0.2375,
  diffuse_variance = 0.0296875, outlying_variance = 0.2,
  scenarios = c("baseline", "balanced", "mixed"),
  variance_regime = c("fixed_total", "original"), seed = 1L)

select_mr_data(simulation, scenario = "mixed", lambda = 0)
}
\arguments{
\item{p_total}{Total candidate SNPs; a multiple of block_size.}
\item{p_null}{SNPs with zero joint exposure and diffuse effects.
With LD, these occupy whole blocks.}
\item{n_x, n_select, n_y}{Sample sizes for three separate, non-overlapping GWASs,
each at least 100.}
\item{theta}{True causal effect. Zero generates a causal-null scenario.}
\item{rho}{AR(1) genotype correlation in each block, in [0,1). Zero gives no LD.}
\item{block_size}{SNPs per genotype block. With LD, p_null must also be a multiple.}
\item{n_outlying}{Number of directional marginal outliers in the mixed scenario.}
\item{exposure_h2}{Fixed exposure heritability in fixed_total mode.}
\item{diffuse_variance}{Total diffuse genetic variance in fixed_total mode.}
\item{outlying_variance}{Total outlying-component genetic variance.}
\item{scenarios}{Any distinct subset of baseline, balanced and mixed.}
\item{variance_regime}{fixed_total normalizes genetic components by their LD
quadratic forms. original retains raw exposure effects with variance 5e-5
and diffuse SD 0.25/sqrt(n_y), matching the earlier no-LD study design.}
\item{seed}{Integer replicate index, 1 to 1000000, entering the study's separate
effect, exposure, screening and outcome seed schedules.}
\item{simulation}{Output of simulate_mr_data.}
\item{scenario}{One scenario present in simulation$data.}
\item{lambda}{Absolute Z threshold in the independent screening GWAS;
zero means the entire candidate set. This is not the q screening-level scale
used in the empirical FDR-calibrated analysis.}
}
\description{Simulates blockwise standardized genotypes and marginal GWAS
summaries for three pleiotropy scenarios. Screening uses its own sample and
does not require same-dataset winner's-curse correction.}
\details{
Baseline has no pleiotropy; balanced adds diffuse pleiotropy; mixed also adds
directional marginal outliers. Block MAFs follow Uniform(0.1,0.4).
Genotypes follow the original Markov-copy mechanism with correlation
\eqn{\rho^{|j-k|}}. Exposure effects initially follow N(0,5e-5); fixed_total
mode rescales them to the requested genetic variance. Null SNPs occupy the
last p_null positions. Diffuse effects are zero on these nulls.

Outlying marginal departures begin as Uniform(0.2,0.3) times the sign of the
exposure effect on sampled signal SNPs. Under LD, the joint outlying
effects solve R alpha = delta and are normalized by alpha' R alpha.
Their marginal support is therefore the specified outlying set.

Outcome residual variance is max(1 - genetic variance, 0.5), including genetic
cross-terms. Reported marginal GWAS SEs follow the study's
sqrt(var(phenotype)/sum(standardized genotype squared)) approximation.
Genotypes are regenerated blockwise for cross-products, avoiding a full
sample-by-SNP matrix. Existing global RNG state is restored afterward.

With nulls or LD, diffuse marginal departures generally do not imply one
common inlier heterogeneity variance. For heterogeneity evaluation, fit the
K=0 APS model on the true selected inliers as a reference.
}
\value{simulate_mr_data returns data frames in \code{data}, oracle \code{ld},
\code{truth}, genetic-variance \code{checks}, and \code{settings}.
Each data frame contains synthetic SNP IDs, b_exp, b_out, se_exp, se_out,
b_select and se_select. select_mr_data returns the selected data and aligned
LD, original pool indices, sample sizes, and outlying indices in both the
pool and the selected set. Fewer than three selected SNPs gives an error.}
\examples{
s <- simulate_mr_data(p_total=40, p_null=20, block_size=10,
  n_x=500, n_select=500, n_y=500, n_outlying=2,
  rho=0.5, seed=1)
s$checks
selected <- select_mr_data(s, "mixed", lambda=1)
nrow(selected$data)
}
