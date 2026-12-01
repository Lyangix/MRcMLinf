# MRcMLinf

MR-cML-inf fits a robust random-effects Mendelian randomization model toharmonized exposure and outcome GWAS summary statistics. It trims outlyingSNPs and estimates diffuse heterogeneity among retained SNPs.

This repository contains the trimming criterion, the default totalpenalty **`K * log(log(n)) * log(p)`**, alternative penalty options, agenotype-based simulation generator, and a small example. 

## Start here

You can run the code directly from a downloaded checkout:

```r
source("/path/to/MRcMLinf/load.R")
```

Or install it as an R package using R >= 4.1:

```sh
R CMD INSTALL /path/to/MRcMLinf
```

```r
library(MRcMLinf)
```

To run the complete small example from any working directory:

```sh
Rscript /path/to/MRcMLinf/examples/small_example.R
```

For an installed package, the same example is available via
`system.file("examples", "small_example.R", package="MRcMLinf")`.

## A small example

```r
sim <- simulate_mr_data(
  p_total = 200, p_null = 100, block_size = 20,
  n_x = 3000, n_select = 3000, n_y = 3000,
  theta = 0.3, rho = 0, n_outlying = 5, seed = 3
)
selected <- select_mr_data(sim, scenario = "mixed", lambda = 1)
d <- selected$data

fit <- mr_cMLinf(
  d$b_exp, d$b_out, d$se_exp, d$se_out,
  n = selected$n, K_vec = 0:10,
  penalty = "loglogn_logp",
  random_start = 2, random_seed = 2026, keep_fits = TRUE
)
mr_cMLinf_summary(fit)
d$SNP[fit$BIC_invalid]
```

The example uses 200 candidate SNPs, 100 null SNPs, five outlying SNPs, no LD, and three independent GWAS samples of 3,000 participants each. At `lambda=1`, 99 SNPs pass independent exposure screening, including all five true outlying SNPs. MR-cML-inf trims exactly those five.

The estimate is about 0.235, its diagonal SE is 0.056, and the 95% normal-Wald interval is approximately [0.126, 0.344]; the simulated effect is 0.3.

## Fit your summary statistics

Supply equal-length finite numeric vectors in matching SNP order. Exposure and outcome effects must refer to the same effect allele, and SEs must be positive.

```r
fit <- mr_cMLinf(
  b_exp = exposure_beta, b_out = outcome_beta,
  se_exp = exposure_se, se_out = outcome_se,
  n = min(n_exposure, n_outcome),
  K_vec = 0:50, penalty = "loglogn_logp"
)
mr_cMLinf_summary(fit)
```

**`n` is the minimum GWAS sample size.** The penalty's `p` is the input candidate count **before trimming**. Choose a sensible `K_vec` explicitly for large problems: the compatibility default searches every K from zero through `p-2` and can be slow.

| `penalty` | Total penalty |
|---|---|
| `"loglogn_logp"` (default) | `K * log(log(n)) * log(p)` |
| `"2logp"`, `eta=0` | `2 * K * log(p)` |
| `"2logp"`, `eta>0` | `2 * (1 + eta) * K * log(p)` |
| `"bic"` | `K * log(n)` |

To change penalties without repeating APS fitting, retain per-K fits and use:

```r
alternative <- mr_cMLinf_reselect(fit, "2logp", eta = 0.1)
```

This requires the original call to use `keep_fits=TRUE`.

`BIC_theta`, `BIC_se`, `BIC_p`, `BIC_K` and related names are retained for compatibility with the study code, regardless of the chosen penalty. `BIC_invalid` gives trimmed positions in the supplied SNP order, and `BIC_valid` gives retained positions. 

## Numerical diagnostics

Check `fit$BIC_converged`, `fit$BIC_inference_ok`, and `fit$diagnostics`.

`random_start=5` means five extra starts plus the deterministic start **for
each K**. `random_seed` makes these starts reproducible. 

## LD and same-GWAS covariance

An LD object has an integer `blocks` vector and a named `R_list` of base-R correlation matrices. Matrix rows/columns must follow the current input SNP order within each block. Use `subset_mr_ld()` whenever subsetting or reordering SNPs. The simulation selector does this automatically.

For the chosen fitted model, you can obtain adjusted SEs without refitting:

```r
se_adjusted <- mr_cMLinf_se(
  fit, d$b_exp, d$b_out, d$se_exp, d$se_out,
  ld = selected$ld,
  n_X = selected$n_x, n_Y = selected$n_y, use_ss = TRUE
)
se_adjusted$se
```

`use_ss` is a cross-SNP covariance term **within each GWAS**, distinct from exposure-outcome sample overlap. With `ld=NULL`, it can add only this term. The helper returns SEs separately and does not overwrite `fit$BIC_se`.

Alternatively, pass `blocks`, `R_list`, `n_X`, and `n_Y` together to `mr_cMLinf()`. That computes adjusted SEs for every K and can be slower. Supplying only sample sizes to infer `n` retains diagonal inference.

## Simulation generation

The generator returns paired scenarios sharing exposure/screening GWASs:

| Scenario | Diffuse pleiotropy | Outlying marginal SNPs |
|---|---|---|
| `baseline` | none | none |
| `balanced` | present | none |
| `mixed` | present | `n_outlying` |

Genotypes use the study's blockwise Markov-copy mechanism, with block MAFs Uniform(0.1,0.4) and within-block correlation `rho^abs(j-k)`. Genotypes are standardized within each sample. Marginal GWAS SEs follow the original `sqrt(var(phenotype) / sum(genotype^2))` approximation. The large genotype matrix is regenerated blockwise for cross-products rather than stored whole.

The default `variance_regime="fixed_total"` fixes exposure heritability at 0.2375, diffuse genetic variance at 0.0296875, and outlying genetic variance at 0.2, normalizing each component with its LD quadratic form. Null SNPs are zero-effect SNPs; with LD, they occupy whole blocks. For outliers under LD, joint effects solve `R * alpha_dir = delta`, so the **marginal** outlying support remains the requested SNP set. Outcome residual variance follows `max(1 - total_genetic_variance, 0.5)`, including cross-terms.

The `original` variance regime retains raw exposure variance `5e-5` per signal and diffuse SD `0.25/sqrt(n_y)`, for the earlier 5,000-SNP no-LD settings. Parameters and realized component checks are returned in `settings` and `checks`.

Three separately generated GWAS samples supply exposure estimation, screening, and outcome estimation. `select_mr_data()` uses **only the independent screening** Z-statistic. `lambda=0` uses all candidates; positive lambda selects `abs(Z_screen)>lambda`. Lambda is an absolute Z threshold, not the empirical analysis's screening-level q. The genotype generator does not perform same-dataset randomized selection or Rao-Blackwell correction.

For the paper's 10,000-SNP design, specify:

```r
sim <- simulate_mr_data(
  p_total = 10000, p_null = 5000, block_size = 50,
  n_x = 20000, n_select = 20000, n_y = 20000,
  rho = 0.5, n_outlying = 50, theta = 0.3, seed = 1
)
```

Use null counts 5,000, 2,500 or 0; use `rho=0` or `rho=0.5`. This full-size generation takes substantially longer than the small example. `simulation/paper_settings.csv` records these settings.

When nulls or LD make inlier heterogeneity non-common, use the K=0 APS fit on the **true selected inliers** as a reference. The simulation runner reports this oracle reference along with recovery and inference metrics.

## Run a small simulation

```sh
Rscript simulation/run_simulation.R --replicates=3 --p=200 --null=100 --n=3000 \
  --block-size=20 --outliers=5 --kmax=10 --lambdas=0,1,2 --theta=0.3 \
  --out=simulation/output
```

Set `--theta=0` for a causal-null run. The runner saves all results, failed-fit counts, convergence flags, estimated model sizes, selected-set recovery, heterogeneity references, coverage and rejection rates with explicit denominators. A few repetitions are a functionality demonstration, not a calibration study. `--first` allows disjoint replicate chunks; no Slurm account or site-specific paths are embedded.

The runner and settings are also included in installed packages under `system.file("simulation", package="MRcMLinf")`. Run that copy with `Rscript`; its default output directory is `MRcMLinf-simulation-output` in the current working directory. Specify `--out` to choose another location.
