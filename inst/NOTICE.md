# Code provenance and acknowledgments

MRcMLinf implements the updated MR-cML-inf procedure accompanying the
manuscript by Yang Liu and Wei Pan, *Assessing Causal Effects Using Many
Genetic Instruments: A Robust Random-Effects Constrained Maximum Likelihood
Approach to Mendelian Randomization*.

The fitting implementation is adapted from the study's validated
`cML_inf_Cov_updated` code. Its retained-set adjusted profile-score fitting
and variance calculations include adaptations of **mr.raps**, by Qingyuan
Zhao and Jingshu Wang, distributed under GPL-3:
<https://github.com/qingyuanzhao/mr.raps>.

The constrained-model structure also builds on **MRcML**, by Haoran Xue,
Xiaotong Shen and Wei Pan, distributed under the MIT license:
<https://github.com/xue-hr/MRcML>.
The original MRcML copyright notice is retained in
`inst/licenses/MRcML-MIT-NOTICE.txt`.

This combined distribution is GPL-3. A full copy appears in `LICENSE` and
`inst/licenses/GPL-3`. Upstream notices remain applicable to their respective
components. These acknowledgments do not imply upstream review or endorsement.

The genotype/GWAS helpers were extracted from the study's trajectory
simulation generator. The portable interface implements the same blockwise
Markov-copy genotypes, effect normalization and marginal-summary construction.
`inst/SOURCE_PROVENANCE.tsv` identifies the original project-relative sources
and their checksums. No original GWAS data or reference-panel genotypes are
distributed.

The only numerical implementation change made for packaging is caching LD
block indices before covariance summation, retaining the original summation
order and formulas. Additional public input checks reject incomplete LD
arguments rather than silently falling back to diagonal inference.
