# MRcMLinf 0.1.1

- Use “outlying SNPs” throughout documentation and the simulation interface:
  `n_outlying`, `outlying_variance`, and `outlying_*` result fields.
  The simulation runner uses `--outliers`.
- Replace the small example with a reproducible five-outlying-SNP example
  that recovers all five from the original pool, without false positives.
- Print screening and recovery indicators for every true outlying SNP and
  assert exact recovery in the example. Numerical fitting is unchanged.
