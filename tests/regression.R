library(MRcMLinf)
close <- function(a,b,tolerance=1e-8)stopifnot(isTRUE(all.equal(a,b,tolerance=tolerance,check.attributes=FALSE)))
expect_error <- function(expr)stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),'error'))
reference <- readRDS(file.path('fixtures','estimator_reference.rds'))
args <- c(reference$input,list(K_vec=reference$K_vec,n=reference$n,
 random_start=reference$random_start,random_seed=reference$random_seed,
 keep_fits=TRUE,warn_convergence=FALSE))
for(penalty in c('loglogn_logp','2logp','bic')) {
 fit<-do.call(mr_cMLinf,c(args,list(penalty=penalty,eta=if(penalty=='2logp').1 else 0)))
 old<-reference$expected[[penalty]]
 for(name in c('BIC_theta','BIC_se','BIC_tau2','BIC_K','BIC_vec','MA_BIC_theta','MA_BIC_se'))close(fit[[name]],old[[name]])
 stopifnot(identical(fit$BIC_invalid,old$BIC_invalid),identical(fit$invalid_by_K,old$invalid_by_K))
 close(fit$per_K,old$per_K)
 coefficient<-switch(penalty,loglogn_logp=log(log(reference$n))*log(length(reference$input$b_exp)),
  '2logp'=2*1.1*log(length(reference$input$b_exp)),bic=log(reference$n))
 close(fit$penalty_per_snp,coefficient)
 close(fit$BIC_vec,fit$per_K$loss+fit$K_vec*coefficient)
 reselected<-mr_cMLinf_reselect(fit,'loglogn_logp',warn_convergence=FALSE)
 close(reselected$BIC_vec,reference$expected$loglogn_logp$BIC_vec)
}
cat('PASS original per-K estimates, losses, partitions, penalties, reselection and model averaging\n')
for(ss in c(FALSE,TRUE)) {
 ld<-reference$ld
 fit<-do.call(mr_cMLinf,c(args,list(blocks=ld$blocks,R_list=ld$R_list,n_X=10000,n_Y=10000,use_ss=ss)))
 old<-reference$expected[[paste0('ld_',ss)]]
 close(fit$BIC_se,old$BIC_se,tolerance=1e-12)
 close(fit$BIC_se_tau,old$BIC_se_tau,tolerance=1e-12)
 diagonal<-do.call(mr_cMLinf,args)
 se<-do.call(mr_cMLinf_se,c(list(object=diagonal),reference$input,
  list(ld=ld,n_X=10000,n_Y=10000,use_ss=ss)))
 close(se$se,fit$BIC_se,tolerance=1e-12)
}
cat('PASS LD block indexing optimization and same-GWAS covariance match original formulas\n')
reference_sim<-readRDS(file.path('fixtures','simulation_reference.rds'))
for(rho in c(0,.5)) {
 sim<-simulate_mr_data(p_total=100,p_null=50,block_size=50,rho=rho,
  n_x=300,n_select=300,n_y=300,n_outlying=5,seed=2)
 old<-reference_sim[[as.character(rho)]]
 close(sim$truth$gamma_joint,old$gamma,tolerance=1e-12)
 close(sim$truth$alpha_bal_joint,old$bal,tolerance=1e-12)
 close(sim$truth$alpha_dir_joint,old$dir,tolerance=1e-12)
 for(scenario in c('baseline','balanced','mixed')) {
  j<-c(baseline=1,balanced=2,mixed=4)[[scenario]];d<-sim$data[[scenario]]
  close(d$b_exp,as.numeric(old$x$beta_hat[,1]),tolerance=1e-12)
  close(d$se_exp,as.numeric(old$x$se_hat[,1]),tolerance=1e-12)
  close(d$b_select,as.numeric(old$screen$beta_hat[,1]),tolerance=1e-12)
  close(d$se_select,as.numeric(old$screen$se_hat[,1]),tolerance=1e-12)
  close(d$b_out,as.numeric(old$y$beta_hat[,j]),tolerance=1e-12)
  close(d$se_out,as.numeric(old$y$se_hat[,j]),tolerance=1e-12)
 }
 close(sim$checks$exposure_h2,rep(.2375,3),tolerance=1e-12)
 close(sim$checks$diffuse_genetic_variance,c(0,.0296875,.0296875),tolerance=1e-12)
 close(sim$checks$outlying_genetic_variance,c(0,0,.2),tolerance=1e-12)
 stopifnot(max(abs(sim$truth$outlying_marginal[-old$invalid]))<1e-12)
 selected<-select_mr_data(sim,'mixed',lambda=1)
 stopifnot(identical(selected$indices,which(abs(sim$data$mixed$b_select/sim$data$mixed$se_select)>1)))
 stopifnot(!identical(sim$data$mixed$b_exp,sim$data$mixed$b_select))
}
cat('PASS exact original genotype/GWAS generator, null blocks, component normalization and screening\n')
set.seed(123);state<-.Random.seed
one<-simulate_mr_data(p_total=40,p_null=20,block_size=10,n_outlying=2,n_x=100,n_select=100,n_y=100,seed=3)
stopifnot(identical(.Random.seed,state))
two<-simulate_mr_data(p_total=40,p_null=20,block_size=10,n_outlying=2,n_x=100,n_select=100,n_y=100,seed=3)
stopifnot(identical(one,two),nrow(select_mr_data(one,'mixed',0)$data)==40)
ix<-c(21,2,22,1)
ld<-subset_mr_ld(reference$ld,ix)
stopifnot(identical(ld$blocks,reference$ld$blocks[ix]))
for(b in unique(ld$blocks)) {
 original<-which(reference$ld$blocks==b)
 positions<-match(ix[ld$blocks==b],original)
 close(ld$R_list[[as.character(b)]],reference$ld$R_list[[as.character(b)]][positions,positions,drop=FALSE])
}
cat('PASS seed reproducibility, RNG restoration, full-set selection and LD reordering\n')
d<-reference$input
expect_error(mr_cMLinf(d$b_exp,d$b_out,d$se_exp,d$se_out,n=2,K_vec=0))
expect_error(mr_cMLinf(d$b_exp,d$b_out,d$se_exp,d$se_out,n=10000,K_vec=39))
expect_error(mr_cMLinf(d$b_exp,d$b_out,d$se_exp,d$se_out,n=10000,blocks=reference$ld$blocks))
expect_error(mr_cMLinf(d$b_exp,d$b_out,d$se_exp,d$se_out,n=9999,n_X=10000,n_Y=10000))
expect_error(simulate_mr_data(p_total=40,p_null=15,block_size=10,rho=.5))
expect_error(select_mr_data(one,'mixed',1e6))
expect_error(select_mr_data(one,c('baseline','mixed'),0))
expect_error(subset_mr_ld(one$ld,c(1,1)))
expect_error(mr_cMLinf_summary(reference$expected$bic,level=1))
limited<-do.call(mr_cMLinf,c(d,list(K_vec=1,n=10000,maxit=1,warn_convergence=FALSE)))
stopifnot(!limited$BIC_converged,!limited$BIC_inference_ok)
zero<-mr_cMLinf(seq(-.3,.3,length.out=8),rep(0,8),rep(.01,8),rep(.01,8),
 K_vec=3,n=10000,warn_convergence=FALSE)
stopifnot(length(zero$BIC_invalid)==3,length(zero$BIC_valid)==5)
cat('PASS input failures, explicit zero-residual partitions and convergence flags\n')

# The distributed example must recover all outlying SNPs in the full pool.
toy <- read.csv(system.file('extdata','toy_summary.csv',package='MRcMLinf'))
truth <- read.csv(system.file('extdata','toy_truth.csv',package='MRcMLinf'))
fit <- mr_cMLinf(toy$b_exp,toy$b_out,toy$se_exp,toy$se_out,n=3000,
  K_vec=0:10,random_start=2,random_seed=2026,keep_fits=TRUE)
stopifnot(nrow(toy)==99L,nrow(truth)==200L,sum(truth$true_outlying)==5L,
  fit$BIC_K==5L,fit$BIC_converged,fit$BIC_inference_ok,
  setequal(toy$SNP,truth$SNP[truth$passes_screening]),
  all(truth$passes_screening[truth$true_outlying]),
  setequal(toy$SNP[fit$BIC_invalid],truth$SNP[truth$true_outlying]),
  setequal(toy$SNP[fit$BIC_invalid],truth$SNP[truth$identified_as_outlying]))
cat('PASS distributed example recovers all five true outlying SNPs without false positives\n')
