args <- commandArgs(trailingOnly=TRUE)
suppressMessages(library(MendelianRandomization))
stopifnot(as.character(packageVersion('MendelianRandomization'))=='0.10.0')
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
rows <- list()
for (path in list.files(args[1],pattern='\\.csv$',full.names=TRUE)) {
 d <- read.csv(path); pair <- tools::file_path_sans_ext(basename(path))
 x <- mr_input(bx=d$beta_exp,bxse=d$se_exp,by=d$beta_out,byse=d$se_out)
 for (model in c('fixed','random')) {
  z <- mr_ivw(x,model=model,distribution='normal',weights='simple',robust=FALSE,penalized=FALSE)
  rows[[length(rows)+1]] <- data.frame(pair=pair,method=paste0('ivw_',model),beta=z@Estimate,se=z@StdError,pval=z@Pvalue,lower=z@CILower,upper=z@CIUpper)
 }
 z <- mr_egger(x,distribution='t-dist',robust=FALSE,penalized=FALSE)
 rows[[length(rows)+1]] <- data.frame(pair=pair,method='egger_t',beta=z@Estimate,se=z@StdError.Est,pval=z@Pvalue.Est,lower=z@CILower.Est,upper=z@CIUpper.Est)
 set.seed(20261123)
 z <- mr_median(x,weighting='weighted',iterations=10000,seed=20261123)
 rows[[length(rows)+1]] <- data.frame(pair=pair,method='weighted_median',beta=z@Estimate,se=z@StdError,pval=z@Pvalue,lower=z@CILower,upper=z@CIUpper)
}
write.csv(do.call(rbind,rows),file.path(args[2],'r_results.csv'),row.names=FALSE)
edges <- list()
for (scale in c(.001,.1,0)) {
 bx <- c(.1,.2,.3,.4); by <- .3*bx+scale*c(1,-1,-1,1)
 z <- mr_egger(mr_input(bx=bx,bxse=rep(.01,4),by=by,byse=rep(.05,4)),distribution='t-dist')
 edges[[length(edges)+1]] <- data.frame(scale=scale,beta=z@Estimate,se=z@StdError.Est,pval=z@Pvalue.Est,lower=z@CILower.Est,upper=z@CIUpper.Est)
}
write.csv(do.call(rbind,edges),file.path(args[2],'egger_edge_results.csv'),row.names=FALSE)
# Identical draws verify the definition separately from independent R/Python RNGs.
d <- read.csv(list.files(args[1],pattern='\\.csv$',full.names=TRUE)[1])
set.seed(20261123); B <- 2000
bx <- replicate(B,rnorm(nrow(d),d$beta_exp,d$se_exp))
by <- replicate(B,rnorm(nrow(d),d$beta_out,d$se_out))
w <- (d$beta_exp/d$se_out)^2
fun <- getFromNamespace('weighted.median','MendelianRandomization')
v <- vapply(seq_len(B),function(i) fun(by[,i]/bx[,i],w),numeric(1))
write.csv(t(bx),file.path(args[2],'common_bx.csv'),row.names=FALSE)
write.csv(t(by),file.path(args[2],'common_by.csv'),row.names=FALSE)
write.csv(data.frame(beta=v),file.path(args[2],'common_bootstrap.csv'),row.names=FALSE)
write.csv(data.frame(counterexample=fun(c(-1,0,1),c(1,1,1)),bootstrap_se=sd(v)),file.path(args[2],'definition_reference.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(args[2],'r_sessionInfo.txt'))
cat(sprintf('%d matched reference rows; %s\n',length(rows),packageVersion('MendelianRandomization')))
