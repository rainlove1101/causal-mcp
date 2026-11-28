args<-commandArgs(trailingOnly=TRUE)
suppressMessages(library(coloc))
stopifnot(as.character(packageVersion('coloc'))=='5.2.3')
out<-file.path(args[1],'revision/v5/qa/r_coloc_grid');dir.create(out,recursive=TRUE,showWarnings=FALSE)
rows<-list()
for(gene in c('PCSK9','IL6R')){
 d<-read.csv(file.path(args[2],paste0(gene,'_harmonised_dense.csv')))
 for(p12 in c(1e-6,5e-6,1e-5,5e-5,1e-4))for(sd1 in c(.1,.15,.2))for(sd2 in c(.15,.2,.25)){
  # Full coloc.abf exposes fixed default effect-prior SDs for these types.
  # Rescale beta and SE together so its default W is equivalent to the
  # explicitly requested original-unit W. This preserves every z score.
  c1<-.15/sd1;c2<-.2/sd2
  z<-coloc.abf(dataset1=list(beta=d$beta_exp*c1,varbeta=(d$se_exp*c1)^2,snp=d$rsid,type='quant',sdY=1),
    dataset2=list(beta=d$beta_out*c2,varbeta=(d$se_out*c2)^2,snp=d$rsid,type='cc'),p1=1e-4,p2=1e-4,p12=p12)
  rows[[length(rows)+1]]<-data.frame(gene=gene,p12=p12,sd_prior1=sd1,sd_prior2=sd2,n=length(d$rsid),t(z$summary[paste0('PP.H',0:4,'.abf')]),check.names=FALSE)
 }
}
write.csv(do.call(rbind,rows),file.path(out,'r_posteriors.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('Completed 90 installed-R coloc grid settings\n')
