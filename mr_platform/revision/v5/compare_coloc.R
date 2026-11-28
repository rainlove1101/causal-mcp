args<-commandArgs(trailingOnly=TRUE)
.libPaths(c(file.path(args[1],'revision/v5/qa/r_library'),.libPaths()))
suppressMessages(library(coloc))
stopifnot(as.character(packageVersion('coloc'))=='5.2.3')
out<-file.path(args[1],'revision/v5/qa/r_coloc');dir.create(out,recursive=TRUE,showWarnings=FALSE)
rows<-list()
for(gene in c('PCSK9','IL6R')){
 d<-read.csv(file.path(args[2],paste0(gene,'_harmonised_dense.csv')))
 for(p12 in c(1e-6,1e-5,1e-4)){
  z<-coloc.abf(dataset1=list(beta=d$beta_exp,varbeta=d$se_exp^2,snp=d$rsid,type='quant',sdY=1),
    dataset2=list(beta=d$beta_out,varbeta=d$se_out^2,snp=d$rsid,type='cc'),p1=1e-4,p2=1e-4,p12=p12)
  rows[[length(rows)+1]]<-data.frame(gene=gene,p12=p12,n=length(d$rsid),t(z$summary[paste0('PP.H',0:4,'.abf')]),check.names=FALSE)
 }
}
write.csv(do.call(rbind,rows),file.path(out,'r_posteriors.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('Completed full R coloc.abf:',as.character(packageVersion('coloc')),'\n')
