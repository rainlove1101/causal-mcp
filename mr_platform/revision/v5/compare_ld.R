args <- commandArgs(trailingOnly=TRUE)
root <- args[1]
for (gene in c('PCSK9','IL6R')) {
 d <- read.csv(gzfile(file.path(root,paste0(gene,'_standardized_dosages.csv.gz'))),row.names=1,check.names=FALSE)
 r2 <- cor(t(as.matrix(d)))^2
 write.csv(r2,file.path(root,paste0(gene,'_r_r2.csv')),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(root,'r_sessionInfo.txt'))
