args<-commandArgs(trailingOnly=TRUE)
source(file.path(args[1],'harmonise.R'))
d<-read.csv(file.path(args[1],'cases.csv'))
r<-with(d,harmonise_22(rsid,A1,A2,B1,B2,betaA,betaB,fA,fB,0.08,2))
r$kept<-!r$remove & !r$ambiguous
write.csv(r,file.path(args[1],'R_cases.csv'),row.names=FALSE)
