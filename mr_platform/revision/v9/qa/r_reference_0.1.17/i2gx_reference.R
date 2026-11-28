# Independent base-R calculation, Bowden 2016 / TwoSampleMR Isq definition.
# https://doi.org/10.1093/ije/dyw220
# https://mrcieu.github.io/TwoSampleMR/reference/Isq.html
rows <- list()
for (scenario in c("heterogeneous-SE", "equal-SE")) {
 sx <- if (scenario == "heterogeneous-SE") c(.001,.02,.02) else rep(.02,3)
 for (coding in list(c(1,1,1),c(-1,1,-1))) {
  for (ordering in list(c(1,2,3),c(3,1,2))) {
   bx <- (c(.1,.11,.12)*coding)[ordering]; s <- sx[ordering]
   w <- 1/s^2; mu <- sum(w*abs(bx))/sum(w)
   Q <- sum(w*(abs(bx)-mu)^2)
   rows[[length(rows)+1]] <- data.frame(scenario=scenario,coding=paste(coding,collapse=","),ordering=paste(ordering,collapse=","),center=mu,Q_GX=Q,I2_GX_percent=max(0,(Q-2)/Q)*100)
  }
 }
}
write.csv(do.call(rbind,rows),commandArgs(trailingOnly=TRUE)[1],row.names=FALSE)
