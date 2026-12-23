# Population slope coverage study. Synthetic inputs; no patient data.
library(longanon)
args <- commandArgs(trailingOnly=TRUE)
output <- if(length(args)) args[1] else tempdir()
dir.create(output,recursive=TRUE,showWarnings=FALSE)
writeLines("running",file.path(output,"inference-status.txt"))
set.seed(92703)
generator <- function(i) {
  n <- 30; grid <- 0:7
  slopes <- rnorm(n,mean=.2,sd=.15)
  intercepts <- rnorm(n,sd=.4)
  m <- outer(intercepts,rep(1,length(grid)))+outer(slopes,grid)+
       matrix(rnorm(n*length(grid),sd=.12),nrow=n)
  la_data(data.frame(id=rep(1:n,each=length(grid)),time=rep(grid,n),
                     value=as.vector(t(m))))
}
study <- study_methods(generator,
  list(k3=function(x) anonymize_curves(x,3),
       all_patients_one_group=function(x) anonymize_curves(x,30)),
  list(slope=subject_slope_estimate),truth=c(slope=.2),repetitions=200,releases=2)
write.csv(study$summary,file.path(output,"inference-summary.csv"),row.names=FALSE)
write.csv(study$estimates,file.path(output,"inference-estimates.csv"),row.names=FALSE)
write.csv(study$runs,file.path(output,"inference-runs.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output,"inference-sessionInfo.txt"))
writeLines("completed",file.path(output,"inference-status.txt"))
print(study$summary)
