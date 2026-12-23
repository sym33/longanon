# Local resource observations, not a claim of a universal complexity benchmark.
library(longanon)
args <- commandArgs(trailingOnly=TRUE)
output <- if(length(args)) args[1] else tempdir()
dir.create(output,recursive=TRUE,showWarnings=FALSE)
writeLines("running",file.path(output,"scaling-status.txt"))
set.seed(8812)
rows <- list()
for(n in c(50,200,500)) for(tt in c(24,96)) for(rep in 1:3) {
  d <- data.frame(id=rep(1:n,each=tt),time=rep(seq_len(tt),n),value=rnorm(n*tt))
  x <- la_data(d,"regular")
  methods <- list(microaggregation=function(x) anonymize_curves(x,5),
                  projected_mean=function(x) dp_mean_curve(x,.8,1e-6,20,min(6,tt),n,seq_len(tt)))
  for(nm in names(methods)) {
    gc()
    start <- proc.time()[["elapsed"]]
    r <- methods[[nm]](x)
    rows[[length(rows)+1L]] <- data.frame(n,tt,repetition=rep,method=nm,
      elapsed=proc.time()[["elapsed"]]-start,
      input_bytes=as.numeric(object.size(x)),output_bytes=as.numeric(object.size(r)))
  }
}
write.csv(do.call(rbind,rows),file.path(output,"scaling.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output,"scaling-sessionInfo.txt"))
writeLines("completed",file.path(output,"scaling-status.txt"))
cat("Wrote scaling observations to",output,"\n")
