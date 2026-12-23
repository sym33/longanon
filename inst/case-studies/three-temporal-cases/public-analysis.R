# Portable public-only worker: one artifact pathname and one new output dir.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,!file.exists(args[2]))
library(longanon)
artifact<-readRDS(args[1]);dir.create(args[2],recursive=TRUE)
if(artifact$kind=='events') {
 answer<-temporal_patterns(artifact$release,artifact$queries)
 out<-answer$fractions[c('query','lower','upper')]
} else if(artifact$kind=='intervals') {
 out<-do.call(rbind,lapply(names(artifact$queries),function(name) {
  z<-do.call(interval_overlap,c(list(x=artifact$release),artifact$queries[[name]]))
  data.frame(query=name,lower=z$fractions$lower,upper=z$fractions$upper)
 }))
} else if(artifact$kind=='feature_means') {
 value<-colMeans(artifact$values)
 out<-data.frame(query=names(value),lower=value,upper=value)
} else if(artifact$kind=='dp_counts') {
 out<-data.frame(query=artifact$queries,lower=pmax(0,pmin(1,artifact$value-artifact$radius)),
   upper=pmax(0,pmin(1,artifact$value+artifact$radius)))
} else stop('Unknown public artifact family.')
saveRDS(out,file.path(args[2],'answers.rds'))
write.csv(out,file.path(args[2],'answers.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(args[2],'session-info.txt'))
cat('Computed public answers without any original or private audit input.\n')
