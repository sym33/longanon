# Clean analyst: candidate path, public query path, NEW output path.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L,!file.exists(args[3]))
library(longanon);r<-readRDS(args[1]);queries<-readRDS(args[2]);dir.create(args[3],recursive=TRUE)
if(inherits(r,c('la_interval_release','la_interval_envelope_release','la_interval_synopsis'))) {
 result<-evaluate_interval_product(r,queries,return_units=TRUE)
} else if(is.list(r)&&identical(r$kind,'feature_means')) {
 values<-colMeans(r$values)
 result<-list(answers=data.frame(query=names(values),type='known_predicate',product='feature_signature',
  roster_units=nrow(r$values),eligible_units=nrow(r$values),lower=values,upper=values,
  mean_lower=NA_real_,mean_upper=NA_real_,width=0,status='exact_known_predicate_mean'),units=NULL)
} else if(is.list(r)&&identical(r$kind,'dp_counts')) {
 lo<-pmax(0,pmin(1,r$value-r$radius));hi<-pmax(0,pmin(1,r$value+r$radius))
 result<-list(answers=data.frame(query=r$queries,type='known_predicate',product='DP_result',
  roster_units=r$public_n,eligible_units=r$public_n,lower=lo,upper=hi,mean_lower=NA_real_,mean_upper=NA_real_,
  width=hi-lo,status='joint_95pct_mechanism_error_confidence'),units=NULL)
} else stop('Unsupported public product.')
saveRDS(result,file.path(args[3],'answers.rds'))
write.csv(result$answers,file.path(args[3],'answers.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(args[3],'session-info.txt'))
cat('Public-only analysis: no source, source map, latent draw or private statistic file loaded.\n')
