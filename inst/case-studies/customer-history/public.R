args<-commandArgs(TRUE)
if(length(args)!=3L)stop('Use PUBLIC_RDS QUERIES_RDS NEW_OUTPUT_DIRECTORY.')
library(longanon)
if(file.exists(args[3]))stop('Output must be new.')
dir.create(args[3],recursive=TRUE)
r<-readRDS(args[1]);q<-readRDS(args[2])
if(inherits(r,'la_temporal_release')) {
 req<-data.frame(query=names(q),role=c(rep('primary',4),rep('reuse',4)),
   max_width=.05,decision_threshold=.20)
 assessment<-assess_temporal_release(r,q,req,max_states=20000000L,return_units=TRUE)
 saveRDS(assessment,file.path(args[3],'assessment.rds'))
 saveRDS(assessment$analysis,file.path(args[3],'analysis.rds'))
 write.csv(assessment$answers,file.path(args[3],'answers.csv'),row.names=FALSE)
} else if(identical(r$kind,'dp_customer_counts')) {
 stopifnot(r$contract$relation_checked,all(r$contract$queries$relation_checked),
   r$contract$checked_epsilon<=1,length(r$queries)==length(r$value))
 result<-data.frame(query=r$queries,roster_units=r$public_n,
  lower=pmax(0,r$value-r$radius),upper=pmin(1,r$value+r$radius),
  estimate=r$value,mechanism_radius=r$radius)
 saveRDS(result,file.path(args[3],'analysis.rds'));write.csv(result,file.path(args[3],'answers.csv'),row.names=FALSE)
} else stop('Unsupported product; private bundles rejected.')
