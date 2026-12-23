args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2L,!file.exists(args[2]))
library(longanon)
p<-readRDS(args[1]);dir.create(args[2],recursive=TRUE)
box_answer<-function(r,q) {
 # This readout deliberately ignores the enriched duration constraints.
 if(inherits(r,'la_interval_release'))return(do.call(interval_overlap,c(list(x=r),q)))
 stopifnot(audit_interval_envelopes(r)$passed)
 union<-getFromNamespace('la_span_union','longanon');intersect<-getFromNamespace('la_span_intersect','longanon')
 values<-vapply(r$subjects$id,function(id) {
  lower<-upper<-matrix(q$window,ncol=2)
  for(label in q$labels) {
   z<-r$intervals[r$intervals$id==id&r$intervals$label==label,]
   lower<-intersect(lower,union(cbind(z$start_upper,z$end_lower)))
   upper<-intersect(upper,union(cbind(z$start_lower,z$end_upper)))
  }
  size<-function(z)sum(z[,2]-z[,1]);c(lower=size(lower),upper=size(upper))
 },numeric(2))
 list(fractions=data.frame(lower=mean(values[1,]>=q$min_duration),upper=mean(values[2,]>=q$min_duration)))
}
out<-do.call(rbind,lapply(names(p$queries),function(name) {
 q<-p$queries[[name]]
 z<-if(p$mode=='enriched')do.call(interval_envelope_overlap,c(list(x=p$release),q)) else box_answer(p$release,q)
 data.frame(query=name,lower=z$fractions$lower,upper=z$fractions$upper)
}))
write.csv(out,file.path(args[2],'answers.csv'),row.names=FALSE)
cat('Only serialized public release and query definitions entered this process.\n')
