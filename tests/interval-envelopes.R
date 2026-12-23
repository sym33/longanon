library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
s<-data.frame(id=paste0('s',1:12),sensitive=rep(c('a','b'),6))
d<-do.call(rbind,lapply(seq_len(12),function(i)do.call(rbind,lapply(1:2,function(w) {
 shift<-(w-1)*8+if(i%%2)0 else 4
 data.frame(id=s$id[i],label=c('A','B','C'),start=shift+c(0,.1,.2),end=shift+c(2,2.1,2.2))
}))))
x<-interval_cohort(d,s)
b<-anonymize_interval_envelopes(x,k=4,method='farthest',return_audit=TRUE)
stopifnot(audit_interval_envelopes(b$release)$passed,nrow(b$release$intervals)==nrow(d))
z<-interval_envelope_overlap(b$release,c('A','B','C'),c(0,16),3,TRUE)
stopifnot(z$fractions$lower==1,z$fractions$upper==1,
 all(z$units$duration_lower<=3.6),all(z$units$duration_upper>=3.6))
err(interval_envelope_overlap(b,c('A','B'),c(0,16),1))
bad<-b$release;bad$envelopes$upper[1]<- -1;err(audit_interval_envelopes(bad))
bad<-b$release;bad$envelopes<-bad$envelopes[-1,];err(audit_interval_envelopes(bad))
bad<-x;bad$intervals$start[bad$intervals$slot==2]<-1
err(anonymize_interval_envelopes(bad,k=4,method='farthest'))
err(anonymize_interval_envelopes(x,k=4,method='farthest',max_cells=1))
# Independently integrate literal source overlaps over many NEW windows and
# check each corresponding public alias; producer and public decoder differ.
for(window in list(c(0,3),c(1,10),c(4,13),c(0,16),c(8,15))) {
 out<-interval_envelope_overlap(b$release,c('A','B','C'),window,1,TRUE)
 for(id in s$id) {
  e<-d[d$id==id,];points<-sort(unique(c(window,e$start,e$end)))
  points<-points[points>=window[1]&points<=window[2]]
  mid<-head(points,-1)+diff(points)/2
  hit<-vapply(mid,function(t)all(vapply(c('A','B','C'),function(a)
    any(e$label==a&e$start<=t&t<e$end),logical(1))),logical(1))
  value<-sum(diff(points)*hit)
  alias<-b$audit$subject_map$released_id[match(id,b$audit$subject_map$original_id)]
  row<-out$units[out$units$id==alias,]
  stopifnot(row$duration_lower<=value+1e-12,row$duration_upper>=value-1e-12)
 }
}
cat('Joint recurrent overlap: full enriched signature, actual repeated duration, independent window integration and invalid contract checks passed.\n')
