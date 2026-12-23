library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
s<-data.frame(id=letters[1:8],sensitive=rep(c('a','b'),4))
d<-do.call(rbind,lapply(s$id,function(id)data.frame(id=id,
 label=c('A','A','B','C'),start=c(0,1,1,2),end=c(3,4,4,5))))
x<-interval_cohort(d,s)
b<-anonymize_intervals(x,k=4,confidence=.8,time_width=.25,return_audit=TRUE)
r<-b$release;a<-audit_intervals(r)
stopifnot(a$passed,a$minimum_support>=4,a$maximum_sensitive_proportion<=.8)
z<-interval_overlap(r,c('A','B','C'),c(0,6),min_duration=.5,return_units=TRUE)
# Source union of the two A intervals is [0,4], not length six.
stopifnot(all(z$units$duration_lower<=2),all(z$units$duration_upper>=2),
 z$fractions$lower==1)
err(interval_overlap(b,c('A','B'),c(0,6)))
err(interval_cohort(transform(d,end=start),s))
bad<-r;bad$intervals$end_upper[1]<-bad$intervals$start_lower[1]
err(audit_intervals(bad))
bad<-r;bad$subjects$source_id<-s$id;err(audit_intervals(bad))
tiny<-interval_cohort(d[d$id%in%letters[1:3],],s[1:3,])
err(anonymize_intervals(tiny,k=4))

# Empty complete units form their own supported count stratum.
empty_s<-rbind(s,data.frame(id=letters[9:12],sensitive=rep(c('a','b'),2)))
empty<-anonymize_intervals(interval_cohort(d,empty_s),k=4,confidence=.8,time_width=.25)
u<-interval_overlap(empty,c('A','B','C'),c(0,6),min_duration=.5,return_units=TRUE)
stopifnot(u$fractions$roster_units==12,sum(u$units$duration_upper==0)==4)

# Independent literal-source containment, including paired slot ownership.
src<-b$audit$source;map<-b$audit$interval_map
for(i in seq_len(nrow(map))) {
 source<-src$intervals[map$source_row[i],]
 target<-r$intervals[r$intervals$id==map$id[i]&r$intervals$label==map$label[i]&r$intervals$slot==map$slot[i],]
 owner<-b$audit$subject_map$released_id[match(source$id,b$audit$subject_map$original_id)]
 stopifnot(nrow(target)==1,owner==target$id,source$label==target$label,
   source$start>=target$start_lower,source$start<target$start_upper,
   source$end>=target$end_lower,source$end<target$end_upper)
}
# Enumerate endpoint corner realisations for three source intervals. Midpoint
# time-grid integration is an independent exact length oracle for integer ends.
dd<-do.call(rbind,lapply(s$id,function(id)data.frame(id=id,label=c('A','B','C'),
 start=c(0,1,2),end=c(3,4,5))))
rr<-anonymize_intervals(interval_cohort(dd,s),k=8,confidence=.8,time_width=1)
ans<-interval_overlap(rr,c('A','B','C'),c(0,6),min_duration=1,return_units=TRUE)
e<-rr$intervals[rr$intervals$id==rr$subjects$id[1],]
choices<-lapply(seq_len(6),function(j) {
 i<-ceiling(j/2)
 if(j%%2)c(e$start_lower[i],e$start_upper[i]-.25) else c(e$end_lower[i],e$end_upper[i]-.25)
})
real<-expand.grid(choices)
for(i in seq_len(nrow(real))) {
 t<-as.numeric(real[i,]);starts<-t[c(1,3,5)];ends<-t[c(2,4,6)]
 if(any(starts>=ends))next
 points<-sort(unique(c(0,6,starts,ends)));mid<-head(points,-1)+diff(points)/2
 occupied<-vapply(mid,function(tt)all(starts<=tt&tt<ends),logical(1))
 truth<-sum(diff(points)*occupied)
 stopifnot(ans$units$duration_lower[1]<=truth,ans$units$duration_upper[1]>=truth)
}
cat('Paired interval profiles: independent source/union/corner-realisation checks and empty-roster/invalid-payload controls passed.\n')
