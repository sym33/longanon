library(longanon)
expect_error<-function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
# All terminal remainders must preserve the cohort, mean curve and checked k.
for(n in 2:13) for(k in 2:min(4,n)) {
  x<-la_data(data.frame(id=rep(seq_len(n),each=4),time=rep(c(0,.2,.7,1),n),
    value=rep(seq_len(n),each=4)+rep(c(0,1,2,4),n)),"irregular")
  for(fn in list(function(z) anonymize_trajectories(z,k,"euclidean"),
    function(z) anonymize_trajectories(z,k,"sts"),function(z) anonymize_vmdav(z,k))) {
    r<-fn(x)
    stopifnot(audit_signatures(r)$subjects==n,audit_signatures(r)$minimum_multiplicity>=k,
      max(abs(tapply(r$data$value,r$data$time,mean)-tapply(x$data$value,x$data$time,mean)))<1e-10)
  }
}
bad<-x;bad$data$time[1]<- -.1
expect_error(anonymize_trajectories(bad,2,"sts"))
# Strict Mondrian has a known two-cell solution; random keys cannot alter ranges.
v<-matrix(c(0,1,10,11,0,1,10,11),nrow=4)
r<-mondrian_patients(v,2)
stopifnot(identical(sort(r$lower[,1]),c(0,0,10,10)),
  identical(sort(r$upper[,1]),c(1,1,11,11)))
expect_error(mondrian_patients(matrix(c(1,Inf),ncol=1),2))
# Shifting preserves every within-person gap; truncation retains a full roster
# even when every event is removed. Source identifiers/offsets must be absent.
x<-la_data(data.frame(id=rep(c("alice","bob"),each=3),time=rep(c(0,5,10),2),value=1:6))
r<-shift_timelines(x,2)
stopifnot(all(vapply(split(r$data,r$data$id),function(d) max(abs(diff(d$time)-5))<1e-12,logical(1))),
  !any(r$subjects$id %in% c("alice","bob")),!"offsets" %in% names(r))
edges<-la_data(data.frame(id=c("alice","bob"),time=c(0,10),value=c("A","B")),"events")
r<-shift_timelines(edges,2,window=c(0,10))
stopifnot(nrow(r$subjects)==2,nrow(r$data)==0)

# Independent combinatorial TLKC oracle, with repeated tokens and empty people.
d<-data.frame(id=rep(paste0("p",1:6),each=3),time=rep(1:3,6),
  value=c("A","A","X",rep(c("A","B","B"),5)))
subjects<-data.frame(id=paste0("p",1:8),sensitive=rep(c("s1","s2"),4))
cohort<-event_cohort(d,subjects)
r<-anonymize_tlkc(cohort,k=2,L=3,confidence=.8,theta=.2)
patterns<-list()
for(id in r$subjects$id) {
  s<-r$events$event[r$events$id==id]
  if(!length(s)) next
  for(len in seq_len(min(3,length(s)))) for(index in combn(seq_along(s),len,simplify=FALSE)) {
    key<-paste(s[index],collapse="|");patterns[[key]]<-unique(c(patterns[[key]],id))
  }
}
for(ids in patterns) {
  sa<-r$subjects$sensitive[match(ids,r$subjects$id)]
  stopifnot(length(ids)>=2,max(table(sa))/length(ids)<=.8)
}
stopifnot(nrow(r$subjects)==8,r$verification$passed,r$verification$complete,
  !any(r$subjects$id %in% subjects$id))
expect_error(anonymize_tlkc(cohort,k=2,max_patterns=1))
empty<-event_cohort(d[FALSE,],subjects)
stopifnot(nrow(anonymize_tlkc(empty,2)$subjects)==8)

# Study RNG restoration, common outer cohorts under method reordering and
# explicit missing intervals; zero rejection still has a nonzero Wilson bound.
generate<-function(i) data.frame(y=rnorm(10))
analyse<-function(d) c(estimate=mean(d$y),se=sd(d$y)/sqrt(10),lower=-100,upper=100,p_value=1)
methods<-list(identity=function(d) d,point_only=function(d)
  c(estimate=mean(d$y),se=NA,lower=NA,upper=NA,p_value=NA))
set.seed(71);before<-.Random.seed
a<-compare_statistical_analyses(generate,methods,analyse,0,repetitions=4,seed=1)
b<-compare_statistical_analyses(generate,rev(methods),analyse,0,repetitions=4,seed=1)
stopifnot(identical(before,.Random.seed),
  identical(a$estimates[a$estimates$method=="original","estimate"],b$estimates[b$estimates$method=="original","estimate"]),
  a$summary$intervals[a$summary$method=="point_only"]==0,
  a$summary$rejection_upper[a$summary$method=="identity"]>0)
original<-a$estimates[a$estimates$method=="original",]
identical_rows<-a$estimates[a$estimates$method=="identity",]
stopifnot(identical(original$estimate,identical_rows$estimate))
cat("Portfolio core: remainder contracts, exact interval fixture, temporal invariants, independent subsequence oracle, study uncertainty/RNG checks passed.\n")
