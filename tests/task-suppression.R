library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
paths<-list(c('A','B','C'),c('A','B'),c('A','B'),c('A','C'),c('A','C'),c('A','D'),c('A','D'),c('A','B','C','D'))
d<-do.call(rbind,lapply(seq_along(paths),function(i) data.frame(id=paste0('p',i),time=10*i+cumsum(c(0,rep(i,length(paths[[i]])-1))),value=paths[[i]])))
s<-data.frame(id=rev(paste0('p',1:8)),sensitive=rep(c('s0','s1'),4))
x<-event_cohort(d,s,1)
# Canonical event sorting must carry its exact raw source clocks with it.
r<-anonymize_tlkc(x,3,L=1,confidence=1,theta=1,knowledge='relative')
stopifnot(nrow(r$events)==8,all(r$events$event=='A'),all(r$events$time_lower==0))
if(requireNamespace('highs',quietly=TRUE)) {
 weights<-c(A=1,B=1,C=.2,D=1)
 z<-anonymize_tlkc_optimal(x,3,L=2,confidence=1,preserve='B',weights=weights,return_audit=TRUE)
 stopifnot(z$audit$optimal,abs(z$audit$objective-3.8)<1e-10,z$release$verification$passed,
  sum(z$release$events$event=='B')==sum(d$value=='B'),!('objective'%in%names(z$release$parameters)))
 b<-anonymize_tlkc_optimal(x,3,L=2,confidence=1,preserve='C',weights=weights,return_audit=TRUE)
 stopifnot(abs(b$audit$objective-7)<1e-10,sum(b$release$events$event=='C')==4)
 attr<-anonymize_tlkc_optimal(x,3,L=2,confidence=.51,preserve='B',weights=weights)
 stopifnot(attr$verification$passed)
 err(anonymize_tlkc_optimal(x,3,L=2,confidence=.49,preserve='B',weights=weights))
 # Independent brute-force oracle over all 16 activity-removal subsets.
 # Only singleton/pair case support is used; no optimizer clauses are reused.
 labels<-LETTERS[1:4];best<-Inf
 for(mask in 0:15) {
  removed<-labels[as.logical(intToBits(mask)[1:4])]
  if('B'%in%removed) next
  remaining<-lapply(paths,function(a) a[!a%in%removed]);valid<-TRUE
  for(a in labels) {
   support<-sum(vapply(remaining,function(p) a%in%p,logical(1)))
   if(support>0&&support<3) valid<-FALSE
   for(b in labels) {
    support<-sum(vapply(remaining,function(p) any(vapply(seq_along(p),function(i) p[i]==a&&any(p[seq_along(p)>i]==b),logical(1))),logical(1)))
    if(support>0&&support<3) valid<-FALSE
   }
  }
  cost<-sum(weights[d$value[d$value%in%removed]])
  if(valid) best<-min(best,cost)
 }
 stopifnot(abs(z$audit$objective-best)<1e-10)
 # Feasible timing protection and an infeasible task constraint are distinguished.
 q<-anonymize_tlkc_optimal(x,3,L=1,confidence=1,preserve='A',knowledge='relative',return_audit=TRUE)
 stopifnot(all(q$release$events$event=='A'),all(q$release$events$time_lower==0),q$audit$optimal)
 err(anonymize_tlkc_optimal(x,3,L=1,confidence=1,preserve='C',knowledge='relative'))
}
zero<-event_cohort(d[FALSE,],s,1)
z<-anonymize_tlkc_optimal(zero,3,L=2,confidence=1)
stopifnot(nrow(z$subjects)==8,nrow(z$events)==0,z$verification$passed)
cat('Clock permutation regression, actual exact solver, independent exhaustive optimum, task retention and infeasibility controls passed.\n')
