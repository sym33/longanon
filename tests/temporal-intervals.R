library(longanon)
err<-function(e,pattern=NULL) {
 z<-tryCatch({force(e);NULL},error=identity);stopifnot(inherits(z,'error'))
 if(!is.null(pattern)) stopifnot(grepl(pattern,conditionMessage(z),fixed=TRUE))
}
partition<-getFromNamespace('la_temporal_partition','longanon')
tokens<-getFromNamespace('la_temporal_tokens','longanon')

# Exhaustive segmentation oracle: repeated events must not increase case support.
set.seed(531)
for(trial in 1:12) {
 s<-data.frame(id=paste0('s',1:8),sensitive=rep(c('a','b'),4))
 e<-data.frame(id=sample(s$id,24,replace=TRUE),position=1:24,event='X',
  time_lower=rep(0:3,6),time_upper=rep(1:4,6))
 best<-Inf
 for(mask in 0:7) {
  ends<-c(which(as.logical(intToBits(mask)[1:3])),4L);starts<-c(1L,head(ends,-1L)+1L)
  valid<-TRUE;loss<-0
  for(j in seq_along(ends)) {
   at<-e$time_lower>=starts[j]-1L&e$time_upper<=ends[j];ids<-unique(e$id[at]);n<-length(ids)
   if(n<3||max(table(s$sensitive[match(ids,s$id)]))/n>.75) valid<-FALSE
   loss<-loss+sum(at)*(ends[j]-starts[j]+1L)
  }
  if(valid) best<-min(best,loss)
 }
 fit<-partition(e,s,3,.75)
 stopifnot(is.null(fit)==!is.finite(best))
 if(!is.null(fit)) stopifnot(abs(sum(fit$time_upper-fit$time_lower)-best)<1e-10)
}

paths<-list(c('A','B','C'),c('A','B'),c('A','B'),c('A','C'),c('A','C'),c('A','D'),c('A','D'),c('A','B','C','D'))
d<-do.call(rbind,lapply(1:8,function(i) data.frame(id=paste0('p',i),time=100*i+seq_along(paths[[i]])-1,value=paths[[i]])))
s<-data.frame(id=rev(paste0('p',1:8)),sensitive=rep(c('a','b'),4))
x<-event_cohort(d,s,1)
if(requireNamespace('highs',quietly=TRUE)) {
 z<-anonymize_temporal_events(x,c(0,10),k=3,L=2,confidence=1,preserve='B',weights=c(A=1,B=1,C=.2,D=1),return_audit=TRUE)
 # Independent 16-subset oracle was established for this fixture in the activity
 # solver tests; one interval per label is exactly the same finite family.
 stopifnot(abs(z$audit$conditional_suppression_objective-3.8)<1e-10,z$release$verification$passed,
  !'audit'%in%names(z$release),all(z$release$events$time_lower==0),all(z$release$events$time_upper==10))
 u<-evaluate_temporal_events(x,z,'B',thresholds=c(0,1,2,10),paths=list(c('A','B')))
 stopifnot(u$coverage$fixed_target_identified,u$coverage$retained_original_first_targets==4,
  all(u$cdf$original>=u$cdf$lower),all(u$cdf$original<=u$cdf$upper),
  all(u$quantiles$original>=u$quantiles$lower),all(u$quantiles$original<u$quantiles$upper))

 # Independent point-query oracle, enumerating actual row containment and order.
 r<-z$release;v<-audit_temporal_events(r);cells<-v$cells
 for(i in seq_len(nrow(v$census))) {
  pattern<-unlist(v$census[i,c('first','second')],use.names=FALSE);pattern<-pattern[pattern>0]
  q<-cells[pattern,,drop=FALSE];point<-(q$time_lower+q$time_upper)/2
  hit<-vapply(r$subjects$id,function(id) {
   e<-r$events[r$events$id==id,,drop=FALSE]
   first<-which(e$event==q$event[1]&e$time_lower<=point[1]&point[1]<e$time_upper)
   if(length(pattern)==1L) return(length(first)>0)
   second<-which(e$event==q$event[2]&e$time_lower<=point[2]&point[2]<e$time_upper)
   length(first)>0&&length(second)>0&&min(e$position[first])<max(e$position[second])
  },logical(1))
  stopifnot(sum(hit)==v$census$support[i],
   max(table(r$subjects$sensitive[hit]))/sum(hit)==v$census$maximum_posterior[i])
 }
 # A budget conflict must not quietly drop the preserved endpoint.
 err(anonymize_temporal_events(x,c(0,10),3,preserve='B',max_width=1),'no feasible singleton partition')
 err(anonymize_temporal_events(x,c(0,1),3),'outside the public time grid')
 err(anonymize_temporal_events(x,c(0,1,1,4),3),'increasing public breaks')
 err(anonymize_temporal_events(x,c(0,10),3,L=3),'L <= 2')
 err(anonymize_temporal_events(x,c(0,10),3,partition_support=2),'partition_support')
 err(audit_temporal_events(r,max_patterns=1),'Pattern budget')
 bad<-z;bad$release$events$time_upper[1]<-bad$release$events$time_upper[1]+1
 err(evaluate_temporal_events(x,bad,'B'),'overlap')

 # Originally first target deleted while a later target remains: a count of
 # target-positive cases alone would incorrectly report full utility.
 dr<-data.frame(id=rep(paste0('q',1:4),each=3),time=rep(c(0,1,2),4),value=rep(c('A','B','B'),4))
 xr<-event_cohort(dr,data.frame(id=paste0('q',1:4),sensitive=rep(c('a','b'),2)),1)
 zr<-anonymize_temporal_events(xr,0:4,2,preserve='B',return_audit=TRUE)
 removed<-zr$audit$event_map$source_row%%3==2
 map<-zr$audit$event_map[removed,,drop=FALSE]
 erase<-paste(zr$release$events$id,zr$release$events$position)%in%paste(map$released_id,map$position)
 zr$release$events<-zr$release$events[!erase,,drop=FALSE];zr$audit$event_map<-zr$audit$event_map[!removed,,drop=FALSE]
 ur<-evaluate_temporal_events(xr,zr,'B')
 stopifnot(!ur$coverage$fixed_target_identified,ur$coverage$retained_original_first_targets==0,
  is.na(ur$mean$lower),all(is.na(ur$cdf$lower)))

 # Original time anchor persists after removing the original first event.
 za<-anonymize_temporal_events(xr,0:4,2,preserve='B',return_audit=TRUE)
 dropa<-za$audit$event_map$source_row%%3==1
 map<-za$audit$event_map[dropa,,drop=FALSE]
 erase<-paste(za$release$events$id,za$release$events$position)%in%paste(map$released_id,map$position)
 za$release$events<-za$release$events[!erase,,drop=FALSE];za$audit$event_map<-za$audit$event_map[!dropa,,drop=FALSE]
 stopifnot(evaluate_temporal_events(xr,za,'B')$coverage$fixed_target_identified,
  min(za$release$events$time_lower)==1)

 # Singleton-safe times need not have safe combinations. A selected-partition
 # failure is not an impossibility claim: coarser public cells can solve it.
 dj<-do.call(rbind,lapply(1:8,function(i) data.frame(id=paste0('j',i),
  time=c(0,1+((i-1)%/%2)%%2,3+((i-1)%/%4)),value=c('O','A','B'))))
 xj<-event_cohort(dj,data.frame(id=paste0('j',1:8),sensitive=rep(c('a','b'),4)),1)
 err(anonymize_temporal_events(xj,0:6,3,preserve=c('A','B')),'selected partition')
 zj<-anonymize_temporal_events(xj,c(0,6),3,preserve=c('A','B'))
 stopifnot(audit_temporal_events(zj)$passed)
 zcoarse<-anonymize_temporal_events(xj,0:6,3,preserve=c('A','B'),partition_support=8)
 stopifnot(audit_temporal_events(zcoarse)$passed,nrow(zcoarse$events)==nrow(dj))
 if(requireNamespace('sdcMicro',quietly=TRUE)) {
  zm<-anonymize_temporal_events(xr,0:4,2,preserve='B',partition='mdav',return_audit=TRUE)
  stopifnot(audit_temporal_events(zm$release)$passed,evaluate_temporal_events(xr,zm,'B')$coverage$fixed_target_identified)
 }
}

# Overlap cannot be certified even when each equality-token census looks safe.
over<-structure(list(subjects=data.frame(id=paste0('s',1:4),sensitive=rep(c('a','b'),2)),
 events=data.frame(id=paste0('s',1:4),position=rep(1L,4),event='X',time_lower=c(0,0,1,1),time_upper=c(2,2,3,3))),class='la_temporal_release')
err(audit_temporal_events(over,2,2,1),'overlap')
# Many repeats in a single person cannot impersonate distinct-case support.
one<-over;one$events<-data.frame(id=rep('s1',20),position=1:20,event='X',time_lower=0,time_upper=1)
stopifnot(!audit_temporal_events(one,2,2,1)$passed,audit_temporal_events(one,2,2,1)$minimum_support==1)

# Attack regression: an unqueried later event can exclude a point that is
# inside an earlier broad interval. Pure interval equality misses this.
sm<-data.frame(id=paste0('m',1:6),sensitive=rep(c('a','b'),3))
em<-do.call(rbind,lapply(1:6,function(i) data.frame(id=paste0('m',i),position=1:3,event=c('O','A','B'),
 time_lower=c(0,0,if(i<=3) 2 else 5),time_upper=c(1,10,if(i<=3) 3 else 6))))
nm<-structure(list(subjects=sm,events=em),class='la_temporal_release')
feasible_point<-function(e,point) {
 last<--Inf
 for(j in seq_len(nrow(e))) {
  value<-if(e$event[j]=='A') point else max(last,e$time_lower[j])
  if(value<last||value<e$time_lower[j]||value>=e$time_upper[j]) return(FALSE)
  last<-value
 }
 TRUE
}
stopifnot(sum(vapply(split(em,em$id),feasible_point,logical(1),point=4))==3)
err(audit_temporal_events(nm,3,2,1),'nondecreasing')
if(requireNamespace('highs',quietly=TRUE)) {
 repair<-getFromNamespace('la_temporal_suppress','longanon')(nm,3,2,1,'A',c(O=1,A=1,B=1),100000,30)
 nm$events<-nm$events[repair$keep,,drop=FALSE]
 stopifnot(audit_temporal_events(nm,3,2,1)$passed,repair$objective==6,
  sum(vapply(split(nm$events,nm$events$id),feasible_point,logical(1),point=4))==6)
}
zero<-event_cohort(d[FALSE,],s,1)
empty<-anonymize_temporal_events(zero,c(0,10),3,confidence=1,return_audit=TRUE)
stopifnot(nrow(empty$release$subjects)==8,nrow(empty$release$events)==0,audit_temporal_events(empty$release)$vacuous,
 !evaluate_temporal_events(zero,empty,'B')$coverage$fixed_target_identified)
cat('Exhaustive partition, conditional suppression, independent point-query, joint-knowledge, correspondence and boundary controls passed.\n')
