library(longanon)
chain<-getFromNamespace('la_temporal_chain','longanon')
cut<-getFromNamespace('la_temporal_local_cut','longanon')
contains<-getFromNamespace('sequence_contains','longanon')
set.seed(1731)
for(trial in 1:12) {
 n<-7L;time<-seq_len(n)
 e<-data.frame(time_lower=vapply(time,function(t) sample(0:t,1),numeric(1)),
  time_upper=time+1+sample(0:5,n,replace=TRUE))
 mandatory<-sample(c(TRUE,FALSE),n,replace=TRUE,prob=c(.2,.8));cost<-sample(1:9,n,replace=TRUE)
 best<--Inf
 for(mask in 0:(2^n-1)) {
  keep<-as.logical(intToBits(mask)[seq_len(n)])
  if(any(mandatory&!keep)||any(diff(e$time_lower[keep])<0)||any(diff(e$time_upper[keep])<0)) next
  best<-max(best,sum(cost[keep]))
 }
 fit<-chain(e,mandatory,cost)
 stopifnot(is.null(fit)==!is.finite(best))
 if(!is.null(fit)) stopifnot(sum(cost[fit])==best,all(which(mandatory)%in%fit))
 tokens<-sample(1:3,n,replace=TRUE)
 for(pattern in list(1L,c(1L,2L),c(1L,1L))) {
  best<-Inf
  for(mask in 0:(2^n-1)) {
   removed<-as.logical(intToBits(mask)[seq_len(n)])
   if(any(mandatory&removed)||contains(tokens[!removed],pattern)) next
   best<-min(best,sum(cost[removed]))
  }
  fit<-cut(seq_len(n),tokens,pattern,mandatory,cost)
  stopifnot(is.null(fit)==!is.finite(best))
  if(!is.null(fit)) stopifnot(sum(cost[fit])==best,!contains(tokens[!seq_len(n)%in%fit],pattern))
 }
}

# One rare reversed order must not erase the common event in every case.
d<-do.call(rbind,lapply(1:8,function(i) data.frame(id=paste0('s',i),time=0:2,
 value=if(i<8) c('O','registration','treatment') else c('O','treatment','registration'))))
x<-event_cohort(d,data.frame(id=paste0('s',1:8),sensitive=rep(c('a','b'),4)),1)
local<-anonymize_temporal_events(x,c(0,10),2,confidence=.8,preserve='treatment',suppression='local',return_audit=TRUE)
failure<-tryCatch(anonymize_temporal_events(x,0:4,2,confidence=.8,preserve='treatment',partition='fixed',suppression='local',max_patterns=2),error=identity)
stopifnot(inherits(failure,'error'),grepl('preserved-only patterns are unsafe',conditionMessage(failure),fixed=TRUE))
stopifnot(nrow(local$release$events)==23,sum(local$release$events$event=='registration')==7,
 audit_temporal_events(local$release)$passed,!local$audit$conditional_optimal,
 evaluate_temporal_events(x,local,'treatment',paths=list(c('registration','treatment')))$paths$released_cases==7)
# Pair deletion can make a previously safe singleton unsafe in the next round.
paths<-list(c('O','A','B'),c('O','A','C'),c('O','B'),c('O','C'))
dc<-do.call(rbind,lapply(1:4,function(i) data.frame(id=paste0('c',i),time=seq_along(paths[[i]])-1,value=paths[[i]])))
xc<-event_cohort(dc,data.frame(id=paste0('c',1:4),sensitive=rep(c('a','b'),2)),1)
zc<-anonymize_temporal_events(xc,c(0,10),2,confidence=1,preserve='O',suppression='local',return_audit=TRUE)
stopifnot(zc$audit$repair_rounds>=2,!any(zc$release$events$event%in%c('B','C')),audit_temporal_events(zc$release)$passed)
if(requireNamespace('highs',quietly=TRUE)) {
 global<-anonymize_temporal_events(x,c(0,10),2,confidence=.8,preserve='treatment',return_audit=TRUE)
 stopifnot(nrow(global$release$events)==16,global$audit$conditional_optimal)
}
cat('Independent exhaustive endpoint-chain and local pattern-cut optima; rare-order regression and final joint audit passed.\n')
