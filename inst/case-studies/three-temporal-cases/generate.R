# Fully specified own-law examples. No real records or fitted source schedules.
case_seed <- function(seed, f) withr::with_seed(seed, f())
case_event_source <- function(n,design,seed) case_seed(seed,function() {
 ids<-paste0('source',seq_len(n))
 subjects<-data.frame(id=ids,sensitive=rep(c('a','b'),length.out=n))
 rows<-lapply(ids,function(id) {
  speed<-if(design=='coupled')exp(rnorm(1,sd=.35)-.35^2/2) else 1
  time<-c(0,.2);label<-c('origin','A');previous<-sample(c('B','C'),1)
  for(cycle in 1:4) {
   branch<-if(design=='coupled'&&runif(1)<.8)previous else sample(c('B','C'),1)
   gap<-rgamma(2,shape=3,scale=.35*speed)
   context<-tail(time,1)+gap[1]/2
   time<-c(time,context,tail(time,1)+gap[1],tail(time,1)+sum(gap))
   label<-c(label,'context',branch,'A');previous<-branch
  }
  keep<-time<24
  data.frame(id=id,time=time[keep],value=label[keep])
 })
 x<-event_cohort(do.call(rbind,rows),subjects,time_width=.1)
 x$time_unit<-'model_hours';x$protection_unit<-'simulated_unit';x
})
case_event_queries <- function() {
 list(ABA_early=temporal_query(c('A','B','A'),c(0,4),max_gap=2),
      ACA_early=temporal_query(c('A','C','A'),c(0,4),max_gap=2),
      BAB_early=temporal_query(c('B','A','B'),c(0,6),max_gap=2),
      CBC_window=temporal_query(c('C','A','C'),c(2,9),max_gap=2),
      ABA_middle=temporal_query(c('A','B','A'),c(3,8),max_gap=1.5),
      ACA_middle=temporal_query(c('A','C','A'),c(3,8),max_gap=1.5),
      AB_late=temporal_query(c('A','B'),c(5,12),max_gap=1),
      AC_late=temporal_query(c('A','C'),c(5,12),max_gap=1))
}
case_interval_source <- function(n,recurrences,seed) case_seed(seed,function() {
 ids<-paste0('source',seq_len(n))
 subjects<-data.frame(id=ids,sensitive=rep(c('a','b'),length.out=n))
 even<-rbind(c(0,0,0),c(0,1,1),c(1,0,1),c(1,1,0))
 odd<-1-even
 rows<-list()
 for(id in ids) for(episode in seq_len(recurrences)) {
  pool<-if(runif(1)<.65)even else odd
  bits<-pool[sample.int(4,1),]
  start<-(episode-1)*8+.25+4*bits+runif(3,-.1,.1)
  rows[[length(rows)+1L]]<-data.frame(id=id,label=c('A','B','C'),
    start=start,end=start+2+runif(3,-.1,.1))
 }
 interval_cohort(do.call(rbind,rows),subjects,'model_hours','simulated_unit')
})
case_interval_queries <- function() {
 list(AB_early=list(labels=c('A','B'),window=c(0,3),min_duration=.5),
      AC_early=list(labels=c('A','C'),window=c(0,3),min_duration=.5),
      BC_early=list(labels=c('B','C'),window=c(0,3),min_duration=.5),
      ABC_early=list(labels=c('A','B','C'),window=c(0,3),min_duration=.5),
      ABC_first=list(labels=c('A','B','C'),window=c(0,7),min_duration=1),
      ABC_middle=list(labels=c('A','B','C'),window=c(4,11),min_duration=1),
      ABC_later=list(labels=c('A','B','C'),window=c(8,15),min_duration=.5),
      ABC_total=list(labels=c('A','B','C'),window=c(0,16),min_duration=2.5))
}
