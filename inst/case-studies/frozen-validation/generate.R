# Two public explanatory source laws, not fitted clinical generators.
fv_seed <- function(seed, fun) withr::with_seed(seed, fun())
fv_source<-function(n,law,seed)fv_seed(seed,function() {
 stopifnot(n>=40,n==as.integer(n),law%in%c('continuous','switch'))
 ids<-paste0('source',seq_len(n));effect<-rnorm(n,sd=.65)
 sensitive<-ifelse(runif(n)<plogis(.8*effect),'high','low')
 rows<-list()
 for(i in seq_len(n)) {
  M<-if(law=='continuous')2L else 2L+rbinom(1,1,plogis(-.8+.6*effect[i]))
  z<-rnorm(1);state<-sample(c(-1,1),1);phase<-runif(1,0,2*pi);clock<-runif(1)
  for(w in seq_len(M)) {
   if(law=='continuous') {
    z<-.65*z+sqrt(1-.65^2)*rnorm(1)
    anchor<-10*(w-1)+1+runif(1,0,.8)
    starts<-anchor+c(0,2.3*plogis(-.7+.3*z+.2*rnorm(1)),
                        2.7*plogis(-.6-.4*z+.4*rnorm(1)))
    duration<-.5+4*plogis(.35+effect[i]+.85*z+.5*rnorm(3))
   } else {
    if(runif(1)>.8)state<- -state
    z<-.4*z+sqrt(1-.4^2)*rnorm(1)
    anchor<-10*(w-1)+.8+.4*clock+runif(1,0,.4)
    starts<-anchor+c(1+.3*sin(phase+.5*w),
      .15+1.9*plogis(1.1*state+.4*rnorm(1)),
      .15+1.9*plogis(-1.1*state+.4*rnorm(1)))
    duration<-.6+3.8*plogis(.3+.8*state+.65*effect[i]+.6*z+.6*rnorm(3))
   }
   rows[[length(rows)+1L]]<-data.frame(id=ids[i],label=c('A','B','C'),start=starts,end=starts+duration)
  }
 }
 interval_cohort(do.call(rbind,rows),data.frame(id=ids,sensitive=sensitive),'model_hours','simulated_unit')
})
