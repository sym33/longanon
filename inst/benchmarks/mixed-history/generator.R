# Fully specified artificial mixed-history law; no real-data calibration.
mixed_history_fixture <- function(law=c('persistent','rare_codes','informative'),n=128L,seed=1L,prefix='unit_') {
 law<-match.arg(law);stopifnot(n>=16,n%%2==0)
 previous_kind <- RNGkind()
 withr::local_preserve_seed()
 on.exit(suppressWarnings(do.call(RNGkind, as.list(previous_kind))), add = TRUE, after = FALSE)
 set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
 ids<-paste0(prefix,seq_len(n));sensitive<-sample(rep(c('A','B'),each=n/2));z<-as.numeric(sensitive=='B')
 subjects<-data.frame(id=ids,sensitive=sensitive,age=round(50+6*z+rnorm(n,0,10)),region=sample(LETTERS[1:4],n,TRUE))
 episodes<-measurements<-events<-attributes<-list();mc<-ec<-0L
 levels<-switch(law,persistent=4L,rare_codes=1024L,informative=128L)
 empty<-seq.int(n-max(1L,round(.03*n))+1L,n)
 add_measurement<-function(ep,variable,time,value=NA_real_,label=NA_character_,status='observed') {
  mc<<-mc+1L;measurements[[mc]]<<-data.frame(observation_id=paste0('private_m',mc),episode_id=ep,
   variable=variable,time=time,value=value,status=status,label=label)
 }
 for(i in seq_len(n)) {
  intercept<-rnorm(1,1.2*z[i],.8);slope<-.05+.08*z[i]+rnorm(1,0,.025)
  waves<-if(law=='informative'&&runif(1)<(.12+.2*z[i]))1L else 2L
  residual<-rnorm(1,0,.5);last_time<-0;state<-rbinom(1,1,.2+.6*z[i])
  for(w in seq_len(waves)) {
   ep<-paste0('private_ep_',i,'_',w);start<-(w-1)*10;end<-w*10
   episodes[[length(episodes)+1L]]<-data.frame(id=ids[i],episode_id=ep,start=start,end=end,
    end_status=if(waves==1L)'early_end'else 'complete')
   if(i%in%empty)next
   visits<-max(4L,rpois(1,if(law=='informative')6+4*z[i]+max(0,intercept)else 8))
   time<-sort(runif(visits,start+.05,end-.05))
   for(t in time) {
    rho<-exp(-(t-last_time)/2);residual<-rho*residual+sqrt(max(0,1-rho^2))*rnorm(1,0,.5)
    signal<-intercept+slope*t+1.2*sin(t/4)+residual;last_time<-t
    missing<-runif(1)<if(law=='informative')plogis(-2.3+.25*signal)else .08
    add_measurement(ep,'signal',t,if(missing)NA_real_ else signal,status=if(missing)'missing'else 'observed')
    if(!missing&&runif(1)<.1)add_measurement(ep,'signal',t,signal+rnorm(1,0,.08))
    state<-rbinom(1,1,.75*state+.25*(.2+.6*z[i]))
    add_measurement(ep,'state',t,label=if(state)'active'else 'stable')
    # Long-tail nominal codes are independent of the scientific signal/state.
    code<-sample.int(levels,1,prob=1/sqrt(seq_len(levels)))
    add_measurement(ep,'code',t,label=paste0('code_',code))
   }
   count<-max(2L,rpois(1,3+2*z[i]));et<-sort(runif(count,start+.02,end-.02))
   if(count>=3&&runif(1)<.2)et[2]<-et[1]
   label<-sample(c('visit','test','followup'),count,TRUE,prob=c(.5,.3,.2))
   for(j in seq_len(count)) {
    ec<-ec+1L;event_id<-paste0('private_e',ec)
    events[[ec]]<-data.frame(event_id=event_id,episode_id=ep,time=et[j],event=label[j],source_order=j)
    attributes[[ec]]<-data.frame(event_id=event_id,attribute='site',type='character',value=sample(letters[1:8],1))
   }
  }
 }
 dictionary<-data.frame(variable=c('signal','state','code'),kind=c('numeric','categorical','categorical'),unit=c('signal','state','nominal_code'))
 x<-longanon::longitudinal_history(subjects,do.call(rbind,episodes),do.call(rbind,measurements),
  do.call(rbind,events),dictionary,do.call(rbind,attributes),time_unit='hours',time_reference='person')
 tasks<-list(longanon::longitudinal_task('mean','mean_signal',variable='signal'),
  longanon::longitudinal_task('slope','slope_signal',variable='signal'),
  longanon::longitudinal_task('change','change_signal',variable='signal',baseline=c(0,10),window=c(10,20)),
  longanon::longitudinal_task('category_fraction','active_fraction',variable='state',options=list(level='active')),
  longanon::longitudinal_task('record_count','event_count',options=list(table='events')),
  longanon::longitudinal_task('record_count','measurement_count',options=list(table='measurements')))
 list(data=x,tasks=tasks,metadata=list(law=law,n=n,seed=seed,nominal_levels=levels,
  numeric_law='irregular-time OU residual, regime-related slope and sinusoidal drift',
  categorical_law='persistent binary state plus independent long-tail codes',calibrated_to_real_data=FALSE))
}

# Independent evaluator used by the comparative protocol, not package internals.
mixed_source_values <- function(x) {
 ids<-x$subjects$id;m<-x$measurements;e<-x$events
 mi<-x$episodes$id[match(m$episode_id,x$episodes$episode_id)]
 ei<-x$episodes$id[match(e$episode_id,x$episodes$episode_id)]
 answer<-matrix(NA_real_,length(ids),6,dimnames=list(ids,c('mean_signal','slope_signal','change_signal','active_fraction','event_count','measurement_count')))
 for(i in seq_along(ids)) {
  d<-m[mi==ids[i]&m$variable=='signal'&m$status=='observed',]
  if(nrow(d)) {
   answer[i,1]<-mean(d$value);dt<-d$time-mean(d$time)
   if(sum(dt^2)>0)answer[i,2]<-sum(dt*(d$value-mean(d$value)))/sum(dt^2)
   early<-d$value[d$time<10];late<-d$value[d$time>=10&d$time<20]
   if(length(early)&&length(late))answer[i,3]<-mean(late)-mean(early)
  }
  q<-m[mi==ids[i]&m$variable=='state'&m$status=='observed',]
  if(nrow(q))answer[i,4]<-mean(q$label=='active')
  answer[i,5]<-sum(ei==ids[i]&e$time>=0)
  answer[i,6]<-sum(mi==ids[i]&m$time>=0)
 }
 answer
}

mixed_cardinality_fixture <- function(n,seed=1L) {
 ids<-paste0('u',seq_len(n));subjects<-data.frame(id=ids)
 ep<-data.frame(id=ids,episode_id=ids,start=0,end=4)
 m<-data.frame(observation_id=paste0('o',seq_len(4*n)),episode_id=rep(ids,each=4),
  variable='code',time=rep(0:3,n),value=NA_real_,status='observed',label=paste0('level_',seq_len(4*n)))
 longanon::longitudinal_history(subjects,ep,m,dictionary=data.frame(variable='code',kind='categorical',unit='nominal'),time_unit='hours')
}
