library(longanon)
# Two noisy observations very close in actual time are a finite but unstable
# slope. Repeated observations at one time provide no slope identification.
x<-longitudinal_history(data.frame(id=c('a','b','empty')),
 data.frame(id=c('a','b','empty'),episode_id=c('ea','eb','ee'),start=0,end=1),
 data.frame(observation_id=paste0('o',1:4),episode_id=c('ea','ea','eb','eb'),
  variable='mark',time=c(.5,.500001,.2,.2),value=c(0,1,0,1),status='observed'),
 dictionary=data.frame(variable='mark',kind='numeric',unit='arbitrary'),time_unit='seconds')
t<-longitudinal_task('slope','observed_slope',variable='mark')
d<-diagnose_longitudinal_tasks(x,t,min_span=.01)
stopifnot(nrow(d)==3L,all(d$time_unit=='seconds'),d$eligible[d$id=='a'],
 d$observed_statistic[d$id=='a']>999999,
 grepl('short_time_support',d$diagnostic[d$id=='a']),
 d$distinct_times[d$id=='b']==1L,!d$eligible[d$id=='b'],
 d$observed_rows[d$id=='empty']==0L,!d$eligible[d$id=='empty'])
v<-evaluate_longitudinal_tasks(x,x,t)
stopifnot(v$eligible_units==1L,abs(v$estimate-d$observed_statistic[d$id=='a'])<1e-8)
err<-try(diagnose_longitudinal_tasks(x,longitudinal_task('event_time',event='anything')),silent=TRUE)
stopifnot(inherits(err,'try-error'))
