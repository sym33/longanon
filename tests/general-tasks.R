library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
d<-longitudinal_design('regular',points=24,empty_units=0)
x<-simulate_longitudinal(d,16,seed=12)$data;y<-simulate_longitudinal(d,16,seed=13)$data
t<-list(longitudinal_task('mean','mean',variable='signal1'),longitudinal_task('slope','slope',variable='signal1',contrast=c('1','0')),
 longitudinal_task('change','change',variable='signal2',baseline=c(0,.5),window=c(.5,Inf)))
z<-evaluate_longitudinal_tasks(x,tasks=t,strata='group')
stopifnot(all(z$status=='ok'),all(z$reference==z$estimate),all(z$source_identified))
err(longitudinal_task('change',variable='signal1',window=c(.3,1),baseline=c(0,.5)))
err(longitudinal_task('event_time',event='target',window=c(0,1)))
f<-longitudinal_task('forecast','forecast',variable='signal1',options=list(origins=.4,horizons=.15,target_window=.1))
z<-evaluate_longitudinal_tasks(x,tasks=f,context=list(test=y))
stopifnot(z$status=='evaluated',z$reference==z$estimate,z$eligible_units>0)
z<-anonymize_measurements(x,4,confidence=1,method='farthest',return_audit=TRUE)
stopifnot(evaluate_longitudinal_tasks(x,z,f,context=list(test=y))$status=='unsupported_output')

e<-simulate_longitudinal(longitudinal_design('events',episodes=2,empty_units=0,dropout=0),24,seed=15)$data
s<-setNames(e$subjects$sensitive,e$subjects$id)
p<-longitudinal_events(e,s,.1,ties='source_order',episode_policy='person_clock')$cohort
z<-anonymize_temporal_events(p,c(0,3),k=3,confidence=1,preserve='target',suppression='local',return_audit=TRUE)
tt<-list(longitudinal_task('event_time','target_time',event='target'),longitudinal_task('event_fraction','early',event='target',threshold=.5),
 longitudinal_task('event_rate','rate',event='target',window=c(0,1)),longitudinal_task('path','path',path=c('activity_A','target'),window=c(0,1)))
u<-evaluate_longitudinal_tasks(e,z,tt)
stopifnot(all(u$status=='ok'),all(u$source_identified[1:3]),!u$source_identified[4],
 all(u$reference[1:3]>=u$lower[1:3]),all(u$reference[1:3]<=u$upper[1:3]),u$diagnostic[4]<=u$reference[4])
stopifnot(evaluate_longitudinal_tasks(e,tasks=tt)$estimate[4]==u$reference[4])
if(requireNamespace('survival',quietly=TRUE)) {
 survival<-longitudinal_task('survival','survival',event='target',episode=1,options=list(grid=c(0,.5,.9)))
 a<-evaluate_longitudinal_tasks(e,tasks=survival)
 stopifnot(all(a$status=='ok'),all(a$reference==a$estimate),a$estimate[1]==1)
 stopifnot(evaluate_longitudinal_tasks(e,z,survival)$status=='unsupported_output')
}
cat('General observed tasks, explicit contrasts, original controls, forecast/test separation, censored endpoint adapter and interval-output refusal passed.\n')
