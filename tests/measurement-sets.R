library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
ids<-paste0('CONFIDENTIAL_SUBJECT_',1:8)
s<-data.frame(id=ids,group=rep(0:1,each=4),sensitive=rep(c('a','b'),4))
ep<-data.frame(id=ids,episode_id=paste0('ep',1:8),start=0,end=1)
values<-c(1,3,5,NA,100,NA,NA,NA)
m<-do.call(rbind,lapply(1:8,function(i) data.frame(observation_id=paste0('o',i),episode_id=ep$episode_id[i],variable='v',time=.3,
 value=values[i],status=if(is.na(values[i])) 'missing' else 'observed',private_extra='never_publish')))
x<-longitudinal_history(s,ep,m,dictionary=data.frame(variable='v',kind='numeric',unit='u'),time_unit='t')
tasks<-list(longitudinal_task('mean','mean',variable='v'),longitudinal_task('mean','contrast',variable='v',contrast=c('1','0')))
z<-anonymize_measurements(x,k=4,confidence=.8,strata='group',method='farthest',tasks=tasks,return_audit=TRUE)
a<-audit_measurements(z$release);u<-evaluate_longitudinal_tasks(x,z,tasks,strata='group')
stopifnot(a$passed,a$minimum_support==4,a$maximum_posterior==.5,u$reference[1]==27.25,u$lower[1]==25.75,u$upper[1]==28.75,
 u$reference[2]==97,u$lower[2]==95,u$upper[2]==99,all(u$source_identified),all(is.na(u$estimate)))
stopifnot(!any(grepl('CONFIDENTIAL|never_publish',capture.output(str(z$release)))))
bad<-z;bad$release$cells$value_lower[which(bad$release$cells$status=='observed')[1]]<-500
err(evaluate_longitudinal_tasks(x,bad,tasks,strata='group'))
other<-x;other$measurements$value[1]<-200;err(evaluate_longitudinal_tasks(other,z,tasks,strata='group'))
changed<-longitudinal_task('mean','mean',variable='v',window=c(.5,1))
stopifnot(evaluate_longitudinal_tasks(x,z,changed,strata='group')$status=='unsupported_output')
bad<-z$release;bad$private_map<-z$audit;err(audit_measurements(bad))
err(anonymize_measurements(x,5,strata='group',method='farthest'))
one<-setNames(rep('a',8),ids);err(anonymize_measurements(x,4,sensitive=one,method='farthest'))

# Genuine multichannel asynchronous input, replicates, episodes, empty units and
# integer/binary status tables are retained as possible sets without alignment.
sim<-simulate_longitudinal(longitudinal_design('irregular',episodes=2,empty_units=.1,missing=.2,replicates=.4),24,seed=7)$data
tasks<-list(longitudinal_task('mean','m',variable='signal1'),longitudinal_task('slope','s',variable='signal2'),
 longitudinal_task('change','d',variable='signal1',baseline=c(0,.5),window=c(.5,1)))
for(method in c('farthest',if(requireNamespace('sdcMicro',quietly=TRUE)) 'mdav')) {
 z<-anonymize_measurements(sim,4,confidence=1,method=method,features='temporal',tasks=tasks,return_audit=TRUE)
 u<-evaluate_longitudinal_tasks(sim,z,tasks)
 stopifnot(audit_measurements(z$release)$passed,all(u$status=='ok'),all(u$reference>=u$lower),all(u$reference<=u$upper),
  nrow(z$release$subjects)==24,all(c('observed','missing')%in%z$release$cells$status),all(c(1,2)%in%z$release$cells$episode))
}
cat('Whole-unit set/attribute contract, truthful containment, public eligibility weighting and three observed numeric task bounds passed.\n')
