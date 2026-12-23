library(longanon)
err<-function(x)stopifnot(inherits(tryCatch({force(x);NULL},error=identity),'error'))
ids<-paste0('PRIVATE_PERSON_',1:12)
s<-data.frame(id=ids,sensitive=rep(c('a','b'),6),age=30:41,
 region=factor(rep(c('east','west',NA),4)))
ep<-data.frame(id=rep(ids,each=2),episode_id=paste0('PRIVATE_EP_',1:24),
 start=rep(c(0,10),12),end=rep(c(9,19),12),end_status=rep(c('complete','censored'),12))
m<-do.call(rbind,lapply(1:11,function(i)data.frame(observation_id=paste0('PRIVATE_OBS_',i,'_',1:5),
 episode_id=ep$episode_id[(i-1)*2+c(1,1,1,2,2)],
 variable=c('score','score','state','state','score'),time=c(1,1,4,11,13),
 value=c(i,i+2,NA,NA,NA),status=c('observed','observed','observed','observed','missing'),
 label=c(NA,NA,if(i%%2)'stable'else 'active','stable',NA))))
e<-data.frame(event_id=paste0('PRIVATE_EVENT_',1:22),episode_id=rep(ep$episode_id[seq(1,21,2)],each=2),
 time=2,event=rep(c('arrival','test'),11),source_order=rep(c(1L,2L),11))
attributes<-data.frame(event_id=e$event_id,attribute='site',type='character',value=rep(c('room|1','room:2'),11))
dict<-data.frame(variable=c('score','state'),kind=c('numeric','categorical'),unit=c('points',''))
x<-longitudinal_history(s,ep,m,e,dict,attributes,time_unit='hours',time_reference='person')
tasks<-list(longitudinal_task('mean','mean_score',variable='score'),
 longitudinal_task('category_fraction','stable_fraction',variable='state',options=list(level='stable')),
 longitudinal_task('record_count','events',options=list(table='events')),
 longitudinal_task('record_count','measurements',options=list(table='measurements')))
set.seed(720);bundle<-anonymize(x,k=3,confidence=.75,tasks=tasks,return_audit=TRUE)
r<-bundle$release;profile<-analyse_anon(r);private<-evaluate_longitudinal_tasks(x,bundle,tasks)
diagnostics<-diagnose_longitudinal_tasks(x,tasks)
stopifnot(nrow(diagnostics)==48,all(diagnostics$eligible[diagnostics$kind=='record_count']))
stopifnot(inherits(r,'la_history_release'),audit_anonymized(r)$passed,
 all(private$status=='ok'),all(private$reference>=profile$answers$lower),
 all(private$reference<=profile$answers$upper),
 all(c(1,2)%in%r$cells$episode),nrow(r$subjects)==12,
 nrow(r$categorical_cells)>0,nrow(r$event_cells)>0,nrow(r$event_attribute_cells)>0,
 all(c('age','region','end_status')%in%r$metadata_cells$field),
 !any(grepl('PRIVATE_',capture.output(str(r)))))
# Independent task definitions: person means keep replicate weights, observed
# categorical fractions use observed rows, counts include empty roster units.
truth<-c(mean(2:12),mean(c(rep(1,6),rep(.5,5))),22/12,55/12)
stopifnot(all(truth>=profile$answers$lower-1e-12),all(truth<=profile$answers$upper+1e-12),
 identical(as.integer(profile$answers$eligible_units),c(11L,11L,12L,12L)))
# Each source row is independently checked against its block's possible cells.
map<-bundle$audit$subject_map
for(i in seq_len(nrow(m))) {
 at<-match(m$episode_id[i],ep$episode_id);b<-map$block[match(ep$id[at],map$original_id)]
 ordinal<-if(ep$start[at]==0)1 else 2
 cells<-if(m$variable[i]=='score')r$cells else r$categorical_cells
 hit<-cells$block==b&cells$episode==ordinal&cells$variable==m$variable[i]&
  cells$status==m$status[i]&cells$time_lower<=m$time[i]&cells$time_upper>m$time[i]
 if(m$status[i]=='observed')hit<-hit&if(m$variable[i]=='score')
  cells$value_lower<=m$value[i]&cells$value_upper>m$value[i]else cells$label==m$label[i]
 stopifnot(any(hit,na.rm=TRUE))
}
# Refuse appended private information and contradictory typed contents.
bad<-r;bad$private_map<-map;err(audit_anonymized(bad))
bad<-r;bad$categorical_cells$label[1]<-NA_character_;err(audit_anonymized(bad))
bad<-r;bad$event_cells$time_upper[1]<-bad$event_cells$time_lower[1];err(audit_anonymized(bad))
bad<-bundle;bad$release$event_attribute_cells$value[1]<-'changed';err(evaluate_longitudinal_tasks(x,bad,tasks))
bad<-bundle;bad$release$task_bounds$upper[1]<-bad$release$task_bounds$upper[1]+1;err(evaluate_longitudinal_tasks(x,bad,tasks))
other<-x;other$subjects$age[1]<-100;err(evaluate_longitudinal_tasks(other,bundle,tasks))
err(anonymize(x,k=20,confidence=.75))
err(anonymize(x,k=3,confidence=.1))
# Categorical-only, event-only and entirely empty native histories all have
# usable public count/fraction readouts without fake numeric measurements.
cat_x<-longitudinal_history(s,ep,m[m$variable=='state',],dictionary=dict[2,,drop=FALSE],time_unit='hours',time_reference='person')
cat_r<-anonymize(cat_x,k=3,confidence=1,tasks=tasks[[2]])
stopifnot(audit_anonymized(cat_r)$passed,analyse_anon(cat_r)$answers$eligible_units==11)
event_x<-longitudinal_history(s,ep,events=e,event_attributes=attributes,time_unit='hours',time_reference='person')
event_r<-anonymize(event_x,k=3,confidence=1)
stopifnot(audit_anonymized(event_r)$passed,nrow(event_r$event_attribute_cells)>0,
 analyse_anon(event_r)$answers$eligible_units==12)
empty_x<-longitudinal_history(s,ep[FALSE,],time_unit='hours')
empty_r<-anonymize(empty_x,k=3,confidence=1)
empty_a<-analyse_anon(empty_r)$answers
stopifnot(audit_anonymized(empty_r)$passed,empty_a$lower==0,empty_a$upper==0,empty_a$eligible_units==12)
roundtrip<-unserialize(serialize(r,NULL))
stopifnot(identical(roundtrip,r),identical(analyse_anon(roundtrip),profile))
# Complete-source grouping/readout also works through the optional actual MDAV.
if(requireNamespace('sdcMicro',quietly=TRUE)) {
 z<-anonymize(x,k=3,confidence=.75,tasks=tasks,method='mdav',return_audit=TRUE)
 stopifnot(audit_anonymized(z$release)$passed,all(evaluate_longitudinal_tasks(x,z,tasks)$status=='ok'))
}
# Ordinary mixed or missing cross-sectional tables use the same set contract;
# no rows are discarded and no artificial longitudinal analysis is implied.
table<-data.frame(private_id=ids,age=c(NA_real_,31:41),state=rep(c('','stable','active'),4),flag=rep(c(TRUE,FALSE),6))
q<-list(longitudinal_task('mean','age',variable='age'),
 longitudinal_task('category_fraction','blank',variable='state',options=list(level='')))
table_r<-anonymize(table,id='private_id',k=3,tasks=q)
ta<-analyse_anon(table_r)$answers
stopifnot(audit_anonymized(table_r)$passed,inherits(table_r,'la_tabular_set_release'),
 nrow(table_r$subjects)==12,ta$eligible_units[1]==11,ta$eligible_units[2]==12,
 ta$lower[1]<=mean(table$age,na.rm=TRUE),ta$upper[1]>=mean(table$age,na.rm=TRUE),
 ta$lower[2]<=1/3,ta$upper[2]>=1/3,!grepl('PRIVATE_',paste(capture.output(str(table_r)),collapse='')))
