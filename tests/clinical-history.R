library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
s<-data.frame(id=paste0('p',1:8),private_static=1:8)
ep<-data.frame(id=s$id,episode_id=paste0('e',1:8),start=0,end=4)
dict<-data.frame(variable=c('HR','Cr','Vent','GCS','ward'),kind=c('numeric','numeric','binary','ordinal','categorical'),unit=c('bpm','mg/dL','indicator','score',''))
m<-data.frame(observation_id=paste0('m',1:7),episode_id='e1',variable=c('HR','HR','HR','Cr','Vent','GCS','ward'),
 time=c(0,0,2,1,0,0,0),value=c(70,72,76,NA,1,15,NA),status=c('observed','observed','observed','missing','observed','observed','observed'),
 label=c(rep(NA_character_,6),'acute'),raw_value=c('70','72','76','-1','1','15','acute'))
ev<-data.frame(event_id=c('a','b','c'),episode_id='e1',time=c(0,0,3),event=c('register','test','antibiotic'),source_order=1:3)
at<-data.frame(event_id='a',attribute='Age',type='int',value='65')
x<-clinical_history(s,ep,m,ev,dict,at,time_unit='hours')
stopifnot(identical(x$measurements,m),nrow(x$events)==3,x$events$time[1]==x$events$time[2],nrow(x$subjects)==8)
f<-clinical_profile(x)
stopifnot(f$summary['empty_measurement_units']==7,f$summary['extra_simultaneous_events']==1,
 f$variables$replicate_rows[f$variables$variable=='HR']==1)
kinds<-m;kinds$status[4]<-'not_measured'
not_measured<-clinical_history(s,ep,kinds,ev,dict,at,time_unit='hours')
stopifnot(clinical_profile(not_measured)$variables$not_measured[2]==1)
stopifnot(nrow(core_methods('clinical'))==4)
empty<-subset_clinical(x,'p8');stopifnot(nrow(empty$episodes)==1,nrow(empty$measurements)==0)
# Multiple episodes of the same person survive a whole-person subset.
y<-x;y$episodes<-rbind(y$episodes,data.frame(id='p1',episode_id='e1b',start=10,end=20))
y<-do.call(clinical_history,y[c('subjects','episodes','measurements','events','dictionary','event_attributes','time_unit','protection_unit','time_reference')])
stopifnot(nrow(subset_clinical(y,'p1')$episodes)==2)
err(clinical_event_cohort(y,setNames(rep('all',8),s$id),1,attributes='exclude'))
# Explicit projection loses attributes, never attaches the original payload.
sa<-setNames(rep('all',8),s$id)
err(clinical_event_cohort(x,sa,1))
err(clinical_event_cohort(x,sa,1,attributes='exclude',measurements='exclude'))
p<-clinical_event_cohort(x,sa,1,ties='source_order',attributes='exclude',measurements='exclude')
reordered<-x;reordered$episodes<-reordered$episodes[nrow(reordered$episodes):1,]
pp<-clinical_event_cohort(reordered,sa,1,ties='source_order',attributes='exclude',measurements='exclude')
stopifnot(identical(pp$cohort,p$cohort))
stopifnot(identical(p$cohort$origin_times,ev$time),nrow(p$cohort$subjects)==8,
 identical(p$cohort$events$position,1:3),p$audit$excluded_event_attributes==1,
 !('Age'%in%names(p$cohort$events)),!('private_static'%in%names(p$cohort$subjects)))
r<-anonymize_tlkc(p$cohort,k=2,L=2,confidence=1,theta=1,max_patterns=1000,knowledge='sequence')
u<-clinical_event_utility(p$cohort,r,'antibiotic')
stopifnot(u$original_target_cases==1,u$released_target_cases==0,
 u$fixed_target_status=='not_identified_after_suppression',is.na(u$retained_case_mean_lower))
err(clinical_numeric_view(x,'HR'))
v<-clinical_numeric_view(x,'HR',duplicates='mean')
stopifnot(v$data$data$value[1]==71,v$audit$replicates_combined==1,length(v$audit$empty_unit_ids)==7)
err(clinical_numeric_view(x,'Cr'))
# Schema mutations are independently rejected, not silently repaired.
bad<-m;bad$value[4]<-0;err(clinical_history(s,ep,bad,ev,dict,at,time_unit='hours'))
bad<-m;bad$value[5]<-2;err(clinical_history(s,ep,bad,ev,dict,at,time_unit='hours'))
bad<-m;bad$time[1]<-5;err(clinical_history(s,ep,bad,ev,dict,at,time_unit='hours'))
bad<-m;bad$observation_id[2]<-bad$observation_id[1];err(clinical_history(s,ep,bad,ev,dict,at,time_unit='hours'))
bad<-ev;bad$source_order[2]<-1;err(clinical_history(s,ep,m,bad,dict,at,time_unit='hours'))
cat('Native typed/replicate/tie/missing/roster/episode contracts, explicit projections and fixed-target loss passed.\n')
