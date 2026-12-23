library(longanon)
err<-function(x)stopifnot(tryCatch({force(x);FALSE},error=function(e)TRUE))
# Identical public products from the familiar and specialised entries.
x<-la_data(data.frame(id=rep(paste0('PRIVATE_',1:12),each=4),
 time=rep(0:3,12),value=rep(c(0,1,3,5),12)+rep(1:12,each=4)))
set.seed(101);r<-anonymize(x,type='regular',k=3)
set.seed(101);native<-anonymize_trajectories(x,k=3,distance='euclidean')
stopifnot(identical(r,native),audit_anonymized(r)$passed,identical(extract_anon(r),r$data))
choices<-anonymize_options()
stopifnot(nrow(choices)==9,all(tapply(choices$is_default,choices$type,sum)==1),
 anonymize_options('regular')$method[anonymize_options('regular')$is_default]=='euclidean')
err(anonymize_options('unknown'))
set.seed(101);explicit_sts<-anonymize(x,type='regular',method='sts',k=3)
set.seed(101);native_sts<-anonymize_trajectories(x,k=3,distance='sts')
stopifnot(identical(explicit_sts,native_sts))
q<-list(longitudinal_task('change','change',variable='value',baseline=c(0,2),window=c(2,4)),
 longitudinal_task('slope','slope',variable='value'),
 longitudinal_task('change','dispersion',variable='value',baseline=c(0,2),window=c(2,4),options=list(summary='sd')))
z<-analyse_anon(r,q)
stopifnot(inherits(z,'la_anon_analysis'),all(is.na(z$answers$lower)),
 abs(z$answers$estimate[1]-3.5)<1e-12,
 abs(z$answers$estimate[3])<1e-12,
 z$protection$achieved_support>=3,!grepl('PRIVATE_',paste(capture.output(str(z)),collapse='')))
stopifnot(z$protection$method=='native_mdav_euclidean',z$protection$grouping=='complete curve values')
positive<-longitudinal_task('change','positive',variable='value',baseline=c(0,2),
 window=c(2,4),options=list(summary='fraction_above',threshold=0))
stopifnot(analyse_anon(r,positive)$answers$estimate==1)
err(anonymize(x,type='regular',confidence=.8))
err(anonymize(x,type='regular',control=list(distance='euclidean')))
err(anonymize(x,type='regular',time_width=2))
err(analyse_anon(r,longitudinal_task('mean',variable='other')))
err(analyse_anon(r,longitudinal_task('mean',variable='value',options=list(summary='fraction_above'))))
err(analyse_anon(r,longitudinal_task('mean',variable='value',options=list(unknown=1))))
one<-longitudinal_task('mean','one',variable='value',window=c(99,100))
empty<-analyse_anon(r,one)$answers
stopifnot(empty$eligible_units==0,is.na(empty$estimate),empty$status=='insufficient_observations')
bad<-r;bad$data$value[1]<-999;err(analyse_anon(bad,q))
# Native irregular means use exactly the released block extrema and eligibility.
data(long_irregular)
t<-longitudinal_task('mean','mean_signal',variable='signal1')
set.seed(102);m<-anonymize(long_irregular$data,type='irregular',k=4,tasks=t,
 control=list(feature_window=c(0,3)))
set.seed(102);mn<-anonymize_measurements(long_irregular$data,k=4,confidence=.8,
 method='farthest',features='temporal',tasks=t,feature_window=c(0,3),payload='complete')
stopifnot(identical(m,mn),identical(extract_anon(m),m))
zi<-analyse_anon(m,t);ni<-measurement_task_intervals(m)
stopifnot(identical(zi$answers$lower,ni$lower),identical(zi$answers$upper,ni$upper),
 zi$protection$units==nrow(long_irregular$data$subjects),all(is.na(zi$answers$estimate)))
err(analyse_anon(m,longitudinal_task('mean','undeclared',variable='signal1')))
err(anonymize(long_irregular$data,type='irregular',control=list(unknown=1)))
# Public event profiles retain the exact native protection and readout.
data(customer_histories)
event_queries<-list(repeat90=temporal_query(rep('purchase',2),c(0,90)),
 later=temporal_query('purchase',c(180,270)))
set.seed(103);e<-anonymize(customer_histories,type='events',breaks=seq(0,300,30),
 k=4,confidence=1,method='fixed',control=list(preserve=c('purchase','cancellation')))
set.seed(103);en<-anonymize_temporal_events(customer_histories,seq(0,300,30),
 k=4,confidence=1,partition='fixed',preserve=c('purchase','cancellation'))
stopifnot(identical(e,en),identical(extract_anon(e),e))
ze<-analyse_anon(e,event_queries);ne<-assess_temporal_release(e,event_queries)
stopifnot(identical(ze$answers$lower,ne$answers$lower),identical(ze$answers$upper,ne$answers$upper),
 ze$protection$achieved_support==audit_temporal_events(e)$minimum_support,
 ze$protection$knowledge_length==2,ze$protection$category_ceiling==1)
stopifnot(ze$protection$method==e$method,ze$protection$grouping=='fixed')
idx<-temporal_index(e,c('purchase','cancellation'))
stopifnot(identical(analyse_anon(idx,event_queries)$answers,ze$answers))
err(anonymize(customer_histories,type='events'))
err(anonymize(customer_histories,type='events',breaks=0:300,control=list(k=2)))
err(analyse_anon(list(release=e,audit=list()),event_queries))
comparison<-compare_anon(list(a=e,b=e),event_queries)
stopifnot(nrow(comparison)==4,all(comparison$achieved_support==ze$protection$achieved_support),
 all(comparison$interpretation=='recorded_cohort_identification'))
err(compare_anon(list(e,e),event_queries))
# Paired bounds and point statistics keep distinct interpretations.
data(temporal_repeated_overlaps)
i<-anonymize(temporal_repeated_overlaps,k=5,confidence=.8)
iq<-list(both=list(type='overlap',labels=c('A','B'),window=c(0,30),threshold=1))
stopifnot(identical(analyse_anon(i,iq)$answers$lower,evaluate_interval_product(i,iq)$answers$lower))
tab<-anonymize(data.frame(v=1:12),k=3)
stopifnot(abs(analyse_anon(tab)$answers$estimate-6.5)<1e-12)
invisible(capture.output(print(z)))
cat('Common workflow: native-product parity, typed analyses, actual protection, public-only boundary and explicit invalid controls verified.\n')
# A constructive reason for the value-based default: STS treats level shifts
# as zero distance. The attained support is reported alongside dispersion.
offsets<-c(-10,10,-9,9,-8,8,-7,7)
shifted<-la_data(data.frame(id=rep(paste0('u',1:8),each=4),time=rep(0:3,8),
 value=rep(0:3,8)+rep(offsets,each=4)))
level_sd<-longitudinal_task('mean','level_sd',variable='value',options=list(summary='sd'))
set.seed(701);levels<-anonymize(shifted,type='regular',k=2)
set.seed(701);slopes<-anonymize(shifted,type='regular',k=2,method='sts')
contrast<-compare_anon(list(values=levels,slopes=slopes),level_sd)
stopifnot(contrast$estimate[1]>9,contrast$estimate[2]==0,
 contrast$achieved_support[1]==2,contrast$achieved_support[2]==8,
 identical(contrast$method,c('native_mdav_euclidean','native_mdav_sts')))

# Declared-class routing is identical to the explicit route, including aliases.
set.seed(101);auto_regular<-anonymize(x,k=3)
set.seed(101);explicit_regular<-anonymize(x,type="regular",k=3)
stopifnot(identical(auto_regular,explicit_regular))
set.seed(102);auto_irregular<-anonymize(long_irregular$data,k=4,tasks=t,control=list(feature_window=c(0,3)))
set.seed(102);explicit_irregular<-anonymize(long_irregular$data,type="irregular",k=4,tasks=t,control=list(feature_window=c(0,3)))
stopifnot(identical(auto_irregular,explicit_irregular))
set.seed(103);auto_events<-anonymize(customer_histories,breaks=seq(0,300,30),k=4,confidence=1)
set.seed(103);explicit_events<-anonymize(customer_histories,type="events",breaks=seq(0,300,30),k=4,confidence=1)
stopifnot(identical(auto_events,explicit_events))
err(anonymize(la_data(x$data,"irregular"),k=3))
err(analyse_anon(list(release=auto_events,audit=list()),event_queries))
stopifnot(is.data.frame(anonymize_options()),nrow(anonymize_options())==9)
printed<-capture.output(print(analyse_anon(auto_events,event_queries)))
stopifnot(any(grepl("Width 0 means",printed,fixed=TRUE)))

# A saved block with an attained value exactly at the cutoff reserves one
# crossing; an all-equal block and a singleton have exact counts.
ids <- paste0("threshold_",seq_len(12))
roster <- data.frame(id=ids,stratum=rep(c("a","b","c"),each=4))
ep <- data.frame(id=ids,episode_id=ids,start=0,end=3)
change <- c(-1,0,1,2,0,0,0,0,2,NA,NA,NA)
observations <- data.frame(observation_id=paste0("obs",seq_len(24)),
  episode_id=rep(ids,2),variable="reading",time=rep(c(0,2),each=12),
  value=c(rep(0,12),change),status=ifelse(is.na(c(rep(0,12),change)),"missing","observed"))
history <- longitudinal_history(roster,ep,observations,
  dictionary=data.frame(variable="reading",kind="numeric",unit="points"),time_unit="days")
delta <- longitudinal_task("change","delta",variable="reading",baseline=c(0,1),window=c(1,3))
absent <- longitudinal_task("mean","absent",variable="reading",window=c(5,6))
contrast <- longitudinal_task("change","difference",variable="reading",baseline=c(0,1),
  window=c(1,3),contrast=c("a","b"))
public <- anonymize(history,k=4,confidence=1,tasks=list(delta,absent,contrast),
  control=list(strata="stratum"))
cutoffs <- c(2,-1,0,1,3)
crossings <- analyse_anon(public,thresholds=list(delta=cutoffs,absent=0))$answers
stopifnot(identical(crossings$threshold,c(cutoffs,0)),
  identical(crossings$task,c(rep("delta",5),"absent")),
  all(crossings$component=="fraction_at_or_above"),
  identical(crossings$eligible_units,c(rep(9L,5),0L)),
  isTRUE(all.equal(crossings$lower,c(2,9,6,2,0,NA)/9)),
  isTRUE(all.equal(crossings$upper,c(4,9,8,4,0,NA)/9)),
  crossings$status[6]=="no_eligible_units")
truth <- vapply(cutoffs,function(t) mean(change>=t,na.rm=TRUE),numeric(1))
stopifnot(all(truth>=crossings$lower[1:5]),all(truth<=crossings$upper[1:5]))
combined <- analyse_anon(public,queries=delta,thresholds=list(delta=1))$answers
stopifnot(is.na(combined$threshold[1]),combined$lower[2]==2/9,
  combined$lower[1]==analyse_anon(public,queries=delta)$answers$lower)
comparison <- compare_anon(list(first=public,second=public),thresholds=list(delta=2))
stopifnot(nrow(comparison)==2,all(comparison$lower==2/9))
for (bad in list(list(delta=Inf),list(delta=NA_real_),list(delta=c(0,0)),
                 list(delta="1"),list(typo=0),list(difference=1),list(1),list()))
  err(analyse_anon(public,thresholds=bad))
err(analyse_anon(r,queries=q,thresholds=list(change=1)))
# Earlier public objects may lack applied route metadata.
old <- public
old$parameters$category_routes <- NULL
stopifnot(identical(analyse_anon(old,thresholds=list(delta=cutoffs))$answers,crossings[1:5,]))
