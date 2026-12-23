library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
make<-function(prefix) {
 ids<-paste0(prefix,1:9);subjects<-data.frame(id=ids,private_future_outcome=seq_along(ids))
 ep<-data.frame(id=ids[1:8],episode_id=paste0(ids[1:8],'_stay'),start=0,end=4)
 m<-do.call(rbind,lapply(1:8,function(i) {
  tt<-c(0,1,2,3,.5,1.5,3.5)
  data.frame(observation_id=paste0(ids[i],'_',1:7),episode_id=ep$episode_id[i],
   variable=c(rep('HR',4),rep('Cr',3)),time=tt,value=c(60+i+2*(0:3),1+i*.1+c(.1,.2,.3)),status='observed')
 }))
 clinical_history(subjects,ep,m,dictionary=data.frame(variable=c('HR','Cr'),kind='numeric',unit=c('bpm','mg/dL')),time_unit='hours')
}
a<-make('train');b<-make('test')
f<-clinical_forecast(a,b,'HR',origins=1,horizons=1,target_window=.1,predictors='Cr')
stopifnot(f$metrics$status=='evaluated',f$metrics$total_test_units==9,f$metrics$eligible_test_units==8,
 f$metrics$excluded_test_units==1,identical(f$predictions$original,f$predictions$candidate),
 !f$task$future_predictors,all(f$predictions$last_time<=f$predictions$origin))
# Changing future values or private future-outcome fields cannot change predictions.
c<-b;c$subjects$private_future_outcome<-999
c$measurements$value[c$measurements$time>1]<-c$measurements$value[c$measurements$time>1]+100
z<-clinical_forecast(a,c,'HR',1,1,.1,predictors='Cr')
stopifnot(identical(f$predictions$original,z$predictions$original),!identical(f$predictions$truth,z$predictions$truth))
err(clinical_forecast(a,a,'HR',1,1,.1))
c<-b;c$dictionary$unit[1]<-'other';err(clinical_forecast(a,c,'HR',1,1,.1))
# No eligible target remains a reported unsuccessful task, not a dropped row.
z<-clinical_forecast(a,b,'HR',1,10,.1)
stopifnot(z$metrics$status=='no_eligible_test_targets',z$metrics$eligible_test_units==0,is.na(z$metrics$original_rmse))
# Unequal numbers of episodes are scored equally per declared person.
c<-b;ep<-c$episodes[1,];ep$episode_id<-'extra';c$episodes<-rbind(c$episodes,ep)
m<-c$measurements[c$measurements$episode_id==b$episodes$episode_id[1],];m$episode_id<-'extra';m$observation_id<-paste0('extra_',m$observation_id);m$value<-m$value+3
c$measurements<-rbind(c$measurements,m)
z<-clinical_forecast(a,c,'HR',1,1,.1)
p<-z$predictions;expected<-sqrt(mean(vapply(split((p$truth-p$original)^2,p$id),mean,numeric(1))))
stopifnot(abs(z$metrics$original_rmse-expected)<1e-12)
# Legacy horizon-window fitting refuses unsupported test gaps by default.
d<-la_data(data.frame(id=rep(paste0('a',1:8),each=3),time=rep(0:2,8),value=1:24),'irregular')
r<-structure(list(data=d$data,type='irregular',method='identity',privacy=list(scope='unprotected'),parameters=list()),class='la_release')
t<-d;t$data$id<-paste0('test_',t$data$id);t$data$time[t$data$time==2]<-3
err(forecast_transport(d,r,t,horizons=1,origin=1,tolerance=.1))
z<-forecast_transport(d,r,t,horizons=1,origin=1,tolerance=.1,gap_support='allow')
stopifnot(all(z$gap_support$outside_fraction==1))
# Calibrated simulation preserves schedule semantics and isolates evaluator truth.
design<-calibrate_clinical_design(a,c('HR','Cr'))
set.seed(99);before<-.Random.seed
sim<-simulate_clinical_histories(design,n=12,seed=31,return_truth=TRUE)
stopifnot(identical(before,.Random.seed),nrow(sim$data$subjects)==12,
 identical(sim$data,simulate_clinical_histories(design,n=12,seed=31)$data),
 !('truth'%in%names(sim$data)),!('template_index'%in%names(sim$metadata)),
 all(sim$data$measurements$value[sim$data$measurements$status=='observed']>=0))
stopifnot(!any(sim$data$subjects$id%in%a$subjects$id),
 setequal(names(sim$truth$episodes),sim$data$episodes$episode_id),
 setequal(unlist(lapply(sim$truth$episodes,`[[`,'observation_id')),sim$data$measurements$observation_id))
other<-simulate_clinical_histories(design,n=12,seed=32)
stopifnot(!length(intersect(sim$data$subjects$id,other$data$subjects$id)))
cat('Shared clinical task, future-leakage counterexample, whole-unit denominators/weights, legacy gap guard and calibrated simulation passed.\n')
