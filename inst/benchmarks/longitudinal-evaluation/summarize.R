root<-'validation/longitudinal-evaluation';dest<-file.path(root,'results')
dir.create(dest,showWarnings=FALSE)
for(s in c('numeric','events')) if(!file.exists(file.path(root,s,'COMPLETE.txt'))) stop(paste('Incomplete',s,'study; no final summary.'))
read<-function(scope,name) read.csv(file.path(root,scope,paste0(name,'.csv')),stringsAsFactors=FALSE)
meanfinite<-function(v) if(any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_
upper<-function(v,delta) {
 v<-v[is.finite(v)];if(length(v)<2) return(NA_real_)
 if(sd(v)==0) return(1)
 min(1,mean(v)+qt(1-delta,length(v)-1)*sd(v)/sqrt(length(v)))
}
ci<-function(v) {
 v<-v[is.finite(v)];if(!length(v)) return(c(mean=NA,lower=NA,upper=NA,n=0))
 if(length(v)<2) return(c(mean=mean(v),lower=NA,upper=NA,n=length(v)))
 se<-sd(v)/sqrt(length(v));c(mean=mean(v),lower=mean(v)-qt(.975,length(v)-1)*se,upper=mean(v)+qt(.975,length(v)-1)*se,n=length(v))
}
risk_summary<-function(r,scope) {
 keys<-interaction(r[c('phase','config',if(scope=='numeric') 'scenario')],drop=TRUE)
 do.call(rbind,lapply(split(r,keys),function(d) {
  groups<-split(d,interaction(d[c('q','spread','quantum','attack')],drop=TRUE))
  delta<-.05/if(scope=='numeric') 360 else 96
  groupmean<-function(field) vapply(groups,function(z) meanfinite(z[[field]]),numeric(1))
  maximum<-function(v) if(any(is.finite(v))) max(v[is.finite(v)]) else NA_real_
  strongest<-which.max(groupmean('tpr'))
  out<-data.frame(phase=d$phase[1],config=d$config[1],method=d$method[1],cohorts=length(unique(d$cohort)),
   attack_settings=length(groups),tpr_attack=names(groups)[strongest],
   fpr_at_max_tpr=unname(groupmean('fpr')[strongest]),auc_at_max_tpr=unname(groupmean('auc')[strongest]),max_tpr=maximum(groupmean('tpr')),max_fpr=maximum(groupmean('fpr')),
   max_auc=maximum(groupmean('auc')),rare_evaluable_cohorts=min(vapply(groups,function(z) sum(is.finite(z$rare_tpr)),integer(1))),max_rare_tpr=maximum(groupmean('rare_tpr')),max_rare_fpr=maximum(groupmean('rare_fpr')),
   risk_upper=maximum(vapply(groups,function(z) upper(z$tpr,delta),numeric(1))),
   fpr_upper=maximum(vapply(groups,function(z) upper(z$fpr,delta),numeric(1))))
  if(scope=='numeric') out$scenario<-d$scenario[1]
  out
 }))
}
numrisk<-risk_summary(read('numeric','risk'),'numeric');eventrisk<-risk_summary(read('events','risk'),'events')
write.csv(numrisk,file.path(dest,'numeric-risk.csv'),row.names=FALSE);write.csv(eventrisk,file.path(dest,'event-risk.csv'),row.names=FALSE)
a<-read('numeric','analysis');configs<-unique(read('numeric','logs')[c('scenario','phase','config')]);summaries<-list()
for(i in seq_len(nrow(configs))) {
 key<-configs[i,];d<-a[a$scenario==key$scenario&a$phase==key$phase&a$config==key$config,]
 if(key$phase=='attack_training') next
 attempts<-if(key$phase=='validation') 64L else 4L
 valid<-is.finite(d$estimate);intervals<-valid&is.finite(d$lower)&is.finite(d$upper)
 out<-cbind(key,data.frame(attempted=attempts,estimates=sum(valid),intervals=sum(intervals),
  effect_bias=meanfinite(d$estimate-.35),effect_rmse=sqrt(meanfinite((d$estimate-.35)^2)),
  coverage_conditional=meanfinite(as.numeric(d$lower[intervals]<=.35&d$upper[intervals]>=.35)),
  coverage_all_attempts=sum(d$lower[intervals]<=.35&d$upper[intervals]>=.35)/attempts,
  empirical_sd=if(sum(valid)>1) sd(d$estimate[valid]) else NA_real_,
  model_failure_fraction=1-sum(valid)/attempts,interval_failure_fraction=1-sum(intervals)/attempts,
  mean_interval_width=meanfinite(d$upper-d$lower),mean_reported_se=meanfinite(d$se),mean_random_slope_variance=meanfinite(d$random_slope_variance),
  component_variance_rmse=sqrt(meanfinite((d$random_slope_variance-.45^2)^2))))
 summaries[[length(summaries)+1L]]<-out
}
ns<-do.call(rbind,summaries);nr<-merge(ns,numrisk,by=c('scenario','phase','config'),all.x=TRUE)
nr$variance_distortion_rmse<-NA_real_
for(i in seq_len(nrow(nr))) {
 k<-nr[i,];d<-merge(a[a$scenario==k$scenario&a$phase==k$phase&a$config==k$config,],
  a[a$scenario==k$scenario&a$phase==k$phase&a$config=='original',],by='cohort',suffixes=c('','_ref'))
 nr$variance_distortion_rmse[i]<-sqrt(meanfinite((d$random_slope_variance-d$random_slope_variance_ref)^2))
}
write.csv(nr,file.path(dest,'numeric-summary.csv'),row.names=FALSE)
u<-read('numeric','utility');uu<-u[u$phase!='attack_training',]
ut<-aggregate(value~scenario+phase+config+metric,uu,function(v) meanfinite(v),na.action=na.pass)
write.csv(ut,file.path(dest,'numeric-utility.csv'),row.names=FALSE)
# Primary paired differences preserve the independently generated cohort unit.
pairs<-list()
for(scenario in c('regular','irregular')) for(config in setdiff(unique(a$config),'original')) for(ref in c('original','sdc_k4','flex_b5')) {
 if(config==ref) next
 d<-merge(a[a$scenario==scenario&a$phase=='validation'&a$config==config,],
  a[a$scenario==scenario&a$phase=='validation'&a$config==ref,],by='cohort',suffixes=c('','_ref'))
 for(metric in c('effect_squared_error','random_slope_squared_error')) {
  delta<-if(metric=='effect_squared_error') (d$estimate-.35)^2-(d$estimate_ref-.35)^2 else
   (d$random_slope_variance-.45^2)^2-(d$random_slope_variance_ref-.45^2)^2
  delta[is.finite(delta)&abs(delta)<1e-12]<-0 # numerical equality is not a scientific difference
  z<-ci(delta);pairs[[length(pairs)+1L]]<-data.frame(scenario=scenario,config=config,reference=ref,metric=metric,
   attempted_pairs=64,valid_pairs=z['n'],mean_difference=z['mean'],lower=z['lower'],upper=z['upper'])
 }
}
write.csv(do.call(rbind,pairs),file.path(dest,'numeric-paired-differences.csv'),row.names=FALSE)
selection<-list()
for(scenario in c('regular','irregular')) for(method in c('sts','sdc','flex')) for(budget in c(.1,.2,.3)) {
 d<-nr[nr$scenario==scenario&nr$phase=='development'&nr$method==method&nr$cohorts==4&nr$estimates==4&nr$max_tpr<=budget,]
 base<-data.frame(scenario=scenario,method=method,budget=budget)
 if(!nrow(d)) row<-cbind(base,config=NA,validation_rmse=NA,validation_tpr=NA,risk_upper=NA,fpr_upper=NA,status='no_feasible_development_config') else {
  bestset<-d[d$effect_rmse<=min(d$effect_rmse)+1e-12,];best<-bestset[order(bestset$max_tpr,bestset$config)[1],];v<-nr[nr$scenario==scenario&nr$phase=='validation'&nr$config==best$config,]
  status<-if(nrow(v)!=1||v$cohorts!=64||v$estimates!=64) 'incomplete_or_failed' else if(v$fpr_upper>.10) 'calibration_unresolved' else if(v$risk_upper>budget) 'risk_budget_unconfirmed' else 'validated_attack_budget'
  row<-cbind(base,config=best$config,validation_rmse=v$effect_rmse,validation_tpr=v$max_tpr,risk_upper=v$risk_upper,fpr_upper=v$fpr_upper,status=status)
 }
 selection[[length(selection)+1L]]<-row
}
write.csv(do.call(rbind,selection),file.path(dest,'numeric-risk-budget-selection.csv'),row.names=FALSE)
# Event point estimates and retained-log intervals remain distinct.
eu<-read('events','utility');ea<-read('events','analysis')
ea$metric[ea$metric=='count_log_rate.estimate']<-'count_log_rate'
write.csv(aggregate(value~phase+config+metric,ea,meanfinite,na.action=na.pass),file.path(dest,'event-scientific-estimates.csv'),row.names=FALSE)
es<-aggregate(value~phase+config+method+metric,eu[eu$phase!='attack_training',],meanfinite,na.action=na.pass)
write.csv(es,file.path(dest,'event-utility.csv'),row.names=FALSE)
first<-list()
for(config in unique(ea$config)) {
 est<-ea[ea$phase=='validation'&ea$config==config&ea$metric=='first_passage_estimate',]
 finite<-is.finite(est$value)
 lo<-ea[ea$phase=='validation'&ea$config==config&ea$metric=='first_passage_lower',c('cohort','value')]
 hi<-ea[ea$phase=='validation'&ea$config==config&ea$metric=='first_passage_upper',c('cohort','value')]
 intervals<-merge(lo,hi,by='cohort',suffixes=c('_lower','_upper'))
 coverage<-if(config=='original'&&nrow(intervals)) meanfinite(as.numeric(intervals$value_lower<=log(1.5)&intervals$value_upper>=log(1.5))) else NA_real_
 first[[length(first)+1L]]<-data.frame(config=config,attempted=64,estimable=sum(finite),
  coverage=coverage,log_hazard_bias=meanfinite(est$value-log(1.5)),rmse=sqrt(meanfinite((est$value-log(1.5))^2)),
  interval_status=if(config=='flex_linked') 'linked_pooling_not_supported; averaged_raw_intervals_not_endorsed' else if(startsWith(config,'lda')||startsWith(config,'tlkc')) 'not_identified_from_retained_generalized_log' else if(config=='sdc_counts') 'no_event_history' else 'exact_original_endpoint_reference')
}
write.csv(do.call(rbind,first),file.path(dest,'event-first-passage.csv'),row.names=FALSE)
# Event selection based on ORIGINAL exact timed progression, not interval midpoint.
ev<-unique(eu[eu$phase!='attack_training',c('phase','cohort','config','method')]);errors<-list()
for(i in seq_len(nrow(ev))) {
 k<-ev[i,];get<-function(config,metric) eu$value[eu$phase==k$phase&eu$cohort==k$cohort&eu$config==config&eu$metric==metric]
 truth<-get('original','exact_two_year_progression');lo<-get(k$config,'two_year_definite');hi<-get(k$config,'two_year_possible')
 # Exact-time outputs retain their actual precision. Do not penalise original
 # or linked synthesis by imposing the LDA input's one-year coding on them.
 exact<-get(k$config,'exact_two_year_progression')
 if(length(exact)==1&&is.finite(exact)) lo<-hi<-exact
 if(length(truth)==1&&length(lo)==1&&length(hi)==1) errors[[length(errors)+1L]]<-cbind(k,worst_error=max(abs(lo-truth),abs(hi-truth)),lower=lo,upper=hi,truth=truth)
}
ee<-do.call(rbind,errors);write.csv(ee,file.path(dest,'event-progression-cohorts.csv'),row.names=FALSE)
eavg<-aggregate(worst_error~phase+config+method,ee,meanfinite)
esummary<-merge(eavg,eventrisk,by=c('phase','config','method'),all=TRUE);write.csv(esummary,file.path(dest,'event-summary.csv'),row.names=FALSE)
echoices<-list()
for(method in c('lda','tlkc_relative')) for(budget in c(.1,.2,.3)) {
 d<-esummary[esummary$phase=='development'&esummary$method==method&esummary$cohorts==4&esummary$max_tpr<=budget,]
 base<-data.frame(method=method,budget=budget)
 if(!nrow(d)) row<-cbind(base,config=NA,validation_error=NA,validation_tpr=NA,risk_upper=NA,status='no_feasible_development_config') else {
  best<-d[order(d$worst_error,d$max_tpr,d$config)[1],];v<-esummary[esummary$phase=='validation'&esummary$config==best$config,]
  status<-if(nrow(v)!=1||v$cohorts!=64) 'incomplete_or_failed' else if(v$fpr_upper>.1) 'calibration_unresolved' else if(v$risk_upper>budget) 'risk_budget_unconfirmed' else 'validated_attack_budget'
  row<-cbind(base,config=best$config,validation_error=v$worst_error,validation_tpr=v$max_tpr,risk_upper=v$risk_upper,status=status)
 }
 echoices[[length(echoices)+1L]]<-row
}
write.csv(do.call(rbind,echoices),file.path(dest,'event-risk-budget-selection.csv'),row.names=FALSE)
# Additional risk dimensions and actual-time dependence: descriptive summaries,
# preserving cohort units and explicit missing provenance for synthetic outputs.
for(field in c('hidden','linkage','composition')) {
 d<-read('numeric',field);d<-d[d$phase!='attack_training',]
 group<-switch(field,hidden=c('scenario','phase','config','method','task'),
  linkage=c('scenario','phase','config','method','q','spread'),
  composition=c('scenario','phase','method','scope'))
 values<-setdiff(names(d),c(group,'cohort'))
 values<-values[vapply(d[values],is.numeric,logical(1))]
 out<-aggregate(d[values],d[group],meanfinite)
 write.csv(out,file.path(dest,paste0('numeric-',field,'.csv')),row.names=FALSE)
}
vr<-u[u$phase!='attack_training'&grepl('^variogram_[1-6]$',u$metric),]
ref<-vr[vr$config=='original',c('scenario','phase','cohort','metric','value')]
names(ref)[names(ref)=='value']<-'original_value'
vd<-merge(vr,ref,by=c('scenario','phase','cohort','metric'))
vd$squared_difference<-(vd$value-vd$original_value)^2
vd<-aggregate(squared_difference~scenario+phase+cohort+config,vd,meanfinite,na.action=na.pass)
vd$variogram_rmse<-sqrt(vd$squared_difference)
write.csv(aggregate(variogram_rmse~scenario+phase+config,vd,meanfinite,na.action=na.pass),
 file.path(dest,'numeric-dependence-distortion.csv'),row.names=FALSE)

# Failure counts are not erased by downstream summaries.
for(scope in c('numeric','events')) {
 logs<-read(scope,'logs');write.csv(aggregate(elapsed~module+status,logs,sum),file.path(dest,paste0(scope,'-runtime-status.csv')),row.names=FALSE)
 errors<-logs[logs$status=='error',];write.csv(errors,file.path(dest,paste0(scope,'-errors.csv')),row.names=FALSE)
}
writeLines('Summary complete: all independent validation cohorts and attempted denominators retained.',file.path(dest,'COMPLETE.txt'))
cat('Extended comparison summaries written.\n')
