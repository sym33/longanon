source('validation/decision-study/helpers.R');source('R/decision-evaluation.R')
root<-'validation/decision-study';dest<-file.path(root,'results');dir.create(dest,showWarnings=FALSE)
stopifnot(file.exists(file.path(root,'NUMERIC-COMPLETE.txt')),file.exists(file.path(root,'EVENTS-COMPLETE.txt')))
read<-function(name) read.csv(file.path(root,paste0(name,'.csv')),stringsAsFactors=FALSE)
finite_mean<-function(v) if(any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_
N<-read('numeric-values');risk<-read('numeric-risks');hidden<-read('numeric-hidden');logs<-read('numeric-logs');cfgs<-ds_configs()
get<-function(d,metric) {z<-d$value[d$metric==metric];if(length(z)==1) z else NA_real_}
# One record per declared cohort/configuration, including absent/failed outputs.
rows<-list();metrics<-list();at<-0L
for(cell in ds_cells()$cell) for(phase in c('development','validation')) for(cohort in seq_len(if(phase=='development') 8L else 100L)) {
 all<-N[N$cell==cell&N$phase==phase&N$cohort==cohort,];original<-all[all$config=='original',]
 for(config in cfgs$config) {
  d<-all[all$config==config,];v<-function(m) get(d,m);ref<-function(m) get(original,m)
  valid<-is.finite(v('estimate'))&&isTRUE(v('regular')==1)
  vnames<-paste0('variogram_',1:6);a<-vapply(vnames,v,numeric(1));b<-vapply(vnames,ref,numeric(1));ok<-is.finite(a)&is.finite(b)
  derived<-c(coverage=as.numeric(valid&&is.finite(v('lower'))&&is.finite(v('upper'))&&v('lower')<=.35&&v('upper')>=.35),
    analysis_failure=as.numeric(!valid),effect_change=if(valid) abs(v('estimate')-ref('estimate')) else NA_real_,
    variance_change=if(valid) abs(v('random_slope_variance')-ref('random_slope_variance'))/max(ref('random_slope_variance'),1e-8) else NA_real_,
    dependence_change=if(any(ok)) sqrt(sum((a[ok]-b[ok])^2)/max(sum(b[ok]^2),1e-8)) else NA_real_,
    count_change=abs(v('mean_observations')-ref('mean_observations'))/max(ref('mean_observations'),1),
    end_change=abs(v('early_end_fraction')-ref('early_end_fraction')))
  h<-hidden[hidden$cell==cell&hidden$phase==phase&hidden$cohort==cohort&hidden$config==config,]
  for(task in c('middle','future_short','future_long')) {
   z<-h[h$task==task,];derived[paste0('hidden_',task)]<-if(nrow(z)==1&&z$eligible>0&&z$baseline_rmse>0) z$improvement/z$baseline_rmse else NA_real_
  }
  rr<-risk[risk$cell==cell&risk$phase==phase&risk$cohort==cohort&risk$config==config,]
  if(nrow(rr)) for(i in seq_len(nrow(rr))) {
   key<-paste(rr$q[i],rr$spread[i],rr$quantum[i],rr$attack[i],sep='_');derived[paste0('tpr_',key)]<-rr$tpr[i];derived[paste0('fpr_',key)]<-rr$fpr[i]
  }
  meta<-data.frame(cell=cell,phase=phase,cohort=cohort,config=config,method=cfgs$method[match(config,cfgs$config)])
  at<-at+1L;metrics[[at]]<-cbind(meta,data.frame(metric=names(derived),value=unname(derived)))
  rows[[at]]<-cbind(meta,estimate=v('estimate'),variance=v('random_slope_variance'),forecast=v('forecast.rmse'),valid=valid,variogram_bins=sum(ok),as.data.frame(as.list(derived[1:7])))
 }
}
D<-do.call(rbind,metrics);wide<-do.call(rbind,rows)
write.csv(D,file.path(dest,'numeric-cohort-metrics.csv'),row.names=FALSE);write.csv(wide,file.path(dest,'numeric-cohorts.csv'),row.names=FALSE)
make_req<-function(d,task,event=FALSE) {
 names<-unique(d$metric);selected<-names[grepl('^(tpr_|fpr_)',names)]
 if(event) selected<-c(selected,task) else selected<-c(selected,'hidden_middle','hidden_future_short','hidden_future_long','effect_change','coverage','analysis_failure',switch(task,heterogeneity=c('variance_change','dependence_change'),observation_process=c('count_change','end_change'),character()))
 req<-data.frame(metric=selected,limit=.20,direction='le',kind='mean',family=selected,lower_bound=0,upper_bound=Inf)
 req$family[grepl('^tpr_',selected)]<-'membership';req$family[grepl('^fpr_',selected)]<-'calibration'
 req$upper_bound[grepl('^(tpr_|fpr_)',selected)]<-1
 req$limit[grepl('^fpr_',selected)]<-.10
 req$lower_bound[grepl('^hidden_',selected)]<--Inf;req$upper_bound[grepl('^hidden_',selected)]<-1
 req$limit[selected=='effect_change']<-.05;req$limit[selected=='coverage']<-.85;req$direction[selected=='coverage']<-'ge'
 req$kind[selected %in% c('coverage','analysis_failure')]<-'proportion';req$upper_bound[selected %in% c('coverage','analysis_failure')]<-1
 req$limit[selected=='analysis_failure']<-.05;req$limit[selected %in% c('count_change','end_change')]<-.10
 if(event) req$limit[selected==task]<-if(task=='timed30') .30 else .15
 req
}
combine_status<-function(s) if(any(s=='failed')) 'failed' else if(length(s)&&all(s=='met')) 'met' else 'inconclusive'
assess<-function(d,requirements) assess_longitudinal_requirements(d[c('cohort','metric','value')],requirements,max_missing=.05)
checks<-summaries<-list();a<-0L
for(cell in ds_cells()$cell) for(config in cfgs$config) for(task in c('mean_effect','heterogeneity','observation_process')) {
 d<-D[D$cell==cell&D$config==config&D$phase=='validation',];req<-make_req(d,task);z<-assess(d,req)
 a<-a+1L;checks[[a]]<-cbind(cell=cell,config=config,task=task,z)
 summaries[[a]]<-data.frame(cell=cell,config=config,method=cfgs$method[match(config,cfgs$config)],task=task,status=combine_status(z$status),met=sum(z$status=='met'),failed=sum(z$status=='failed'),inconclusive=sum(z$status=='inconclusive'))
}
checks<-do.call(rbind,checks);summary<-do.call(rbind,summaries)
write.csv(checks,file.path(dest,'numeric-requirement-checks.csv'),row.names=FALSE);write.csv(summary,file.path(dest,'numeric-decisions.csv'),row.names=FALSE)
# The development-only choices are not allowed to inspect validation metrics.
choose<-function(D,summary,cell,task,family,knowledge=NULL) {
 configs<-switch(family,rowwise='rowwise_k4',vector=paste0('sdc_k',c(2,4,8)),temporal=paste0('sts_k',c(2,4,8)),synthesis='flex_b20')
 candidates<-list()
 for(config in configs) {
  d<-D[D$cell==cell&D$config==config&D$phase=='development',];req<-make_req(d,task)
  ok<-vapply(seq_len(nrow(req)),function(i) {v<-d$value[d$metric==req$metric[i]];m<-finite_mean(v);if(sum(is.finite(v))<8||!is.finite(m)) FALSE else if(req$direction[i]=='le') m<=req$limit[i] else m>=req$limit[i]},logical(1))
  if(all(ok)) {
   loss_names<-switch(task,mean_effect='effect_change',heterogeneity=c('variance_change','dependence_change'),observation_process=c('count_change','end_change'))
   loss<-sum(vapply(loss_names,function(m) finite_mean(d$value[d$metric==m]),numeric(1)))
   tpr<-max(vapply(unique(d$metric[grepl('^tpr_',d$metric)]),function(m) finite_mean(d$value[d$metric==m]),numeric(1)))
   candidates[[length(candidates)+1L]]<-data.frame(config=config,loss=loss,tpr=tpr)
  }
 }
 base<-data.frame(cell=cell,task=task,family=family)
 if(!length(candidates)) return(cbind(base,config=NA_character_,status='no_development_candidate'))
 c<-do.call(rbind,candidates);best<-c[c$loss<=min(c$loss)+1e-12,];best<-best[order(best$tpr,best$config)[1],]
 v<-summary[summary$cell==cell&summary$task==task&summary$config==best$config,];stopifnot(nrow(v)==1)
 cbind(base,config=best$config,status=v$status)
}
choices<-do.call(rbind,lapply(ds_cells()$cell,function(cell) do.call(rbind,lapply(c('mean_effect','heterogeneity','observation_process'),function(task) do.call(rbind,lapply(c('rowwise','vector','temporal','synthesis'),function(family) choose(D,summary,cell,task,family)))))))
write.csv(choices,file.path(dest,'numeric-development-choices.csv'),row.names=FALSE)
# Raw summaries include original calibration and fitted-value denominators.
aggregate_data<-aggregate(cbind(estimate,variance,forecast,coverage,analysis_failure,effect_change,variance_change,dependence_change,count_change,end_change)~cell+phase+config,wide,finite_mean,na.action=na.pass)
write.csv(aggregate_data,file.path(dest,'numeric-summary.csv'),row.names=FALSE)
# Event outputs: exact points remain exact; generalized histories retain bounds.
E<-read('event-values');erisk<-read('event-risks');ecfg<-le_event_configs();ecfg<-ecfg[ecfg$config!='sdc_counts',]
emetrics<-elist<-list();at<-0L
for(phase in c('development','validation')) for(cohort in seq_len(if(phase=='development') 8 else 100)) {
 all<-E[E$phase==phase&E$cohort==cohort,];original<-all[all$config=='original',]
 for(config in ecfg$config) {
  d<-all[all$config==config,];v<-function(m) get(d,m);ref<-function(m) get(original,m)
  untimed<-max(abs(v('progression_definite')-ref('progression_definite')),abs(v('progression_possible')-ref('progression_definite')))
  timed<-max(abs(v('two_year_definite')-ref('two_year_definite')),abs(v('two_year_possible')-ref('two_year_definite')))
  for(knowledge in c('order','coarse','exact')) {
   r<-erisk[erisk$phase==phase&erisk$cohort==cohort&erisk$config==config&erisk$knowledge==knowledge,]
   derived<-c(untimed=untimed,timed15=timed,timed30=timed)
   for(i in seq_len(nrow(r))) {key<-paste(r$q[i],r$spread[i],sep='_');derived[paste0('tpr_',key)]<-r$tpr[i];derived[paste0('fpr_',key)]<-r$fpr[i]}
   meta<-data.frame(phase=phase,cohort=cohort,config=config,method=ecfg$method[match(config,ecfg$config)],knowledge=knowledge)
   at<-at+1L;emetrics[[at]]<-cbind(meta,data.frame(metric=names(derived),value=unname(derived)))
   elist[[at]]<-cbind(meta,untimed=untimed,timed=timed,events=v('events'),original_events=ref('events'))
  }
 }
}
ED<-do.call(rbind,emetrics);ewide<-do.call(rbind,elist)
write.csv(ED,file.path(dest,'event-cohort-metrics.csv'),row.names=FALSE);write.csv(ewide,file.path(dest,'event-cohorts.csv'),row.names=FALSE)

# Reporting control: does the released progression beat reporting no progression?
# This does not alter primary requirements or development choice rules.
null_rows<-list();at<-0L
for(config in ecfg$config) for(task in c('untimed','timed')) {
 d<-ewide[ewide$phase=='validation'&ewide$knowledge=='exact'&ewide$config==config,]
 original<-E[E$phase=='validation'&E$config=='original'&E$metric==if(task=='untimed') 'progression_definite' else 'two_year_definite',c('cohort','value')]
 d<-merge(d,original,by='cohort');gain<-d$value-d[[task]];ok<-is.finite(gain);n<-sum(ok)
 m<-finite_mean(gain);radius<-if(n>1) qt(.975,n-1)*sd(gain[ok])/sqrt(n) else NA_real_
 at<-at+1L;null_rows[[at]]<-data.frame(config=config,task=task,cohorts=n,
  no_release_error=finite_mean(d$value),release_error=finite_mean(d[[task]]),
  improvement=m,lower=m-radius,upper=m+radius,
  incremental_utility=if(!is.finite(radius)) 'inconclusive' else if(m-radius>0) 'better_than_no_release' else if(m+radius<0) 'worse_than_no_release' else 'not_demonstrated')
}
write.csv(do.call(rbind,null_rows),file.path(dest,'event-no-release-utility.csv'),row.names=FALSE)

echecks<-esummaries<-list();a<-0L
for(config in ecfg$config) for(knowledge in c('order','coarse','exact')) for(task in c('untimed','timed15','timed30')) {
 d<-ED[ED$config==config&ED$knowledge==knowledge&ED$phase=='validation',];z<-assess(d,make_req(d,task,TRUE))
 a<-a+1L;echecks[[a]]<-cbind(config=config,knowledge=knowledge,task=task,z)
 esummaries[[a]]<-data.frame(config=config,method=ecfg$method[match(config,ecfg$config)],knowledge=knowledge,task=task,status=combine_status(z$status),met=sum(z$status=='met'),failed=sum(z$status=='failed'),inconclusive=sum(z$status=='inconclusive'))
}
echecks<-do.call(rbind,echecks);esummary<-do.call(rbind,esummaries)
write.csv(echecks,file.path(dest,'event-requirement-checks.csv'),row.names=FALSE);write.csv(esummary,file.path(dest,'event-decisions.csv'),row.names=FALSE)
echoices<-list();a<-0L
for(knowledge in c('order','coarse','exact')) for(task in c('untimed','timed15','timed30')) for(family in c('lda','tlkc_relative','tlkc_sequence','flex')) {
 candidates<-ecfg$config[ecfg$method==family];valid<-list()
 for(config in candidates) {
  d<-ED[ED$config==config&ED$knowledge==knowledge&ED$phase=='development',];req<-make_req(d,task,TRUE)
  ok<-vapply(seq_len(nrow(req)),function(i) {v<-d$value[d$metric==req$metric[i]];sum(is.finite(v))==8&&finite_mean(v)<=req$limit[i]},logical(1))
  if(all(ok)) valid[[length(valid)+1L]]<-data.frame(config=config,loss=finite_mean(d$value[d$metric==task]),tpr=max(vapply(unique(d$metric[grepl('^tpr_',d$metric)]),function(m) finite_mean(d$value[d$metric==m]),numeric(1))))
 }
 a<-a+1L;base<-data.frame(knowledge=knowledge,task=task,family=family)
 if(!length(valid)) echoices[[a]]<-cbind(base,config=NA_character_,status='no_development_candidate') else {
  v<-do.call(rbind,valid);best<-v[order(v$loss,v$tpr,v$config)[1],]
  result<-esummary[esummary$config==best$config&esummary$knowledge==knowledge&esummary$task==task,]
  echoices[[a]]<-cbind(base,config=best$config,status=result$status)
 }
}
write.csv(do.call(rbind,echoices),file.path(dest,'event-development-choices.csv'),row.names=FALSE)
# Direct paired changes in event-knowledge attack risk, with cohort MC intervals.
profilemeans<-aggregate(tpr~phase+config+knowledge+q+spread,erisk,mean)
write.csv(profilemeans,file.path(dest,'event-attack-means.csv'),row.names=FALSE)
max_numeric<-aggregate(tpr~cell+phase+config+q+spread+quantum+attack,risk,mean)
write.csv(max_numeric,file.path(dest,'numeric-attack-means.csv'),row.names=FALSE)
# Switching claims require a demonstrated alternative, not merely a failed baseline.
switching<-list();a<-0L
for(cell in ds_cells()$cell) for(task in c('mean_effect','heterogeneity','observation_process')) {
 c<-choices[choices$cell==cell&choices$task==task,]
 v<-c$status[c$family=='vector'];t<-c$status[c$family=='temporal'];r<-c$status[c$family=='rowwise']
 baseline<-checks[checks$cell==cell&checks$config=='original'&checks$task==task&checks$metric %in% c('coverage','analysis_failure'),]
 vector_all<-summary$status[summary$cell==cell&summary$task==task&summary$method=='sdc']
 row_all<-summary$status[summary$cell==cell&summary$task==task&summary$method=='rowwise']
 tested_simpler_failed<-length(vector_all)==3&&all(vector_all=='failed')&&length(row_all)==1&&row_all=='failed'
 finding<-if(any(baseline$status=='failed')) 'original_analysis_fails_requirement' else if(!all(baseline$status=='met')) 'original_analysis_calibration_unresolved' else if(r=='met') 'rowwise_meets_declared_suite' else if(v=='met') 'person_vector_suffices_for_declared_suite' else if(tested_simpler_failed&&t=='met') 'switch_supported_among_tested_configs' else 'no_switch_demonstrated'

 a<-a+1L;switching[[a]]<-data.frame(cell=cell,task=task,rowwise=r,vector=v,temporal=t,finding=finding)
}
write.csv(do.call(rbind,switching),file.path(dest,'switching-evidence.csv'),row.names=FALSE)
for(scope in c('numeric','event')) {
 l<-read(paste0(scope,'-logs'));write.csv(l[l$status=='error',],file.path(dest,paste0(scope,'-errors.csv')),row.names=FALSE)
 write.csv(aggregate(elapsed~module+status,l,sum),file.path(dest,paste0(scope,'-runtime.csv')),row.names=FALSE)
}
for(lock in c('numeric-lock.csv','event-lock.csv')) {
 hash<-read.csv(file.path(root,lock),stringsAsFactors=FALSE);stopifnot(identical(hash$md5,unname(tools::md5sum(hash$file))))
}
writeLines('All 756 distinct new cohorts and attempted denominators retained; requirements evaluated without forced recommendations.',file.path(dest,'COMPLETE.txt'))
cat('Decision study summary complete.\n')
