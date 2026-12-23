.libPaths(c('tools/vendor/development-0.9.0-library','tools/vendor/library',.libPaths()))
library(longanon);source('validation/longitudinal-evaluation/helpers.R');source('validation/longitudinal-evaluation/event-helpers.R')
a<-commandArgs(trailingOnly=TRUE);dest<-if(length(a)) a[1] else 'validation/longitudinal-evaluation/events';nv<-if(length(a)>1) as.integer(a[2]) else 64L
if(dir.exists(dest)&&length(list.files(dest))) stop('Refusing evidence overwrite.')
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
logs<-utility<-analysis<-risk<-hidden<-list();train<-models<-list();configs<-le_event_configs()
profiles<-expand.grid(q=c(2,4),spread=c('prefix','spread'),quantum=c(0,1),stringsAsFactors=FALSE)
record<-function(phase,cohort,config,module,expr) {
 start<-proc.time()[3];warnings<-character()
 z<-tryCatch(withCallingHandlers(force(expr),warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
 bad<-inherits(z,'error')
 logs[[length(logs)+1L]]<<-data.frame(phase=phase,cohort=cohort,config=config,module=module,status=if(bad) 'error' else if(length(warnings)) 'warning' else 'ok',message=if(bad) conditionMessage(z) else paste(unique(warnings),collapse='; '),elapsed=unname(proc.time()[3]-start))
 if(bad) NULL else z
}
flush<-function() for(n in c('logs','utility','analysis','risk','hidden')) {x<-get(n);if(length(x)) write.csv(do.call(rbind,x),file.path(dest,paste0(n,'.csv')),row.names=FALSE)}
for(index in seq_len(8L+nv)) {
 phase<-if(index<=4) 'attack_training' else if(index<=8) 'development' else 'validation';cohort<-if(index<=8) index else index-8
 set.seed(3710000L+index);member<-le_event_generate(48,'m');aux<-le_event_generate(96,'a');test<-le_event_generate(96,'t')
 gm<-member$subjects$group;ga<-aux$subjects$group;gn<-test$subjects$group
 count<-function(x) as.numeric(table(factor(x$events$id,levels=x$subjects$id)))
 cutoff<-quantile(count(aux),.9);rare_m<-count(member)>cutoff;rare_n<-count(test)>cutoff
 for(i in seq_len(nrow(configs))) {
  cfg<-configs[i,];meta<-data.frame(phase=phase,cohort=cohort,config=cfg$config,method=cfg$method)
  set.seed(4810000L+index*100+i)
  r<-record(phase,cohort,cfg$config,'release',le_event_release(member,cfg));if(is.null(r)) next
  if(!is.null(r$counts)) {
   d<-r$counts;d$id<-paste0('r',seq_len(nrow(d)));d$exposure<-16
   fit<-record(phase,cohort,cfg$config,'count_analysis',analyse_event_rates(d))
   if(!is.null(fit)) analysis[[length(analysis)+1L]]<-cbind(meta,data.frame(metric='count_log_rate',value=unname(fit['estimate'])))
   next
  }
  z<-record(phase,cohort,cfg$config,'utility',le_event_utility(r$objects))
  if(!is.null(z)) utility[[length(utility)+1L]]<-cbind(meta,data.frame(metric=names(z),value=unname(z)))
  z<-record(phase,cohort,cfg$config,'scientific_analysis',{
   v<-lapply(r$objects,le_event_analysis)
   for(draw in seq_along(v)) if(!is.null(attr(v[[draw]],'first_passage_error'))) {
    logs[[length(logs)+1L]]<<-data.frame(phase=phase,cohort=cohort,config=cfg$config,module=paste0('first_passage_draw_',draw),status='error',message=attr(v[[draw]],'first_passage_error'),elapsed=0)
   }
   Reduce('+',v)/length(v)
  })
  if(!is.null(z)) analysis[[length(analysis)+1L]]<-cbind(meta,data.frame(metric=names(z),value=unname(z)))
  z<-record(phase,cohort,cfg$config,'attribute_inference',le_event_inference(member,aux,r$objects))
  if(!is.null(z)) hidden[[length(hidden)+1L]]<-cbind(meta,as.data.frame(as.list(z)))
  targets<-le_event_targets(r$objects)
  for(j in seq_len(nrow(profiles))) {
   p<-profiles[j,];key<-paste(cfg$config,j,sep='/')
   fs<-record(phase,cohort,cfg$config,paste0('attack_features_',j),lapply(list(member,test,aux),le_event_features,targets=targets,q=p$q,spread=p$spread,quantum=p$quantum))
   if(is.null(fs)) next
   if(phase=='attack_training') {
    train[[key]]<-rbind(train[[key]],data.frame(member=c(rep(1,nrow(fs[[1]])),rep(0,nrow(fs[[2]]))),rbind(fs[[1]],fs[[2]])))
    next
   }
   for(attack in c('distance','learned')) {
    scores<-if(attack=='distance') lapply(fs,function(f) -f[,1]) else lapply(fs,function(f) score_temporal_attack(models[[key]],f))
    z<-le_risk(scores[[1]],scores[[2]],scores[[3]],gm,gn,ga,rare_m,rare_n)
    risk[[length(risk)+1L]]<-cbind(meta,p,attack=attack,as.data.frame(as.list(z)))
   }
  }
 }
 if(index==4) {
  for(key in names(train)) {tr<-train[[key]];models[[key]]<-fit_temporal_attack(tr[-1],tr$member,trees=150,seed=902)}
  train<-list();saveRDS(models,file.path(dest,'frozen-attack-models.rds'))
 }
 flush();message('events ',phase,' ',cohort,' complete')
}
writeLines(capture.output(sessionInfo()),file.path(dest,'session-info.txt'));writeLines('All attempted cohorts recorded; no invented event-history outputs for sdcMicro count reference.',file.path(dest,'COMPLETE.txt'))
