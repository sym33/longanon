source('validation/decision-study/helpers.R')
index<-as.integer(commandArgs(trailingOnly=TRUE)[1]);root<-'validation/decision-study';out<-file.path(root,'event-workers',sprintf('%03d',index))
if(file.exists(file.path(out,'COMPLETE.txt'))) quit(status=0)
if(dir.exists(out)) stop('Refusing incomplete evidence overwrite.')
dir.create(out,recursive=TRUE);phase<-if(index<=8) 'development' else 'validation';cohort<-if(index<=8) index else index-8
set.seed(8100000L+index);member<-le_event_generate(48,'m');aux<-le_event_generate(96,'a');test<-le_event_generate(96,'t')
configs<-le_event_configs();configs<-configs[configs$config!='sdc_counts',];profiles<-expand.grid(q=c(2,4),spread=c('prefix','spread'),stringsAsFactors=FALSE)
logs<-values<-risks<-list()
record<-function(config,module,expr) {
 start<-proc.time()[3];w<-character();z<-tryCatch(withCallingHandlers(force(expr),warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')}),error=identity);bad<-inherits(z,'error')
 logs[[length(logs)+1L]]<<-data.frame(phase=phase,cohort=cohort,config=config,module=module,status=if(bad) 'error' else if(length(w)) 'warning' else 'ok',message=if(bad) conditionMessage(z) else paste(w,collapse=';'),elapsed=unname(proc.time()[3]-start))
 if(bad) NULL else z
}
for(i in seq_len(nrow(configs))) {
 cfg<-configs[i,];meta<-data.frame(phase=phase,cohort=cohort,config=cfg$config,method=cfg$method)
 set.seed(9100000L+index*100L+i);release<-record(cfg$config,'release',le_event_release(member,cfg));if(is.null(release)) next
 u<-record(cfg$config,'utility',{
  draws<-lapply(release$objects,function(x) {
   p<-core_progression(x)
   if(!is.null(x$exact_points)) {
    exact<-core_raw_progression(x$exact_points,x$subjects,2);untimed<-core_raw_progression(x$exact_points,x$subjects)
    p['two_year_definite']<-p['two_year_possible']<-exact;p['progression_definite']<-p['progression_possible']<-untimed
   }
   p
  });Reduce('+',draws)/length(draws)
 })
 if(!is.null(u)) values[[length(values)+1L]]<-cbind(meta,data.frame(metric=names(u),value=unname(u)))
 targets<-le_event_targets(release$objects)
 for(knowledge in c('order','coarse','exact')) {
  refs<-targets
  if(knowledge=='order') refs<-lapply(refs,function(t){t$rows<-lapply(t$rows,function(r){r$lower<-0;r$upper<-16;r});t})
  for(j in seq_len(nrow(profiles))) {
   p<-profiles[j,];fs<-record(cfg$config,paste0('attack_',knowledge,'_',j),lapply(list(member,test,aux),le_event_features,targets=refs,q=p$q,spread=p$spread,quantum=if(knowledge=='coarse') 1 else 0))
   if(is.null(fs)) next
   z<-le_risk(-fs[[1]][,1],-fs[[2]][,1],-fs[[3]][,1],member$subjects$group,test$subjects$group,aux$subjects$group,rep(FALSE,48),rep(FALSE,96))
   risks[[length(risks)+1L]]<-cbind(meta,knowledge=knowledge,p,as.data.frame(as.list(z)))
  }
 }
}
for(field in c('values','risks','logs')) {z<-get(field);if(length(z)) write.csv(do.call(rbind,z),file.path(out,paste0(field,'.csv')),row.names=FALSE)}
writeLines('Complete attempted event cohort; three paired knowledge classes.',file.path(out,'COMPLETE.txt'))
