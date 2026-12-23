.libPaths(c('tools/vendor/development-0.9.0-library','tools/vendor/library',.libPaths()))
library(longanon);source('validation/longitudinal-evaluation/helpers.R')
a<-commandArgs(trailingOnly=TRUE);dest<-if(length(a)) a[1] else 'validation/longitudinal-evaluation/numeric'
validation_n<-if(length(a)>1) as.integer(a[2]) else 64L
worker_index<-as.integer(Sys.getenv('LE_INDEX','0'));worker_scenario<-Sys.getenv('LE_SCENARIO','')
# Atomic cohort claims permit additional bounded local workers without repeated
# calculations or overlapping output writes. Existing complete cohorts are reused.
if(worker_index>0) {
 if(file.exists(file.path(dest,'COMPLETE.txt'))) quit(status=0L)
 claim<-paste0(dest,'.claim')
 if(!dir.create(claim,showWarnings=FALSE)) {
  start<-Sys.time()
  while(!file.exists(file.path(dest,'COMPLETE.txt'))) {
   if(as.numeric(difftime(Sys.time(),start,units='mins'))>45) stop('Claimed worker did not complete; retain its logs and inspect.')
   Sys.sleep(1)
  }
  quit(status=0L)
 }
}
if(dir.exists(dest)&&length(list.files(dest))) stop('Refusing evidence overwrite.')
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
logs<-utility<-analysis<-risk<-hidden<-linkage<-composition<-list();training<-list();models<-list();directions<-list()
configs<-le_configs();profiles<-le_profiles()
record<-function(scenario,phase,cohort,config,module,expr) {
 start<-proc.time()[3];warnings<-character()
 out<-tryCatch(withCallingHandlers(force(expr),warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
 failed<-inherits(out,'error')
 logs[[length(logs)+1L]]<<-data.frame(scenario=scenario,phase=phase,cohort=cohort,config=config,module=module,
  status=if(failed) 'error' else if(length(warnings)) 'warning' else 'ok',message=if(failed) conditionMessage(out) else paste(unique(warnings),collapse='; '),elapsed=unname(proc.time()[3]-start))
 if(failed) NULL else out
}
flush<-function() {
 for(n in c('logs','utility','analysis','risk','hidden','linkage','composition')) {
  x<-get(n);if(length(x)) write.csv(do.call(rbind,x),file.path(dest,paste0(n,'.csv')),row.names=FALSE)
 }
}
if(worker_index>0) {
 model_dir<-Sys.getenv('LE_MODEL_DIR');models<-readRDS(file.path(model_dir,'frozen-attack-models.rds'));directions<-readRDS(file.path(model_dir,'frozen-directions.rds'))
}
for(scenario in c('regular','irregular')) {
 if(nzchar(worker_scenario)&&scenario!=worker_scenario) next
 model<-le_model(scenario)
 for(index in if(worker_index>0) worker_index else seq_len(8L+validation_n)) {
  phase<-if(index<=4) 'attack_training' else if(index<=8) 'development' else 'validation'
  cohort<-if(index<=8) index else index-8L
  set.seed(1930000L+if(scenario=='regular') index else 10000L+index)
  member<-le_generate(96,model,'m');aux<-le_generate(256,model,'a');test<-le_generate(256,model,'t')
  scales<-le_scales(aux);rare_m<-le_rare(member,aux);rare_n<-le_rare(test,aux)
  gm<-vapply(le_parts(member),function(p) p$group[1],numeric(1));ga<-vapply(le_parts(aux),function(p) p$group[1],numeric(1));gn<-vapply(le_parts(test),function(p) p$group[1],numeric(1))
  this_release<-list()
  for(i in seq_len(nrow(configs))) {
   # Release previous configuration's large temporary prediction matrices.
   for(temporary in c('caches','fs','union')) if(exists(temporary,inherits=FALSE)) rm(list=temporary)
   invisible(gc())
   cfg<-configs[i,];meta<-data.frame(scenario=scenario,phase=phase,cohort=cohort,config=cfg$config,method=cfg$method)
   set.seed(2830000L+index*100L+i+if(scenario=='irregular') 10000L else 0L)
   r<-record(scenario,phase,cohort,cfg$config,'release',le_release(member,model,cfg));if(is.null(r)) next
   this_release[[cfg$config]]<-r
   u<-record(scenario,phase,cohort,cfg$config,'utility',le_utility(r$draws,model,test))
   if(!is.null(u)) utility[[length(utility)+1L]]<-cbind(meta,data.frame(metric=names(u),value=unname(u)))
   fit<-record(scenario,phase,cohort,cfg$config,'mixed_analysis',le_analysis(r$draws,96))
   if(!is.null(fit)) analysis[[length(analysis)+1L]]<-cbind(meta,as.data.frame(as.list(fit)))
   h<-record(scenario,phase,cohort,cfg$config,'hidden_inference',le_hidden(member,aux,r$draws))
   if(!is.null(h)) hidden[[length(hidden)+1L]]<-cbind(meta,h)
   union<-le_union(r$draws)
   caches<-record(scenario,phase,cohort,cfg$config,'attack_features',lapply(list(member,test,aux),le_cache,reference=union,compact=TRUE))
   if(is.null(caches)) next
   for(j in seq_len(nrow(profiles))) {
    if(j%%4L==1L) invisible(gc())
    p<-profiles[j,];key<-paste(scenario,cfg$config,j,sep='/')
    fs<-lapply(caches,le_features,profile=p,scale=scales[1],derivative_scale=scales[2])
    if(phase=='attack_training') {
     # Keep calibration separate from classifier training. Independent original
     # test people are allowed as labelled nonmembers in DEVELOPMENT only.
     if(p$q %in% c(4,8)) training[[key]]<-rbind(training[[key]],data.frame(member=c(rep(1,nrow(fs[[1]])),rep(0,nrow(fs[[2]]))),rbind(fs[[1]],fs[[2]])))
     for(geometry in c('level','shape')) {
      col<-if(geometry=='level') 1L else 3L
      z<-le_risk(-fs[[1]][,col],-fs[[2]][,col],-fs[[3]][,col],gm,gn,ga,rare_m,rare_n)
      dk<-paste(key,geometry,sep='/');directions[[dk]]<-c(directions[[dk]],z['auc'])
     }
     next
    }
    for(geometry in c('level','shape','learned')) {
     if(geometry=='learned'&&!p$q %in% c(4,8)) next
     if(geometry=='learned') {
      fit<-models[[key]];if(is.null(fit)) stop('Unfrozen learned attack.')
      scores<-le_score_sets(fit,fs);direction<-1
     } else {
      col<-if(geometry=='level') 1L else 3L
      scores<-lapply(fs,function(f) -f[,col]);direction<-if(mean(directions[[paste(key,geometry,sep='/')]])>=.5) 1 else -1
     }
     z<-le_risk(scores[[1]],scores[[2]],scores[[3]],gm,gn,ga,rare_m,rare_n,direction)
     risk[[length(risk)+1L]]<-cbind(meta,p,attack=geometry,as.data.frame(as.list(z)))
    }
   }
   # The same public-stratum linkage calculation, without allocating unused
   # cross-stratum matrices or computing an unused extra feature vector.
   if(!is.null(r$origins)) for(q in c(4,8)) for(spread in c('prefix','spread')) {
    z<-le_linkage(caches[[1]],q,spread,scales[1],r$origins)
    linkage[[length(linkage)+1L]]<-cbind(meta,q=q,spread=spread,as.data.frame(as.list(z)))
   }
   if(worker_index>0) {
    # A validation worker evaluates ONE cohort. Frozen models of a completed
    # configuration will never be used again in this process; release them.
    obsolete<-names(models)[startsWith(names(models),paste0(scenario,'/',cfg$config,'/'))]
    models[obsolete]<-NULL
    if(exists('fit',inherits=FALSE)) rm(fit)
    invisible(gc())
   }
  }
  # Attack training uses the first four cohorts only; strength selection uses
  # the next four, then 64 fresh validation cohorts. No within-validation fitting.
  if(index==4L) {
   for(key in names(training)[startsWith(names(training),paste0(scenario,'/'))]) {
    tr<-training[[key]];models[[key]]<-fit_temporal_attack(tr[-1],tr$member,trees=150,seed=901)
    training[[key]]<-NULL
   }
   saveRDS(models,file.path(dest,'frozen-attack-models.rds'));saveRDS(directions,file.path(dest,'frozen-directions.rds'))
  }
  # Multiple releases: overlap of true origin groups for k4 and k8. This is a
  # conditional origin-intersection diagnostic, not unobserved group linkage.
  for(method in c('sts','sdc')) {
   aa<-this_release[[paste0(method,'_k4')]];bb<-this_release[[paste0(method,'_k8')]]
   if(is.null(aa)||is.null(bb)) next
   ids<-unique(member$id)
   candidates<-function(origins,id) unique(unlist(Filter(function(s) id %in% s,origins)))
   sizes<-t(vapply(ids,function(id) {
    a<-candidates(aa$origins,id);b<-candidates(bb$origins,id)
    c(first=length(a),combined=length(intersect(a,b)))
   },numeric(2)))
   composition[[length(composition)+1L]]<-data.frame(scenario=scenario,phase=phase,cohort=cohort,method=method,
    first_candidates=mean(sizes[,1]),combined_candidates=mean(sizes[,2]),
    first_uniform=mean(1/sizes[,1]),combined_uniform=mean(1/sizes[,2]),
    scope='Conditional on correct origin-group association; not unconditional reidentification')
  }
  flush();message(scenario,' ',phase,' ',cohort,' complete')
 }
}
writeLines(capture.output(sessionInfo()),file.path(dest,'session-info.txt'))
writeLines('Completed all independent cohorts; synthetic draw unions and all failures retained.',file.path(dest,'COMPLETE.txt'))
