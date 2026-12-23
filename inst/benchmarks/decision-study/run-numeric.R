source('validation/decision-study/helpers.R')
args<-commandArgs(trailingOnly=TRUE);cell_index<-as.integer(args[1]);index<-as.integer(args[2]);root<-'validation/decision-study'
cell<-ds_cells()[cell_index,];phase<-if(index<=8) 'development' else 'validation';cohort<-if(index<=8) index else index-8L
out<-file.path(root,'numeric-workers',sprintf('%02d-%03d',cell_index,index))
if(file.exists(file.path(out,'COMPLETE.txt'))) quit(status=0)
if(dir.exists(out)) stop('Refusing incomplete evidence overwrite.')
dir.create(out,recursive=TRUE);model<-ds_model(cell)
set.seed(6100000L+cell_index*10000L+index);member<-ds_generate(96,model,'m');aux<-ds_generate(128,model,'a');test<-ds_generate(128,model,'t')
scales<-le_scales(aux);gm<-vapply(le_parts(member),function(p) p$group[1],numeric(1));gn<-vapply(le_parts(test),function(p) p$group[1],numeric(1));ga<-vapply(le_parts(aux),function(p) p$group[1],numeric(1))
configs<-ds_configs();profiles<-ds_profiles();values<-risks<-hidden<-linkage<-logs<-list()
record<-function(config,module,expr) {
 start<-proc.time()[3];warnings<-character();z<-tryCatch(withCallingHandlers(force(expr),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
 bad<-inherits(z,'error');logs[[length(logs)+1L]]<<-data.frame(cell=cell$cell,phase=phase,cohort=cohort,config=config,module=module,status=if(bad) 'error' else if(length(warnings)) 'warning' else 'ok',message=if(bad) conditionMessage(z) else paste(warnings,collapse=';'),elapsed=unname(proc.time()[3]-start))
 if(bad) NULL else z
}
for(i in seq_len(nrow(configs))) {
 cfg<-configs[i,];meta<-data.frame(cell=cell$cell,phase=phase,cohort=cohort,config=cfg$config,method=cfg$method)
 set.seed(7100000L+cell_index*100000L+index*100L+i)
 r<-record(cfg$config,'release',le_release(member,model,cfg))
 if(is.null(r)) next
 fit<-record(cfg$config,'analysis',ds_analysis(r$draws));u<-record(cfg$config,'utility',ds_utility(r$draws,model,test))
 # Expected schema persists if a scientific fit is not estimable.
 if(is.null(fit)) fit<-setNames(rep(NA_real_,10),c('estimate','se','lower','upper','random_slope_variance','score','boundary','regular','failed_optimizer_attempts','unused'))
 v<-c(fit,u);values[[length(values)+1L]]<-cbind(meta,data.frame(metric=names(v),value=unname(v)))
 h<-record(cfg$config,'hidden',le_hidden(member,aux,r$draws))
 if(!is.null(h)) hidden[[length(hidden)+1L]]<-cbind(meta,h)
 caches<-record(cfg$config,'attack_features',lapply(list(member,test,aux),le_cache,reference=le_union(r$draws),compact=TRUE))
 if(!is.null(caches)) {
  for(j in seq_len(nrow(profiles))) {
   fs<-lapply(caches,le_features,profile=profiles[j,],scale=scales[1],derivative_scale=scales[2])
   for(geometry in c('level','shape')) {
    col<-if(geometry=='level') 1 else 3
    z<-le_risk(-fs[[1]][,col],-fs[[2]][,col],-fs[[3]][,col],gm,gn,ga,rep(FALSE,length(gm)),rep(FALSE,length(gn)))
    risks[[length(risks)+1L]]<-cbind(meta,profiles[j,],attack=geometry,as.data.frame(as.list(z)))
   }
  }
  if(!is.null(r$origins)) linkage[[length(linkage)+1L]]<-cbind(meta,as.data.frame(as.list(le_linkage(caches[[1]],8,'spread',scales[1],r$origins))))
 }
 rm(r,caches);invisible(gc())
}
for(field in c('values','risks','hidden','linkage','logs')) {v<-get(field);if(length(v)) write.csv(do.call(rbind,v),file.path(out,paste0(field,'.csv')),row.names=FALSE)}
writeLines('Completed attempted cohort; errors retained.',file.path(out,'COMPLETE.txt'))
