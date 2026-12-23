# Deterministic cohort-level parallelism only; no within-cohort design changes.
root<-'validation/longitudinal-evaluation'
start<-Sys.time()
repeat {
 ready<-vapply(c('regular','irregular'),function(s) file.exists(file.path(root,paste0('development-',s),'COMPLETE.txt')),logical(1))
 if(all(ready)) break
 if(as.numeric(difftime(Sys.time(),start,units='mins'))>40) stop('Development did not finish; no validation model substitution.')
 Sys.sleep(2)
}
tasks<-expand.grid(scenario=c('regular','irregular'),cohort=1:64,stringsAsFactors=FALSE)
dir.create(file.path(root,'validation-workers'),showWarnings=FALSE)
run<-function(i) {
 s<-tasks$scenario[i];cohort<-tasks$cohort[i];name<-paste0(s,'-',sprintf('%03d',cohort))
 dest<-file.path(root,'validation-workers',name);log<-paste0(dest,'.log')
 status<-system2(file.path(R.home('bin'),'Rscript'),c('validation/longitudinal-evaluation/run-numeric.R',shQuote(dest),'64'),
  env=c(paste0('LE_SCENARIO=',s),paste0('LE_INDEX=',cohort+8),paste0('LE_MODEL_DIR=',file.path(root,paste0('development-',s)))),stdout=log,stderr=log)
 data.frame(scenario=s,cohort=cohort,status=status,complete=file.exists(file.path(dest,'COMPLETE.txt')))
}
results<-parallel::mclapply(seq_len(nrow(tasks)),run,mc.cores=4L,mc.preschedule=FALSE)
status<-do.call(rbind,results);write.csv(status,file.path(root,'parallel-worker-status.csv'),row.names=FALSE)
if(any(status$status!=0|!status$complete)) stop('Validation worker failed; retain all attempts and inspect logs.')
dest<-file.path(root,'numeric');dir.create(dest,showWarnings=FALSE)
dirs<-c(file.path(root,paste0('development-',c('regular','irregular'))),
 file.path(root,'validation-workers',paste0(tasks$scenario,'-',sprintf('%03d',tasks$cohort))))
for(field in c('logs','utility','analysis','risk','hidden','linkage','composition')) {
 data<-lapply(dirs,function(d) {
  path<-file.path(d,paste0(field,'.csv'))
  if(file.exists(path)) read.csv(path,stringsAsFactors=FALSE) else NULL
 });data<-Filter(Negate(is.null),data)
 if(length(data)) write.csv(do.call(rbind,data),file.path(dest,paste0(field,'.csv')),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(dest,'session-info.txt'))
writeLines('All 128 independent numeric validation cohorts completed; two 8-cohort development series retained; deterministic parallel cohort seeds.',file.path(dest,'COMPLETE.txt'))
