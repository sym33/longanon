# Bounded local process parallelism only; no external services or CI.
root<-'validation/decision-study';tasks<-expand.grid(cell=1:6,index=1:108)
run<-function(i) {
 t<-tasks[i,];d<-file.path(root,'numeric-workers',sprintf('%02d-%03d',t$cell,t$index));log<-paste0(d,'.log');dir.create(dirname(log),showWarnings=FALSE,recursive=TRUE)
 status<-system2(file.path(R.home('bin'),'Rscript'),c(file.path(root,'run-numeric.R'),t$cell,t$index),stdout=log,stderr=log)
 data.frame(cell=t$cell,index=t$index,status=status,complete=file.exists(file.path(d,'COMPLETE.txt')))
}
# Freeze scripts before starting any confirmation outcome. Completed files are
# reused only in a resumed execution of precisely this locked implementation.
lock<-file.path(root,'numeric-lock.csv');files<-c('R/temporal-utility.R','R/decision-evaluation.R',file.path(root,c('PROTOCOL.md','helpers.R','run-numeric.R','run-local.R')))
hash<-data.frame(file=files,md5=unname(tools::md5sum(files)))
if(file.exists(lock)) {stopifnot(identical(read.csv(lock,stringsAsFactors=FALSE),hash))} else write.csv(hash,lock,row.names=FALSE)
statuses<-do.call(rbind,parallel::mclapply(seq_len(nrow(tasks)),run,mc.cores=4L,mc.preschedule=FALSE))
write.csv(statuses,file.path(root,'numeric-worker-status.csv'),row.names=FALSE)
if(any(statuses$status!=0|!statuses$complete)) stop('Worker failed; preserve evidence and inspect.')
for(field in c('values','risks','hidden','linkage','logs')) {
 d<-lapply(seq_len(nrow(tasks)),function(i) {t<-tasks[i,];p<-file.path(root,'numeric-workers',sprintf('%02d-%03d',t$cell,t$index),paste0(field,'.csv'));if(file.exists(p)) read.csv(p,stringsAsFactors=FALSE) else NULL})
 write.csv(do.call(rbind,d),file.path(root,paste0('numeric-',field,'.csv')),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(root,'numeric-session-info.txt'))
writeLines('648 distinct new numeric cohorts complete (48 development, 600 validation).',file.path(root,'NUMERIC-COMPLETE.txt'))
