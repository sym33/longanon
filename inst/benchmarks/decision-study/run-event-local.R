root<-'validation/decision-study'
# Freeze before starting event confirmation, then wait for numeric CPU slots.
files<-c('R/temporal-utility.R','R/decision-evaluation.R',file.path(root,c('PROTOCOL.md','helpers.R','run-events.R','run-event-local.R')))
write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),file.path(root,'event-lock.csv'),row.names=FALSE)
while(!file.exists(file.path(root,'NUMERIC-COMPLETE.txt'))) Sys.sleep(2)
run<-function(index) {
 log<-file.path(root,'event-workers',sprintf('%03d.log',index));dir.create(dirname(log),showWarnings=FALSE,recursive=TRUE)
 status<-system2(file.path(R.home('bin'),'Rscript'),c(file.path(root,'run-events.R'),index),stdout=log,stderr=log)
 data.frame(index=index,status=status,complete=file.exists(file.path(root,'event-workers',sprintf('%03d',index),'COMPLETE.txt')))
}
s<-do.call(rbind,parallel::mclapply(1:108,run,mc.cores=4L,mc.preschedule=FALSE));write.csv(s,file.path(root,'event-worker-status.csv'),row.names=FALSE)
if(any(s$status!=0|!s$complete)) stop('Event worker failed; preserve evidence and inspect.')
for(field in c('values','risks','logs')) {
 d<-lapply(1:108,function(i) read.csv(file.path(root,'event-workers',sprintf('%03d',i),paste0(field,'.csv')),stringsAsFactors=FALSE))
 write.csv(do.call(rbind,d),file.path(root,paste0('event-',field,'.csv')),row.names=FALSE)
}
writeLines('108 distinct new event cohorts complete (8 development,100 validation).',file.path(root,'EVENTS-COMPLETE.txt'))
