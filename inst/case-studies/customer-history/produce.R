# Producer deliberately receives no query definitions or source oracle.
args<-commandArgs(TRUE)
if(length(args)!=4L)stop('Use PRIVATE_SOURCE_RDS METHOD K NEW_OUTPUT_DIRECTORY.')
library(longanon)
method<-args[2];k<-as.integer(args[3]);out<-args[4]
stopifnot(method%in%c('recurrent','adaptive','mdav','fixed30'),k%in%c(5L,10L))
if(file.exists(out))stop('Output must be new.')
dir.create(out,recursive=TRUE);x<-readRDS(args[1]);start<-proc.time()[3]
set.seed(240001L+k+match(method,c('recurrent','adaptive','mdav','fixed30')))
row<-data.frame(method=method,k=k,L=2,C=1,status='not_run',reason='',seconds=NA_real_)
tryCatch({
 b<-if(method=='recurrent')anonymize_recurrent_events(x,0:300,k=k,L=2,
   confidence=1,max_patterns=100000,timeout=180,return_audit=TRUE) else
  anonymize_temporal_events(x,if(method=='fixed30')seq(0,300,30) else 0:300,
   k=k,L=2,confidence=1,preserve=c('purchase','cancellation'),
   partition=if(method=='fixed30')'fixed' else method,partition_support=k,
   suppression='local',max_patterns=100000,timeout=180,return_audit=TRUE)
 saveRDS(b,file.path(out,'PRIVATE-bundle.rds'));saveRDS(b$release,file.path(out,'release.rds'))
 row$status<-'produced'
},error=function(e){
 row$reason<<-conditionMessage(e)
 row$status<<-if(grepl('budget|time limit',row$reason))'resource_limit' else
  if(grepl('Preservation conflicts|Preserved activity|No admissible',row$reason))'infeasible_in_declared_family' else 'execution_error'
})
row$seconds<-unname(proc.time()[3]-start)
write.csv(row,file.path(out,'producer.csv'),row.names=FALSE);print(row)
if(row$status=='execution_error')quit(status=1L)
