args<-commandArgs(TRUE)
if(!length(args)||length(args)>2L||file.exists(args[1]))stop('Use longitudinal.R NEW_DIRECTORY [smoke].')
library(longanon);stopifnot(packageVersion('longanon')>='0.23.0',requireNamespace('sdcMicro',quietly=TRUE))
base<-system.file('case-studies','frozen-validation',package='longanon')
source(file.path(base,'generate.R'));source(file.path(base,'queries.R'));source(file.path(base,'checks.R'))
recipe<-system.file('case-studies','grouping-repair',package='longanon');source(file.path(recipe,'queries.R'))
dir.create(args[1],recursive=TRUE);out<-normalizePath(args[1]);for(d in c('public','private','logs'))dir.create(file.path(out,d))
smoke<-length(args)==2L&&args[2]=='smoke'
design<-if(smoke)data.frame(law=c('continuous','switch'),N=40L,replicate=1L) else
 expand.grid(law=c('continuous','switch'),N=c(240L,960L),replicate=1:4,stringsAsFactors=FALSE)
design$seed<-if(smoke)690000L+seq_len(nrow(design)) else
 ifelse(design$law=='continuous',610000L,620000L)+ifelse(design$N==960,1000L,0L)+design$replicate
write.csv(design,file.path(out,'design.csv'),row.names=FALSE)
queries<-gr_queries();saveRDS(queries,file.path(out,'public','queries.rds'));runs<-answers<-list()
for(i in seq_len(nrow(design))) {
 d<-design[i,];x<-fv_source(d$N,d$law,d$seed);truth<-fv_truth(x,queries)
 id<-paste(d$law,d$N,d$replicate,sep='-');saveRDS(list(source=x,truth=truth),file.path(out,'private',paste0(id,'.rds')))
 for(method in c('binary_enriched','endpoint_mdav','endpoint_enriched','continuous_range')) {
  key<-paste(id,method,sep='-');set.seed(730000L+i);clock<-proc.time()[3]
  row<-data.frame(d,method=method,status='execution_error',reason='',width=NA_real_,heldout_width=NA_real_,
   primary_useful=NA_real_,heldout_useful=NA_real_,minimum_support=NA_real_,maximum_sensitive=NA_real_,
   source_checks=FALSE,public_only=FALSE,elapsed=NA_real_)
  tryCatch({
   b<-switch(method,
    binary_enriched=anonymize_interval_envelopes(x,k=5,confidence=.8,method='mdav',return_audit=TRUE),
    endpoint_mdav=anonymize_intervals(x,k=5,confidence=.8,method='mdav',return_audit=TRUE),
    endpoint_enriched=anonymize_interval_profiles(x,k=5,confidence=.8,method='mdav',grouping='endpoints',return_audit=TRUE),
    continuous_range=anonymize(x,k=5,confidence=.8,return_audit=TRUE))
   check<-fv_source_check(x,b);file<-file.path(out,'public',paste0(key,'.rds'));saveRDS(b$release,file)
   saveRDS(b,file.path(out,'private',paste0(key,'-bundle.rds')))
   target<-file.path(out,'public',paste0(key,'-answers.rds'))
   status<-system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(file.path(recipe,'public.R')),
    shQuote(file),shQuote(file.path(out,'public','queries.rds')),shQuote(target)),
    env=paste0('R_LIBS=',shQuote(paste(.libPaths(),collapse=.Platform$path.sep))),
    stdout=file.path(out,'logs',paste0(key,'.log')),stderr=file.path(out,'logs',paste0(key,'-errors.log')))
   if(status!=0)stop('Source-free analyst failed.')
   a<-readRDS(target);stopifnot(fv_check_answers(x,b,truth,a));a<-a$answers
   primary<-a$query%in%names(queries)[1:10];heldout<-startsWith(a$query,'new_')
   a$original<-unname(truth$rates[a$query]);a$covered<-a$lower<=a$original+1e-12&a$upper>=a$original-1e-12
   stopifnot(all(a$covered));answers[[key]]<-data.frame(d,method=method,a)
   row$width<-mean(a$width[primary]);row$heldout_width<-mean(a$width[heldout])
   row$primary_useful<-mean(a$width[primary]<=.10);row$heldout_useful<-mean(a$width[heldout]<=.10)
   row$minimum_support<-check['minimum_support'];row$maximum_sensitive<-check['maximum_sensitive']
   row$source_checks<-row$public_only<-TRUE;row$status<-'verified'
  },error=function(e){row$reason<<-conditionMessage(e)})
  row$elapsed<-unname(proc.time()[3]-clock);runs[[key]]<-row
  write.csv(do.call(rbind,runs),file.path(out,'runs.csv'),row.names=FALSE)
  if(length(answers))write.csv(do.call(rbind,answers),file.path(out,'answers.csv'),row.names=FALSE)
  cat(key,row$status,'primary',round(row$width,4),'new',round(row$heldout_width,4),round(row$elapsed,1),'seconds',row$reason,'\n');flush.console()
 }
}
writeLines(capture.output(sessionInfo()),file.path(out,'session-info.txt'))
if(any(vapply(runs,function(r)r$status!='verified',logical(1))))stop('Retained failures; inspect before interpretation.')
