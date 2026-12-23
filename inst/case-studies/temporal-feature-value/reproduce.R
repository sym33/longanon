# Fresh confirmation: Rscript reproduce.R NEW_DIRECTORY confirm
# Paired completion: Rscript reproduce.R NEW_DIRECTORY retrospective OLD_0.23_LONGITUDINAL_DIRECTORY
args<-commandArgs(TRUE)
if(length(args)<2L||length(args)>3L||file.exists(args[1])||!args[2]%in%c('confirm','retrospective'))
 stop('Use NEW_DIRECTORY confirm or NEW_DIRECTORY retrospective OLD_0.23_LONGITUDINAL_DIRECTORY.')
library(longanon);stopifnot(packageVersion('longanon')>='0.23.0')
oldbase<-if(args[2]=='retrospective') {
 if(length(args)!=3L)stop('Retrospective mode needs the preserved 0.23 longitudinal directory.')
 normalizePath(args[3],mustWork=TRUE)
} else NULL
base<-system.file('case-studies','frozen-validation',package='longanon')
source(file.path(base,'generate.R'));source(file.path(base,'queries.R'));source(file.path(base,'checks.R'))
source(system.file('case-studies','grouping-repair','queries.R',package='longanon'))
# Works from repository source before the new recipe is installed, and when installed.
script_arg<-commandArgs(FALSE)[startsWith(commandArgs(FALSE),'--file=')]
recipe<-dirname(normalizePath(sub('^--file=','',script_arg[1]),mustWork=TRUE))
dir.create(args[1],recursive=TRUE);out<-normalizePath(args[1]);mode<-args[2]
design<-if(mode=='retrospective')read.csv(file.path(oldbase,'design.csv')) else
 expand.grid(law=c('continuous','switch'),N=960L,replicate=1:4,stringsAsFactors=FALSE)
if(mode=='confirm')design$seed<-ifelse(design$law=='continuous',710000L,720000L)+design$replicate
design$sample<-mode;write.csv(design,file.path(out,'design.csv'),row.names=FALSE)
queries<-gr_queries();queryfile<-file.path(out,'queries.rds');saveRDS(queries,queryfile)
if(mode=='retrospective')stopifnot(identical(queries,readRDS(file.path(oldbase,'public/queries.rds'))))
run_cell<-function(i)tryCatch({
 d<-design[i,,drop=FALSE];id<-paste(d$law,d$N,d$replicate,sep='-')
 cell<-file.path(out,id);dir.create(cell);for(n in c('private','public','logs'))dir.create(file.path(cell,n))
 x<-if(mode=='retrospective')readRDS(file.path(oldbase,'private',paste0(id,'.rds')))$source else
  fv_source(d$N,d$law,d$seed)
 truth<-fv_truth(x,queries)
 if(mode=='retrospective') {
  original<-readRDS(file.path(oldbase,'private',paste0(id,'.rds')))
  stopifnot(identical(truth,original$truth))
 }
 saveRDS(list(source=x,truth=truth),file.path(cell,'private/source.rds'))
 records<-answers<-list();scalar_count<-0L
 for(grouping in c('endpoints','continuous')) {
  clock<-proc.time()[3];set.seed(830000L+10L*i+match(grouping,c('endpoints','continuous')))
  reused<-mode=='retrospective'&&grouping=='continuous'
  b<-if(reused)readRDS(file.path(oldbase,'private',paste0(id,'-continuous_range-bundle.rds'))) else
   anonymize_interval_profiles(x,k=5,confidence=.8,method='range',grouping=grouping,
     time_width=.1,duration_width=.1,return_audit=TRUE)
  check<-fv_source_check(x,b)
  candidate<-file.path(cell,'public',paste0(grouping,'.rds'));saveRDS(b$release,candidate)
  saveRDS(b,file.path(cell,'private',paste0(grouping,'-bundle.rds')))
  if(reused)stopifnot(identical(b$release,readRDS(file.path(oldbase,'public',paste0(id,'-continuous_range.rds')))))
  target<-file.path(cell,'public',paste0(grouping,'-answers.rds'))
  status<-system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(file.path(recipe,'public.R')),
   shQuote(candidate),shQuote(queryfile),shQuote(target)),
   env=paste0('R_LIBS=',shQuote(paste(.libPaths(),collapse=.Platform$path.sep))),
   stdout=file.path(cell,'logs',paste0(grouping,'.log')),stderr=file.path(cell,'logs',paste0(grouping,'-errors.log')))
  if(status!=0)stop('Public-only analyst failed.')
  result<-readRDS(target);stopifnot(fv_check_answers(x,b,truth,result))
  if(reused)stopifnot(identical(result,readRDS(file.path(oldbase,'public',paste0(id,'-continuous_range-answers.rds')))))
  scalar_count<-scalar_count+sum(result$units$eligible)
  a<-result$answers;a$original<-unname(truth$rates[a$query])
  a$covered<-a$lower<=a$original+1e-12&a$upper>=a$original-1e-12;stopifnot(all(a$covered))
  answers[[grouping]]<-data.frame(d[rep(1L,nrow(a)),,drop=FALSE],grouping=grouping,a,row.names=NULL)
  primary<-a$query%in%names(queries)[1:10];secondary<-startsWith(a$query,'new_')
  records[[grouping]]<-data.frame(d,grouping=grouping,status='verified',reused=reused,
   primary_width=mean(a$width[primary]),secondary_width=mean(a$width[secondary]),
   primary_useful=mean(a$width[primary]<=.10),minimum_support=unname(check['minimum_support']),
   maximum_sensitive=unname(check['maximum_sensitive']),signatures=unname(check['signatures']),
   envelope_checks=unname(check['envelope_checks']),public_only=TRUE,
   original_rows=nrow(x$intervals),retained_rows=nrow(b$release$intervals),elapsed=unname(proc.time()[3]-clock),row.names=NULL)
 }
 r<-do.call(rbind,records);a<-do.call(rbind,answers)
 write.csv(r,file.path(cell,'runs.csv'),row.names=FALSE);write.csv(a,file.path(cell,'answers.csv'),row.names=FALSE)
 writeLines(as.character(scalar_count),file.path(cell,'scalar-checks.txt'))
 cat(mode,id,'verified; primary gain',round(r$primary_width[1]-r$primary_width[2],5),
  '; secondary gain',round(r$secondary_width[1]-r$secondary_width[2],5),'\n');flush.console()
 list(runs=r,answers=a,scalar_count=scalar_count)
},error=function(e)list(error=data.frame(design[i,,drop=FALSE],reason=conditionMessage(e))))
# Independent cohort work; no shared candidate files or mutable output tables.
results<-parallel::mclapply(seq_len(nrow(design)),run_cell,mc.cores=2L,mc.set.seed=FALSE)
errors<-Filter(function(x)!is.null(x$error),results)
ok<-Filter(function(x)is.null(x$error),results)
if(length(ok)) {
 write.csv(do.call(rbind,lapply(ok,`[[`,'runs')),file.path(out,'runs.csv'),row.names=FALSE)
 write.csv(do.call(rbind,lapply(ok,`[[`,'answers')),file.path(out,'answers.csv'),row.names=FALSE)
 write.csv(data.frame(cohorts=length(ok),products=2L*length(ok),scalar_checks=sum(vapply(ok,`[[`,numeric(1),'scalar_count'))),
  file.path(out,'checks.csv'),row.names=FALSE)
}
if(length(errors))write.csv(do.call(rbind,lapply(errors,`[[`,'error')),file.path(out,'errors.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session-info.txt'))
if(length(errors))stop('All failures retained; inspect errors.csv. Do not interpret execution errors as utility outcomes.')
cat('Fixed feature comparison completed without method/weight/query retuning.\n')
