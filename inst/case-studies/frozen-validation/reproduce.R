args<-commandArgs(trailingOnly=TRUE)
if(!length(args)||length(args)%%2)stop('Use --output NEW --mode smoke|main --allow-contrib yes.')
opt<-as.list(args[seq(2,length(args),2)]);names(opt)<-sub('^--','',args[seq(1,length(args),2)])
if(anyDuplicated(names(opt))||any(!names(opt)%in%c('output','mode','allow-contrib'))||
 is.null(opt$output)||file.exists(opt$output)||!opt$mode%in%c('smoke','main')||
 !identical(opt[['allow-contrib']],'yes'))stop('Declare new output, fixed mode and explicit contrib opt-in.')
library(longanon);stopifnot(as.character(packageVersion('longanon'))=='0.22.0',requireNamespace('sdcMicro',quietly=TRUE))
module<-Sys.getenv('LONGANON_OPENDP_PATH');if(!nzchar(module))stop('Set actual OpenDP module path.')
base<-system.file('case-studies','frozen-validation',package='longanon')
source(file.path(base,'generate.R'));source(file.path(base,'queries.R'));source(file.path(base,'checks.R'))
dir.create(opt$output,recursive=TRUE);out<-normalizePath(opt$output)
for(d in c('public','private','logs'))dir.create(file.path(out,d))
queries<-fv_queries();query_file<-file.path(out,'public','queries.rds');saveRDS(queries,query_file)
design<-if(opt$mode=='main')expand.grid(law=c('continuous','switch'),N=c(240L,960L),replicate=1:6,stringsAsFactors=FALSE) else
 data.frame(law=c('continuous','switch'),N=40L,replicate=1L)
design$seed<-if(opt$mode=='main')ifelse(design$law=='continuous',510000L,520000L)+
 ifelse(design$N==960,1000L,0L)+design$replicate else 590000L+seq_len(nrow(design))
write.csv(design,file.path(out,'design.csv'),row.names=FALSE)
runs<-answers<-diversity<-profiles<-list();backends<-list()
feature<-function(scores) {
 active<-which(apply(scores,2,stats::sd)>0);v<-scores
 if(length(active))v[,active]<-as.matrix(sdcMicro::microaggregation(as.data.frame(scores[,active,drop=FALSE]),aggr=5,method='mdav')$mx)
 key<-apply(v,1,function(z)paste(as.integer(serialize(as.numeric(z),NULL,version=2)),collapse=','))
 minimum<-min(table(key));stopifnot(minimum>=5,max(abs(colMeans(v)-colMeans(scores)))<1e-12)
 v<-v[sample.int(nrow(v)),,drop=FALSE];rownames(v)<-NULL
 list(kind='feature_means',values=v,minimum_support=minimum,
  contract='Known-predicate complete-feature signature only; no C, whole interval-profile or DP guarantee')
}
dp<-function(scores) {
 Q<-ncol(scores);N<-nrow(scores)
 jobs<-lapply(seq_len(Q),function(j)list(sum=sum(scores[,j]),diameter=1,public_n=N,epsilon=1/Q))
 raw<-getFromNamespace('la_opendp_integer','longanon')(jobs,1,Sys.which('python3'),module,TRUE)
 list(kind='dp_counts',queries=colnames(scores),value=raw$queries$value/N,
  radius=(raw$queries$scale*log(2*Q/.05)+1)/N,public_n=N,
  contract=list(epsilon=1,checked_epsilon=raw$checked_epsilon,delta=0,contrib=TRUE,
   relation='Whole-unit replacement at fixed public N',components=raw$queries,
   backend=raw$opendp_version,composition='Basic composition over all known binary predicates'))
}
worker<-function(r,key) {
 file<-file.path(out,'public',paste0(key,'.rds'));saveRDS(r,file)
 target<-file.path(out,'public',paste0(key,'-analysis'))
 status<-system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(file.path(base,'public.R')),
  shQuote(file),shQuote(query_file),shQuote(target)),
  env=paste0('R_LIBS=',shQuote(paste(.libPaths(),collapse=.Platform$path.sep))),
  stdout=file.path(out,'logs',paste0(key,'.log')),stderr=file.path(out,'logs',paste0(key,'-errors.log')))
 if(status!=0)stop('Public-only analyst failed.')
 readRDS(file.path(target,'answers.rds'))
}
for(cell in seq_len(nrow(design))) {
 def<-design[cell,];id<-paste(def$law,def$N,def$replicate,sep='-')
 x<-fv_source(def$N,def$law,def$seed);truth<-fv_truth(x,queries)
 saveRDS(list(source=x,truth=truth,seed=def$seed),file.path(out,'private',paste0(id,'-source.rds')))
 for(pair in list(c('AB_total3','AB_total4.5'),c('ABC_total2','ABC_total3.5'))) {
  disagreement<-mean(truth$indicator[,pair[1]]!=truth$indicator[,pair[2]])
  diversity[[length(diversity)+1L]]<-data.frame(law=def$law,N=def$N,replicate=def$replicate,
   first=pair[1],second=pair[2],unit_disagreement=disagreement,
   first_rate=truth$rates[pair[1]],second_rate=truth$rates[pair[2]],adequate=disagreement>=.05)
 }
 bundles<-list();parent_errors<-list()
 for(method in c('endpoint_mdav','full_enriched','compact_synopsis','feature_mdav','dp_single','dp_workload')) {
  key<-paste(id,method,sep='-');start<-proc.time()[3]
  row<-data.frame(law=def$law,N=def$N,replicate=def$replicate,seed=def$seed,method=method,
   status='execution_error',reason='',primary_queries=0,primary_width=NA_real_,primary_useful=NA_real_,
   timing_fraction_width=NA_real_,timing_mean_width=NA_real_,minimum_support=NA_real_,maximum_sensitive=NA_real_,
   original_rows=nrow(x$intervals),retained_rows=NA_real_,bytes=NA_real_,object_bytes=NA_real_,
   coverage=NA_real_,mean_nonconstant_rate=mean(truth$rates[1:10]>.05&truth$rates[1:10]<.95),
   public_only=FALSE,source_checked=FALSE,uncertainty='deterministic_identification',elapsed=NA_real_)
  tryCatch({
   bundle<-NULL;r<-NULL;risk<-NULL
   if(method%in%c('endpoint_mdav','full_enriched')) {
    bundle<-if(method=='endpoint_mdav')anonymize_intervals(x,k=5,confidence=.8,method='mdav',return_audit=TRUE) else
     anonymize_interval_envelopes(x,k=5,confidence=.8,method='mdav',return_audit=TRUE)
    risk<-fv_source_check(x,bundle);r<-bundle$release;bundles[[method]]<-bundle
    saveRDS(bundle,file.path(out,'private',paste0(key,'-bundle.rds')))
    row$retained_rows<-nrow(r$intervals)
   } else if(method=='compact_synopsis') {
    if(is.null(bundles$full_enriched))stop('Parent enriched release unavailable; no compact product.')
    bundle<-bundles$full_enriched;r<-interval_synopsis(bundle$release)
    risk<-fv_signature_audit(r)
   } else if(method=='feature_mdav') {
    r<-feature(truth$indicator);row$minimum_support<-r$minimum_support
    row$uncertainty<-'exact_known_predicate_mean_distinct_signature_contract'
   } else {
    scores<-if(method=='dp_single')truth$indicator[,1,drop=FALSE] else truth$indicator
    r<-dp(scores);backends[[key]]<-r$contract
    row$uncertainty<-'joint_95pct_mechanism_error_confidence_not_population_CI'
   }
   if(!is.null(risk)){row$minimum_support<-risk['minimum_support'];row$maximum_sensitive<-risk['maximum_sensitive']}
   result<-worker(r,key);a<-result$answers
   expected<-truth$rates[match(a$query,names(truth$rates))]
   covered<-a$lower<=expected+1e-12&a$upper>=expected-1e-12
   if(!method%in%c('dp_single','dp_workload'))stopifnot(all(covered))
   if(!is.null(bundle))stopifnot(fv_check_answers(x,bundle,truth,result))
   if(method=='full_enriched')profiles[[id]]<-result
   if(method=='compact_synopsis') {
    f<-profiles[[id]]$answers
    stopifnot(all(f$lower>=a$lower-1e-12),all(f$upper<=a$upper+1e-12))
   }
   primary<-a$query%in%names(queries)[1:10];control<-!primary
   row$primary_queries<-sum(primary);row$primary_width<-mean(a$width[primary])
   row$primary_useful<-mean(a$width[primary]<=.10)
   if(any(control)) {
    row$timing_fraction_width<-mean(a$width[control])
    row$timing_mean_width<-if(any(is.finite(a$mean_upper[control])))mean(a$mean_upper[control]-a$mean_lower[control],na.rm=TRUE) else NA_real_
   }
   row$coverage<-mean(covered);row$bytes<-file.info(file.path(out,'public',paste0(key,'.rds')))$size
   row$object_bytes<-as.numeric(object.size(r));row$public_only<-TRUE;row$source_checked<-TRUE;row$status<-'verified'
   answers[[key]]<-data.frame(law=def$law,N=def$N,replicate=def$replicate,method=method,
     a,original=unname(expected),covered=covered,check.names=FALSE)
  },error=function(e) {
   row$reason<<-conditionMessage(e)
   row$status<<-if(grepl('stratum|ineligible|Parent .*unavailable|budget|unsupported|overlap;|requires balanced',row$reason))'unavailable_declared_contract' else 'execution_error'
  })
  row$elapsed<-unname(proc.time()[3]-start);runs[[key]]<-row
  write.csv(do.call(rbind,runs),file.path(out,'runs.csv'),row.names=FALSE)
  if(length(answers))write.csv(do.call(rbind,answers),file.path(out,'answers.csv'),row.names=FALSE)
  write.csv(do.call(rbind,diversity),file.path(out,'query-diversity.csv'),row.names=FALSE)
  cat(key,row$status,round(row$primary_width,4),round(row$elapsed,2),'seconds',row$reason,'\n');flush.console()
 }
}
saveRDS(backends,file.path(out,'actual-opendp-components.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'session-info.txt'))
if(any(vapply(runs,function(r)r$status=='execution_error',logical(1))))stop('Retained execution errors; do not interpret as efficacy results.')
cat('Frozen-method study complete; no outcome-dependent tuning or sample-size extension.\n')
