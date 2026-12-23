# Post-pilot joint-grid extension, on NEW source cohorts; original pilot unchanged.
# Rscript --vanilla reproduce.R --output NEW --n 240 --repetitions 6 --allow-contrib yes
args<-commandArgs(trailingOnly=TRUE)
if(!length(args)||length(args)%%2)stop('Use paired --output, --n, --repetitions, --allow-contrib arguments.')
settings<-as.list(args[seq(2,length(args),2)])
names(settings)<-sub('^--','',args[seq(1,length(args),2)])
if(anyDuplicated(names(settings))||any(!names(settings)%in%c('output','n','repetitions','allow-contrib')))stop('Invalid arguments.')
if(is.null(settings$output)||file.exists(settings$output))stop('Declare a NEW output directory.')
library(longanon)
stopifnot(packageVersion('longanon')>='0.20.0')
if(!requireNamespace('sdcMicro',quietly=TRUE))stop('The pilot needs actual sdcMicro.')
allow<-identical(settings[['allow-contrib']],'yes')
module<-Sys.getenv('LONGANON_OPENDP_PATH')
if(!allow||!nzchar(module))stop('Explicit --allow-contrib yes and LONGANON_OPENDP_PATH are required for actual OpenDP alternatives.')
n<-if(is.null(settings$n))240L else as.integer(settings$n)
repetitions<-if(is.null(settings$repetitions))6L else as.integer(settings$repetitions)
stopifnot(n>=40,n%%2==0,repetitions>=1)
base<-system.file('case-studies','three-temporal-cases',package='longanon')
source(file.path(base,'generate.R'));source(file.path(base,'checks.R'))
source(system.file('case-studies','event-indicators','independent-checks.R',package='longanon'))
dir.create(settings$output,recursive=TRUE);out<-normalizePath(settings$output)
dir.create(file.path(out,'public'));dir.create(file.path(out,'private'))
rows<-answers<-indexes<-list();backends<-list()

feature_reference<-function(scores,k) {
 active<-which(apply(scores,2,stats::sd)>0)
 mx<-scores
 if(length(active))mx[,active]<-as.matrix(sdcMicro::microaggregation(
   as.data.frame(scores[,active,drop=FALSE]),aggr=k,method='mdav')$mx)
 signatures<-apply(mx,1,function(v)paste(as.integer(serialize(as.numeric(v),NULL,version=2)),collapse=','))
 stopifnot(min(table(signatures))>=k,max(abs(colMeans(mx)-colMeans(scores)))<1e-12)
 mx<-mx[sample.int(nrow(mx)),,drop=FALSE];rownames(mx)<-NULL
 list(kind='feature_means',values=mx,
   privacy=list(model='Complete query-feature point signature multiplicity; no event-query C or DP claim',k=k))
}
dp_reference<-function(scores,epsilon=1) {
 Q<-ncol(scores);N<-nrow(scores)
 jobs<-lapply(seq_len(Q),function(j)list(sum=sum(scores[,j]),diameter=1,
   public_n=N,epsilon=epsilon/Q))
 raw<-getFromNamespace('la_opendp_integer','longanon')(
   jobs,epsilon,Sys.which('python3'),module,TRUE)
 # Conservative union bound for integer Laplace tails; no population sampling.
 radius<-(raw$queries$scale*log(2*Q/.05)+1)/N
 list(kind='dp_counts',queries=colnames(scores),value=raw$queries$value/N,radius=radius,
   privacy=list(epsilon=epsilon,checked_epsilon=raw$checked_epsilon,delta=0,
     model='Whole-unit replacement at fixed public roster; basic composition over all known binary queries',
     backend=raw$opendp_version,contrib=TRUE),
   interval_type='Joint finite-cohort mechanism-error confidence, not deterministic identification')
}
public_worker<-function(artifact,key) {
 file<-file.path(out,'public',paste0(key,'.rds'));saveRDS(artifact,file)
 target<-file.path(out,'public',paste0(key,'-analysis'))
 status<-system2(file.path(R.home('bin'),'Rscript'),
   c('--vanilla',shQuote(file.path(base,'public-analysis.R')),shQuote(file),shQuote(target)),
   env=paste0('R_LIBS=',shQuote(paste(.libPaths(),collapse=.Platform$path.sep))),
   stdout=file.path(out,paste0(key,'-public.log')),stderr=file.path(out,paste0(key,'-public-errors.log')))
 if(status!=0)stop('Public-only subprocess failed.')
 readRDS(file.path(target,'answers.rds'))
}
for(kind in 'events')for(design in if(kind=='events')c('independent','coupled') else c('one','two')) {
 for(rep in seq_len(repetitions)) {
  seed<-300000+if(kind=='events')0 else 10000
  seed<-seed+if(design%in%c('coupled','two'))1000 else 0
  seed<-seed+rep
  id<-paste(kind,design,rep,sep='-')
  x<-if(kind=='events')case_event_source(n,design,seed) else case_interval_source(n,if(design=='one')1 else 2,seed)
  queries<-if(kind=='events')case_event_queries() else case_interval_queries()
  scores<-if(kind=='events')case_event_truth(x,queries) else case_interval_truth(x,queries)
  truth<-colMeans(scores)
  saveRDS(list(source=x,scores=scores,queries=queries,seed=seed),
          file.path(out,'private',paste0(id,'-source.rds')))
  methods<-if(kind=='events')c('joint_grid','fixed_coarse','adaptive','mdav','feature_mdav','dp_single','dp_workload') else
    c('paired_farthest','paired_mdav','paired_summary_mdav','feature_mdav','dp_single','dp_workload')
  for(method in methods) {
   key<-paste(id,method,sep='-');start<-proc.time()[3]
   row<-data.frame(kind=kind,design=design,replicate=rep,method=method,status='execution_error',
     reason='',queries=0,minimum_support=NA_real_,maximum_sensitive_proportion=NA_real_,
     original_rows=if(kind=='events')nrow(x$events) else nrow(x$intervals),
     retained_rows=NA_real_,public_bytes=NA_real_,mean_width=NA_real_,
     useful_fraction=NA_real_,primary_mean_width=NA_real_,primary_useful_fraction=NA_real_,
     answered_fraction=0,coverage=NA_real_,midpoint_rmse=NA_real_,
     privacy_class='',uncertainty='finite_cohort_identification',
     public_only=FALSE,source_checked=FALSE,elapsed=NA_real_)
   tryCatch({
    artifact<-NULL;b<-NULL
    if(method=='feature_mdav') {
     artifact<-feature_reference(scores,5)
     row$privacy_class<-'query_feature_signature_k_only'
     keys<-apply(artifact$values,1,function(v)paste(as.integer(serialize(as.numeric(v),NULL,version=2)),collapse=','))
     row$minimum_support<-min(table(keys))
     row$uncertainty<-'exact_finite_cohort_mean_invariant'
    } else if(method%in%c('dp_single','dp_workload')) {
     s<-if(method=='dp_single')scores[,1,drop=FALSE] else scores
     artifact<-dp_reference(s);row$privacy_class<-'whole_unit_DP_replace_one_fixed_N'
     row$uncertainty<-'joint_finite_cohort_mechanism_error_confidence'
     backends[[key]]<-artifact$privacy
    } else if(kind=='events') {
     partition<-if(method%in%c('fixed_fine','fixed_coarse'))'fixed' else method
     grid<-seq(0,24,by=if(method=='fixed_coarse')4 else .5)
     b<-if(method=='joint_grid')anonymize_recurrent_events(x,grid,k=5,L=2,confidence=.8,timeout=30,return_audit=TRUE) else anonymize_temporal_events(x,grid,k=5,L=2,confidence=.8,
       preserve=c('A','B','C'),partition=partition,suppression='local',
       timeout=30,max_patterns=100000,return_audit=TRUE)
     stopifnot(case_check_events(x,b));census<-case_census(b$release);stopifnot(census$passed)
     row$minimum_support<-census$minimum_support
     row$maximum_sensitive_proportion<-census$maximum_sensitive_proportion
     row$retained_rows<-nrow(b$release$events);row$privacy_class<-'positive_exact_point_L2'
     artifact<-list(kind='events',release=b$release,queries=queries)
    } else {
     b<-anonymize_intervals(x,k=5,confidence=.8,
       method=if(method=='paired_farthest')'farthest' else 'mdav',
       features=if(method=='paired_summary_mdav')'summary' else 'endpoints',
       time_width=.1,return_audit=TRUE)
     census<-case_check_intervals(x,b)
     row$minimum_support<-census$minimum_support
     row$maximum_sensitive_proportion<-census$maximum_sensitive_proportion
     row$retained_rows<-nrow(b$release$intervals)
     row$privacy_class<-'complete_paired_profile_signature_and_category'
     artifact<-list(kind='intervals',release=b$release,queries=queries)
    }
    if(!is.null(b))saveRDS(b,file.path(out,'private',paste0(key,'-bundle.rds')))
    response<-public_worker(artifact,key)
    expected<-truth[match(response$query,names(truth))]
    covered<-response$lower<=expected+1e-12&response$upper>=expected-1e-12
    if(!method%in%c('dp_single','dp_workload'))stopifnot(all(covered))
    row$queries<-nrow(response);row$coverage<-mean(covered)
    row$mean_width<-mean(response$upper-response$lower)
    row$useful_fraction<-mean(response$upper-response$lower<=.10)
    primary<-if(kind=='events')names(queries) else names(queries)[1:5]
    at<-response$query%in%primary
    row$primary_mean_width<-mean((response$upper-response$lower)[at])
    row$primary_useful_fraction<-mean((response$upper-response$lower)[at]<=.10)
    row$answered_fraction<-nrow(response)/length(queries)
    row$midpoint_rmse<-sqrt(mean(((response$lower+response$upper)/2-expected)^2))
    row$public_bytes<-file.info(file.path(out,'public',paste0(key,'.rds')))$size
    row$public_only<-TRUE;row$source_checked<-TRUE;row$status<-'verified'
    answers[[key]]<-cbind(kind=kind,design=design,replicate=rep,method=method,
      response,original=unname(expected),covered=covered)
    if(kind=='events'&&!is.null(b)) {
     index<-temporal_index(b$release,c('A','B','C'))
     indexed<-public_worker(list(kind='events',release=index,queries=queries),paste0(key,'-index'))
     stopifnot(identical(indexed,response))
     file<-file.path(out,'public',paste0(key,'-index.rds'))
     indexes[[key]]<-data.frame(kind=kind,design=design,replicate=rep,method=method,
       equal_answers=TRUE,history_bytes=row$public_bytes,index_bytes=file.info(file)$size,
       history_events=nrow(b$release$events),selected_events=sum(lengths(index$sequences)))
    }
   },error=function(e) {
    row$reason<<-conditionMessage(e)
    row$status<<-if(grepl('Preserv|preserv|ineligible|feasible|sensitive block',row$reason))'infeasible_in_declared_family' else
      if(grepl('budget|timeout',row$reason))'resource_limit' else 'execution_error'
   })
   row$elapsed<-unname(proc.time()[3]-start);rows[[key]]<-row
   write.csv(do.call(rbind,rows),file.path(out,'runs.csv'),row.names=FALSE)
   cat(key,row$status,round(row$elapsed,2),'seconds\n');flush.console()
  }
 }
}
write.csv(do.call(rbind,answers),file.path(out,'answers.csv'),row.names=FALSE)
if(length(indexes))write.csv(do.call(rbind,indexes),file.path(out,'indexes.csv'),row.names=FALSE)
saveRDS(backends,file.path(out,'actual-opendp-components.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'session-info.txt'))
if(any(vapply(rows,function(r)r$status=='execution_error',logical(1))))
 stop('Execution errors remain; inspect retained runs before scientific interpretation.')
cat('Own-law finite pilot complete. Failures retained; privacy classes remain separate.\n')
