# Portable complete workflow. No workspace/vendor paths or private cached input.
# Rscript reproduce.R --mode simulated --output NEW_DIRECTORY
# Rscript reproduce.R --mode sepsis --input LOCAL_SOURCE.xes.gz --output NEW_DIRECTORY
args<-commandArgs(trailingOnly=TRUE)
if(!length(args)||length(args)%%2L||any(!grepl('^--',args[seq.int(1L,length(args),by=2L)]))) stop('Use paired --mode, --input, --output arguments.')
settings<-as.list(args[seq.int(2L,length(args),by=2L)])
names(settings)<-sub('^--','',args[seq.int(1L,length(args),by=2L)])
if(anyDuplicated(names(settings))||any(!names(settings)%in%c('mode','input','output'))) stop('Unknown or repeated arguments.')
mode<-if(is.null(settings$mode)) 'simulated' else settings$mode
if(!mode%in%c('simulated','sepsis')||is.null(settings$output)) stop('Declare mode simulated/sepsis and a NEW output directory.')
out<-settings$output
if(file.exists(out)||dir.exists(out)) stop('Refuse to overwrite a completed or partial run.')
library(longanon)
base<-system.file('case-studies','event-indicators',package='longanon')
if(!nzchar(base)) stop('Install the complete longanon 0.19 case materials.')
source(file.path(base,'independent-checks.R'))
dir.create(out,recursive=TRUE)
out<-normalizePath(out)
dir.create(file.path(out,'public'))
dir.create(file.path(out,'private'))
if(mode=='sepsis') {
 if(is.null(settings$input)||!file.exists(settings$input)) stop('Provide an independently obtained local Sepsis XES source; real data are not bundled.')
 x<-read_sepsis_xes(settings$input)
 a<-x$event_attributes[x$event_attributes$attribute=='Age',]
 id<-x$episodes$id[match(x$events$episode_id[match(a$event_id,x$events$event_id)],x$episodes$episode_id)]
 stopifnot(length(id)==1050L,!anyDuplicated(id),setequal(id,x$subjects$id),
   all(is.finite(as.numeric(a$value))),nrow(x$events)==15214L)
 sensitive<-setNames(ifelse(as.numeric(a$value)>=75,'75_plus','under75'),id)
 original<-longitudinal_events(x,sensitive,1/60,ties='source_order',attributes='exclude')$cohort
 original$time_unit<-'hours';original$protection_unit<-'case'
 event<-'IV Antibiotics';thresholds<-c(1,3,6,24);H<-43008;k<-10L
 grid<-sort(unique(c(seq(0,1,by=1/60),seq(1,6,by=1/6),6:24,
   seq(24,168,by=6),seq(168,672,by=24),seq(672,2688,by=168),
   seq(2688,H,by=672))))
 fine<-seq(0,H,by=1);coarse<-seq(0,H,by=48)
 source_record<-list(mode=mode,source_doi='10.4121/uuid:915d2bfb-7e84-49ad-a286-dc35f063a460',
   source_file=basename(settings$input),source_md5=unname(tools::md5sum(settings$input)),
   redistribution='Original and transformed real rows are outside the package; source-specific redistribution licence not verified',
   interpretation='Descriptive recorded-event times from original first record; not admission/sepsis onset or clinical quality')
} else {
 sim<-simulate_longitudinal(longitudinal_design('events',episodes=1,
   rare_order=.1,batch=.2,dropout=.15,empty_units=.05),n=160,seed=190001)
 x<-sim$data;sensitive<-setNames(x$subjects$sensitive,x$subjects$id)
 original<-longitudinal_events(x,sensitive,1/60,ties='source_order')$cohort
 original$time_unit<-'model_time';original$protection_unit<-'person'
 event<-'target';thresholds<-c(.25,.5,.75,1);H<-4;k<-4L
 grid<-seq(0,H,by=1/60);fine<-grid;coarse<-seq(0,H,by=1)
 source_record<-list(mode=mode,model=sim$metadata$design$model_version,seed=190001,
   provenance='Own specified laws via simulate_longitudinal; no source calibration or real rows')
}
probabilities<-c(.25,.5,.75,.9)
stopifnot(all(original$origin_times>=0),all(original$origin_times<H))
saveRDS(source_record,file.path(out,'source-record.rds'))
write.csv(data.frame(units=nrow(original$subjects),events=nrow(original$events),
  labels=length(unique(original$events$event)),target_events=sum(original$events$event==event),
  unit=original$protection_unit,time_unit=original$time_unit),
  file.path(out,'source-counts.csv'),row.names=FALSE)
profiles<-data.frame(name=c('fine_fixed','coarse_fixed','adaptive','mdav'),
 partition=c('fixed','fixed','adaptive','mdav'),stringsAsFactors=FALSE)
write.csv(profiles,file.path(out,'profiles.csv'),row.names=FALSE)
rows<-list();fractions<-list();quantiles<-list()
for(i in seq_len(nrow(profiles))) {
 name<-profiles$name[i];partition<-profiles$partition[i]
 breaks<-if(name=='fine_fixed') fine else if(name=='coarse_fixed') coarse else grid
 start<-proc.time()[3]
 cat('Running',mode,name,'on',nrow(original$subjects),'complete units\n');flush.console()
 row<-data.frame(profile=name,partition=partition,status='not_run',reason='',
   requested_k=k,requested_ceiling=.8,output_events=NA_real_,event_retention=NA_real_,
   target_units=NA_real_,minimum_support=NA_real_,maximum_sensitive_proportion=NA_real_,
   checked_patterns=NA_real_,mean_lower=NA_real_,mean_upper=NA_real_,
   largest_conditional_fraction_width=NA_real_,largest_path_error=NA_real_,
   clean_public_process=FALSE,source_check=FALSE,elapsed_seconds=NA_real_)
 bundle<-tryCatch(anonymize_temporal_events(original,breaks,k=k,L=2L,
   confidence=.8,preserve=event,partition=partition,partition_support=k,
   suppression='local',max_patterns=100000L,timeout=180,return_audit=TRUE),
   error=function(e)e)
 if(inherits(bundle,'error')) {
  row$reason<-conditionMessage(bundle)
  row$status<-if(grepl('Preservation conflicts|Preserved activity has no feasible',row$reason))
   'infeasible_in_declared_family' else if(grepl('budget|time budget',row$reason))
   'resource_limit' else 'execution_error'
 } else {
  # This separate private artifact is never passed to the public analyst.
  saveRDS(bundle,file.path(out,'private',paste0(name,'-bundle.rds')))
  public_file<-file.path(out,'public',paste0(name,'-release.rds'))
  saveRDS(bundle$release,public_file)
  census<-case_census(bundle$release)
  stopifnot(census$passed)
  childout<-file.path(out,'public',paste0(name,'-analysis'))
  status<-system2(file.path(R.home('bin'),'Rscript'),
   c('--vanilla',shQuote(file.path(base,'analyse-public.R')),
     shQuote(public_file),shQuote(childout)),
   stdout=file.path(out,paste0(name,'-public-process.log')),
   stderr=file.path(out,paste0(name,'-public-process-errors.log')))
  if(status!=0L) stop('Clean public analysis process failed; inspect retained logs.')
  public<-readRDS(file.path(childout,'indicators.rds'))
  truth<-case_source_check(original,bundle,event,public,thresholds,probabilities)
  audit<-audit_temporal_events(bundle$release)
  stopifnot(audit$checked_patterns==census$patterns,
    audit$minimum_support==census$minimum_support,
    abs(audit$maximum_posterior-census$maximum_sensitive_proportion)<1e-12)
  # Secondary context loss is privately evaluated, not claimed identified
  # from target-only preservation by the public analyst.
  paths<-if(mode=='sepsis') list(c('ER Registration',event),c('IV Liquid',event),c('Leucocytes',event)) else list(c('activity_A',event),c('activity_B',event))
  context<-evaluate_temporal_events(original,bundle,event,thresholds=thresholds,paths=paths)
  row$status<-'verified';row$output_events<-nrow(bundle$release$events)
  row$event_retention<-row$output_events/nrow(original$events)
  row$target_units<-public$counts$units_with_recorded_target
  row$minimum_support<-census$minimum_support
  row$maximum_sensitive_proportion<-census$maximum_sensitive_proportion
  row$checked_patterns<-census$patterns
  row$mean_lower<-public$mean$lower;row$mean_upper<-public$mean$upper
  row$largest_conditional_fraction_width<-max(public$fractions$upper_conditional-public$fractions$lower_conditional)
  row$largest_path_error<-max(abs(context$paths$released_frequency-context$paths$original_frequency))
  row$clean_public_process<-TRUE;row$source_check<-TRUE
  fractions[[length(fractions)+1L]]<-cbind(profile=name,public$fractions,
    truth$fractions[c('original_full_roster','original_conditional')])
  quantiles[[length(quantiles)+1L]]<-cbind(profile=name,public$quantiles,original=truth$quantiles)
  saveRDS(list(census=census,source=truth,context=context),
    file.path(out,'private',paste0(name,'-independent-check.rds')))
 }
 row$elapsed_seconds<-unname(proc.time()[3]-start)
 rows[[i]]<-row
 write.csv(do.call(rbind,rows),file.path(out,'comparison.csv'),row.names=FALSE)
 cat('Completed',name,row$status,'seconds',round(row$elapsed_seconds,2),'\n');flush.console()
}
if(length(fractions)) write.csv(do.call(rbind,fractions),file.path(out,'fractions.csv'),row.names=FALSE)
if(length(quantiles)) write.csv(do.call(rbind,quantiles),file.path(out,'quantiles.csv'),row.names=FALSE)
# A private fine-grid identity control must fail the requested model.
a<-original$events;t<-original$origin_times-as.numeric(ave(original$origin_times,a$id,FUN=min))
unsafe<-list(subjects=original$subjects,events=data.frame(id=a$id,position=a$position,event=a$event,
 time_lower=floor(t*60)/60,time_upper=(floor(t*60)+1)/60),
 privacy=list(k=k,L=2L,confidence=.8))
negative<-case_census(unsafe)
stopifnot(!negative$passed)
write.csv(data.frame(control='unprotected_fine_grid',minimum_support=negative$minimum_support,
 maximum_sensitive_proportion=negative$maximum_sensitive_proportion,passes=negative$passed),
 file.path(out,'negative-control.csv'),row.names=FALSE)
versions<-c('longanon','sdcMicro','xml2')
write.csv(data.frame(package=versions,version=vapply(versions,function(p)
 if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p)) else 'not installed',character(1))),
 file.path(out,'software-versions.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session-info.txt'))
result<-do.call(rbind,rows)
if(any(result$status=='execution_error')) stop('Execution failures remain; do not interpret the run as complete.')
if(!any(result$status=='verified')) stop('No verified complete application in these profiles.')
cat('Complete workflow: public-only independent process, source containment, full query census and negative control passed.\n')
