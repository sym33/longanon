#' Inspect the general workflow and qualified legacy references
#'
#' Lists actual representation/protection contracts, not interchangeable method
#' guarantees or a bibliometric ranking. Numeric summary/temporal features are
#' configurations of one block-set construction, not newly counted algorithms.
#' @return Data frame of domain, API, output, contract, task support and limits.
#' @export
longitudinal_workflow <- function() {
 data.frame(domain=c('regular_multichannel','irregular_multichannel','events','regular_panel','coded_irregular','irregular_numeric'),
  api=c('anonymize_measurements','anonymize_measurements','anonymize_temporal_events','anonymize_panel','anonymize_lda','anonymize_irregular_prototypes'),
  output=c('whole-unit optional measurement sets + declared statistic bounds','same native set contract; no clock alignment','ordered label/time intervals','complete centroid point profiles','hierarchy-coded histories','replicated observed exemplars'),
  risk=c('whole-block positive-set compatibility k and sensitive ceiling','same declared complete-block contract','positive exact-point/label L<=2 with full-path compatibility','complete emitted signature multiplicity only','complete coded QID-history k','complete emitted signature multiplicity only'),
  tasks=c('declared observed means/slopes/changes and contrasts','same, with explicit eligibility; no latent/MAR inference','first-event time/fraction, observed rate and retained/original paths','compatible point analysis only','set-aware coded progression/residence bounds','experimental control; membership may leak'),
  limitation=c('optional sets are not observed microdata; no DP/membership','events must be explicitly excluded; categorical marks unsupported','known absence/length/external/repeated-release knowledge excluded','no attribute, membership or DP guarantee','coded categories are not native continuous data','not a recommended release mechanism'),stringsAsFactors=FALSE)
}

#' Inspect scientific task/output compatibility
#' @return Data frame; unsupported combinations fail explicitly, without midpoint conversion.
#' @export
longitudinal_tasks <- function() {
 data.frame(task=c('mean','slope','change','event_time','event_fraction','event_rate','path','forecast','survival','custom'),
  native_point=c(rep('yes',7),'independent test cohort required','one endpoint episode; censor assumptions','callback'),
  measurement_sets=c(rep('only if declared before release',3),rep('unsupported',6),'callback with explicit contract'),
  event_intervals=c(rep('unsupported',3),'preserved original first target','preserved original first target','fixed observed exposure; preservation needed','retained path; source only with preserved labels','unsupported','unsupported','callback with explicit contract'),
  uncertainty=c(rep('identification bounds; not sampling CIs',7),'test-unit RMSE, not invented CI','point KM; no interval-censor shortcut','caller must declare'),stringsAsFactors=FALSE)
}

#' Declare a benchmark method and its actual contract
#' @param name Unique method name, excluding reserved original.
#' @param domains Supported simulation types: regular, irregular, events.
#' @param run Callback(data,profile), receiving ONLY native observed data.
#' @param output One of measurement_set or temporal_intervals.
#' @param reference Public source/implementation qualification.
#' @return A method descriptor. Simulator truth is never supplied to run.
#' @export
longitudinal_method <- function(name,domains,run,output=c('measurement_set','temporal_intervals'),reference='User supplied method; check its implementation contract') {
 output<-match.arg(output)
 if(!is.character(name)||length(name)!=1L||is.na(name)||!nzchar(name)||name=='original'||!is.function(run)) stop('Declare a nonreserved method name and callback.')
 if(!is.character(domains)||!length(domains)||anyNA(domains)||anyDuplicated(domains)||any(!domains%in%c('regular','irregular','events'))) stop('Declare supported simulation domains.')
 if(!is.character(reference)||length(reference)!=1L||is.na(reference)) stop('Reference must be one string.')
 structure(list(name=name,domains=domains,run=run,output=output,reference=reference),class='la_longitudinal_method')
}

la_benchmark_seed <- function(seed,key) {
 h<-as.double(seed)
 for(v in utf8ToInt(key)) h<-(h*131+v)%%2147483647
 as.integer(h)
}
la_benchmark_audit <- function(bundle,contract) {
 if(!is.list(bundle)||is.null(bundle$release)||is.null(bundle$audit)) stop('Method must return separate release/audit bundle.')
 r<-bundle$release
 if(contract=='measurement_set') {
  a<-audit_measurements(r);a$family<-'whole_unit_positive_set_compatibility'
  a$payload<-list(contract=contract,dictionary=r$dictionary,tasks=r$parameters$tasks,
   unit=r$protection_unit,clock=r$time_reference,time_unit=r$time_unit,static=c('stratum','sensitive'))
 } else {
  if(!inherits(r,'la_temporal_release')||!setequal(names(r),c('subjects','events','method','privacy','parameters','verification')))
   stop('Temporal output has an unexpected/extended payload.')
  a<-audit_temporal_events(r);a$family<-'positive_event_exact_time_L2'
  if(isTRUE(a$vacuous)) stop('Vacuous temporal output; no useful protected event history returned.')
  a$payload<-list(contract=contract,L=r$privacy$L,unit=r$parameters$protection_unit,time_unit=r$parameters$time_unit,
   clock='original_first_record',static='sensitive')
 }
 if(!a$complete||!a$passed) stop('Final independent method audit did not pass.')
 a
}

#' Benchmark independent longitudinal cohorts under explicit output contracts
#'
#' Generates each observed cohort once per design/replication, then applies all
#' applicable methods/profiles to that same cohort. Stable name-derived seeds
#' keep cohorts and outputs invariant to method/design ordering. No real data,
#' source schedules, latent truth or test responses enter method callbacks.
#' Original controls are evaluated once per cohort and never counted as protected.
#' Inapplicable, infeasible, resource, warning and analysis failures remain rows.
#'
#' Numeric and event contracts differ and cannot share a ranking. Componentwise
#' dominance is reported only within the same design/cohort/public payload,
#' risk family and task definitions, using both achieved worst-case risks and
#' all supported task losses/widths. No scalar weight, midpoint estimate or
#' universal complexity cutoff is selected. Repeated release profiles are not
#' independent cohorts. Summaries use independent outer cohorts and MC standard
#' errors, not naive CIs from copied generalized records.
#' @param designs Named list of longitudinal_design objects.
#' @param methods List of longitudinal_method descriptors.
#' @param tasks Named list by simulation type, each containing public tasks.
#' @param profiles Named list of public parameter lists, each with k, confidence.
#' @param repetitions Independent cohorts per design, at least two.
#' @param n Whole units per cohort.
#' @param seed Nonnegative reproducible benchmark seed.
#' @param strata Public subject column used by numeric task contrasts, or NULL.
#' @param keep_releases Keep private bundles in output; FALSE by default.
#' @param membership Evaluate a fixed partial-history membership probe with
#'   independent nonmember test and calibration cohorts. Its empirical rates
#'   remain separate from exact compatibility-model dominance.
#' @param knowledge Number of observations for that probe; default two.
#' @param progress Optional callback receiving a completed run row.
#' @return PRIVATE study list: runs, task_results, cohort diagnostics, summary,
#'   dominance, manifest, optional bundles. No overall winner is invented.
#' @export
benchmark_longitudinal <- function(designs,methods,tasks,profiles=list(k4=list(k=4L,confidence=.8)),
 repetitions=10L,n=48L,seed=1L,strata=NULL,keep_releases=FALSE,progress=NULL,
 membership=TRUE,knowledge=2L) {
 named<-function(x) is.list(x)&&length(x)>0&&!is.null(names(x))&&!anyNA(names(x))&&all(nzchar(names(x)))&&!anyDuplicated(names(x))
 if(!named(designs)||any(!vapply(designs,inherits,logical(1),'la_longitudinal_design'))) stop('Require uniquely named public designs.')
 if(!is.list(methods)||!length(methods)||any(!vapply(methods,inherits,logical(1),'la_longitudinal_method'))) stop('Require method descriptors.')
 names(methods)<-vapply(methods,function(m) m$name,character(1));if(anyDuplicated(names(methods))) stop('Method names must be unique.')
 if(!named(profiles)) stop('Profiles must be uniquely named parameter lists.')
 for(p in profiles) {scalar(p$k,'profile k',2,TRUE,FALSE);scalar(p$confidence,'profile confidence');if(p$confidence>1) stop('Profile confidence must be <=1.')}
 scalar(repetitions,'repetitions',2,TRUE,FALSE);scalar(n,'n',4,TRUE,FALSE);scalar(seed,'seed',0,TRUE,FALSE)
 if(!is.logical(keep_releases)||length(keep_releases)!=1L||is.na(keep_releases)||!is.null(progress)&&!is.function(progress)) stop('Invalid benchmark controls.')
 if(!is.logical(membership)||length(membership)!=1L||is.na(membership)) stop('membership must be logical.')
 scalar(knowledge,'knowledge',1,TRUE,FALSE)
 if(!is.null(strata)&&(!is.character(strata)||length(strata)!=1L||!is.null(names(strata)))) stop('A generated-cohort benchmark needs a shared public strata column, not fixed-cohort IDs.')
 for(d in designs) if(is.null(tasks[[d$type]])) stop('Provide explicit tasks for every design type.')
 tasks<-lapply(tasks,la_task_list)
 encode<-function(z) utils::URLencode(z,reserved=TRUE)
 cohort_keys<-unlist(lapply(sort(names(designs)),function(name) paste0(encode(name),'/',seq_len(repetitions))),use.names=FALSE)
 cohort_seeds<-vapply(cohort_keys,function(key) la_benchmark_seed(seed,paste0('cohort/',key)),integer(1))
 if(anyDuplicated(cohort_seeds)) stop('Simulation seed collision; change design names or seed.')
 if(membership) {
  extra<-vapply(c(paste0('test/',cohort_keys),paste0('calibration/',cohort_keys)),function(key) la_benchmark_seed(seed,key),integer(1))
  if(anyDuplicated(c(cohort_seeds,extra))) stop('Independent query/cohort seed collision.')
 }
 runs<-results<-diagnostics<-bundles<-payloads<-list()
 for(dname in names(designs)) for(rep in seq_len(repetitions)) {
  design<-designs[[dname]];key<-paste0(encode(dname),'/',rep);cseed<-unname(cohort_seeds[match(key,cohort_keys)])
  sim<-simulate_longitudinal(design,n,cseed,return_truth=TRUE,id_prefix=paste0('cohort',match(key,cohort_keys),'_unit_'))
  x<-sim$data;attr(x,'longitudinal_type')<-design$type;tt<-tasks[[design$type]]
  context<-list()
  if(membership||any(vapply(tt,function(t) t$kind=='forecast',logical(1)))) {
   tseed<-la_benchmark_seed(seed,paste0('test/',key))
   context$test<-simulate_longitudinal(design,n,tseed,return_truth=FALSE,id_prefix=paste0('test',match(key,cohort_keys),'_unit_'))$data
  }
  calibration<-if(membership) simulate_longitudinal(design,n,la_benchmark_seed(seed,paste0('calibration/',key)),return_truth=FALSE,
   id_prefix=paste0('calibration',match(key,cohort_keys),'_unit_'))$data else NULL
  diag<-diagnose_longitudinal(sim)$summary
  diagnostics[[length(diagnostics)+1L]]<-data.frame(design=dname,cohort=rep,seed=cseed,metric=names(diag),value=as.numeric(diag))
  control<-evaluate_longitudinal_tasks(x,tasks=tt,strata=strata,context=context)
  control$design<-dname;control$cohort<-rep;control$profile<-'original';control$method<-'original';control$run_id<-paste0(key,'/original')
  results[[length(results)+1L]]<-control
  for(pname in names(profiles)) for(mname in names(methods)) {
   method<-methods[[mname]];profile<-profiles[[pname]];id<-paste(key,encode(pname),encode(mname),sep='/')
   row<-data.frame(run_id=id,design=dname,domain=design$type,cohort=rep,cohort_seed=cseed,method=mname,profile=pname,
    method_seed=la_benchmark_seed(seed,paste0('method/',id)),status='not_executed',message='',elapsed=0,
    minimum_support=NA_real_,maximum_posterior=NA_real_,risk_family='',payload='',units=n,
    membership_auc=NA_real_,membership_tpr=NA_real_,membership_fpr=NA_real_,eligible_member_queries=NA_integer_,
    eligible_nonmember_queries=NA_integer_,eligible_calibration_queries=NA_integer_)
   if(!design$type%in%method$domains) {
    row$status<-'not_applicable';runs[[length(runs)+1L]]<-row;if(!is.null(progress)) progress(row);next
   }
   begin<-proc.time()[['elapsed']]
   z<-capture_call(la_rng_simulation(row$method_seed,function() method$run(x,profile)))
   if(nzchar(z$error)) {
    row$message<-z$error
    row$status<-if(grepl('Preserv|preserv|stratum|fewer than k|roster|infeasible',z$error)) 'infeasible' else if(grepl('budget|optimal|time limit',z$error)) 'resource_limit' else if(grepl('Install ',z$error)) 'missing_dependency' else 'method_error'
   } else {
    checked<-capture_call({
     a<-la_benchmark_audit(z$value,method$output)
     if(a$minimum_support<profile$k||a$maximum_posterior>profile$confidence) stop('Returned output violates requested profile bounds.')
     if(nrow(z$value$release$subjects)!=n) stop('Method changed the complete original roster size.')
     u<-evaluate_longitudinal_tasks(x,z$value,tt,strata=strata,context=context)
     if(any(u$status=='analysis_error')) stop(paste(unique(u$scope[u$status=='analysis_error']),collapse='; '))
     if(anyDuplicated(u[c('task','component')])) stop('Task callback duplicated a component within one cohort.')
     probe<-if(membership) audit_native_membership(x,context$test,calibration,z$value$release,knowledge=knowledge,spread='spread',strata=strata) else NULL
     list(audit=a,tasks=u,probe=probe)
    })
    if(nzchar(checked$error)) {row$status<-if(grepl('Vacuous',checked$error,fixed=TRUE)) 'vacuous_output' else 'verification_or_analysis_error';row$message<-checked$error} else {
     a<-checked$value$audit
     # Payload labels are equality identifiers, not source-dependent privacy scores.
     serial<-serialize(a$payload,NULL,version=2);pkey<-paste(as.integer(serial),collapse=',')
     pid<-paste0('payload_',la_benchmark_seed(0,pkey))
     if(!is.null(payloads[[pid]])&&!identical(payloads[[pid]],pkey)) stop('Public payload fingerprint collision.')
     payloads[[pid]]<-pkey;row$payload<-pid;row$risk_family<-a$family
     row$minimum_support<-a$minimum_support;row$maximum_posterior<-a$maximum_posterior
     probe<-checked$value$probe
     if(!is.null(probe)) {
      row$membership_auc<-unname(probe$rates['auc']);row$membership_tpr<-unname(probe$rates['tpr']);row$membership_fpr<-unname(probe$rates['fpr'])
      row$eligible_member_queries<-probe$eligible[1L];row$eligible_nonmember_queries<-probe$eligible[2L];row$eligible_calibration_queries<-probe$eligible[3L]
     }
     warnings<-unique(c(z$warnings,checked$warnings));row$status<-if(length(warnings)) 'warning_verified' else 'verified'
     row$message<-paste(warnings,collapse='; ')
     u<-checked$value$tasks;u$design<-dname;u$cohort<-rep;u$profile<-pname;u$method<-mname;u$run_id<-id
     results[[length(results)+1L]]<-u
     if(keep_releases) bundles[[id]]<-z$value
    }
   }
   row$elapsed<-proc.time()[['elapsed']]-begin;runs[[length(runs)+1L]]<-row
   if(!is.null(progress)) progress(row)
  }
 }
 r<-do.call(rbind,runs);t<-do.call(rbind,results);d<-do.call(rbind,diagnostics)
 # Summarise at the independent-cohort level; profile repeats never multiply n.
 summary<-list();dominance<-list()
 keys<-unique(r[c('design','method','profile')])
 for(i in seq_len(nrow(keys))) {
  k<-keys[i,];rr<-r[r$design==k$design&r$method==k$method&r$profile==k$profile,,drop=FALSE]
  uu<-t[t$design==k$design&t$method==k$method&t$profile==k$profile,,drop=FALSE]
  components<-unique(t[t$design==k$design&t$method=='original',c('task','component'),drop=FALSE])
  for(h in seq_len(nrow(components))) {
   task<-components$task[h];component<-components$component[h]
   u<-uu[uu$task==task&uu$component==component,,drop=FALSE]
   clean<-u$run_id%in%rr$run_id[rr$status=='verified']
   valid<-clean&u$status=='ok'&is.finite(u$reference)&is.finite(u$lower)&is.finite(u$upper)&u$source_identified
   widths<-u$upper[valid]-u$lower[valid];point<-clean&is.finite(u$estimate)&is.finite(u$reference)
   uncertainty<-function(v) if(length(v)>1L) stats::sd(v)/sqrt(length(v)) else NA_real_
   diagnostic<-clean&is.finite(u$diagnostic)&is.finite(u$reference)
   mr<-rr[rr$status=='verified',,drop=FALSE]
   applicable<-sum(rr$status!='not_applicable');success<-sum(rr$status=='verified')
   proportion<-if(applicable) success/applicable else NA_real_
   wilson<-if(applicable) {
    z<-stats::qnorm(.975);den<-1+z^2/applicable;center<-(proportion+z^2/(2*applicable))/den
    half<-z*sqrt(proportion*(1-proportion)/applicable+z^2/(4*applicable^2))/den;c(center-half,center+half)
   } else c(NA_real_,NA_real_)
   summary[[length(summary)+1L]]<-data.frame(design=k$design,method=k$method,profile=k$profile,task=task,component=component,
    independent_cohorts=nrow(rr),applicable_cohorts=sum(rr$status!='not_applicable'),not_applicable=sum(rr$status=='not_applicable'),
    verified=sum(rr$status=='verified'),infeasible=sum(rr$status=='infeasible'),resource_limits=sum(rr$status=='resource_limit'),
    errors=sum(rr$status%in%c('method_error','verification_or_analysis_error')),warnings=sum(rr$status=='warning_verified'),
    verified_rate=proportion,verified_wilson_lower=wilson[1L],verified_wilson_upper=wilson[2L],
    qualified_tasks=sum(valid),source_containment=if(any(valid)) mean(u$reference[valid]>=u$lower[valid]&u$reference[valid]<=u$upper[valid]) else NA_real_,
    mean_identification_width=if(length(widths)) mean(widths) else NA_real_,width_mcse=uncertainty(widths),
    mean_point_absolute_error=if(any(point)) mean(abs(u$estimate[point]-u$reference[point])) else NA_real_,
    point_error_mcse=uncertainty(abs(u$estimate[point]-u$reference[point])),
    mean_membership_auc=if(any(is.finite(mr$membership_auc))) mean(mr$membership_auc[is.finite(mr$membership_auc)]) else NA_real_,
    membership_auc_mcse=uncertainty(mr$membership_auc[is.finite(mr$membership_auc)]),
    mean_membership_tpr=if(any(is.finite(mr$membership_tpr))) mean(mr$membership_tpr[is.finite(mr$membership_tpr)]) else NA_real_,
    membership_tpr_mcse=uncertainty(mr$membership_tpr[is.finite(mr$membership_tpr)]),
    mean_membership_fpr=if(any(is.finite(mr$membership_fpr))) mean(mr$membership_fpr[is.finite(mr$membership_fpr)]) else NA_real_,
    membership_fpr_mcse=uncertainty(mr$membership_fpr[is.finite(mr$membership_fpr)]),
    mean_retained_statistic_error=if(any(diagnostic)) mean(abs(u$diagnostic[diagnostic]-u$reference[diagnostic])) else NA_real_,
    retained_error_mcse=uncertainty(abs(u$diagnostic[diagnostic]-u$reference[diagnostic])),
    scope='Independent-cohort MC uncertainty; identification containment is not sampling-CI coverage')
  }
 }
 # Compare only jointly supported original-target tasks, never different payloads.
 ok<-r[r$status=='verified',,drop=FALSE]
 buckets<-split(seq_len(nrow(ok)),paste(ok$design,ok$cohort,ok$risk_family,ok$payload,sep='\r'))
 for(bucket in buckets) for(i in bucket) for(j in bucket) if(i!=j) {
  a<-ok[i,];b<-ok[j,]
  if(a$design!=b$design||a$cohort!=b$cohort||a$risk_family!=b$risk_family||a$payload!=b$payload) next
  if(a$minimum_support<b$minimum_support||a$maximum_posterior>b$maximum_posterior+1e-12) next
  aa<-t[t$run_id==a$run_id,,drop=FALSE];bb<-t[t$run_id==b$run_id,,drop=FALSE]
  if(!identical(unname(as.matrix(aa[c('task','component')])),unname(as.matrix(bb[c('task','component')])))) next
  losses<-function(u) {
   if(any(u$status!='ok')||any(!is.finite(c(u$lower,u$upper)))) return(NA_real_)
   if(any(!u$source_identified&!is.finite(u$diagnostic))) return(NA_real_)
   errors<-ifelse(u$source_identified,pmax(0,u$lower-u$reference,u$reference-u$upper),abs(u$diagnostic-u$reference))
   c(u$upper-u$lower,errors)
  }
  wa<-losses(aa);wb<-losses(bb);if(any(!is.finite(c(wa,wb)))) next
  if(all(wa<=wb+1e-12)&&any(wa<wb-1e-12)) dominance[[length(dominance)+1L]]<-data.frame(dominant=a$run_id,dominated=b$run_id,
   scope='Declared compatibility model only; same cohort/payload/tasks; exact risks no worse and all task losses no larger; empirical membership is NOT constrained')
 }
 out<-list(runs=r,task_results=t,diagnostics=d,summary=if(length(summary)) do.call(rbind,summary) else data.frame(),
  dominance=if(length(dominance)) do.call(rbind,dominance) else data.frame(dominant=character(),dominated=character(),scope=character()),
  manifest=list(designs=designs,tasks=tasks,profiles=profiles,repetitions=repetitions,n=n,seed=seed,
   model_version='longanon-independent-1.0',membership_probe=membership,knowledge=knowledge,methods=lapply(methods,function(m) m[c('name','domains','output','reference')]),
   scope='Own simulation laws, shared observed cohorts; no independent patients or universal ranking inferred'))
 if(keep_releases) out$private_bundles<-bundles
 out
}
