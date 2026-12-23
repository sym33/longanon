#' Inspect the method choices and defaults of the common workflow
#'
#' The regular default uses complete-curve values. Its Euclidean metric retains
#' constant level differences; STS explicitly emphasises adjacent slopes over
#' actual time gaps. Native irregular and event routes retain their stated
#' measurement-feature and partition choices. These choices are independent of
#' the private values in the caller's cohort.
#' @param type NULL for all three input types, or regular, irregular, events.
#' @return Data frame with type, method, is_default, emphasis, product, model,
#'   user_role, evidence and requirements. Research variants stay in the separate
#'   method_portfolio() catalogue and are not promoted by their method name.
#' @export
#' @examples
#' anonymize_options("regular")
anonymize_options <- function(type=NULL) {
 options<-data.frame(
  type=c(rep('regular',3),rep('irregular',2),rep('events',4)),
  method=c('euclidean','sts','mdav','farthest','mdav','recurrent','fixed','adaptive','mdav'),
  is_default=c(TRUE,FALSE,FALSE,TRUE,FALSE,TRUE,FALSE,FALSE,FALSE),
  emphasis=c('Complete curve values and level differences',
   'Adjacent slopes over actual time gaps','Whole-curve values with actual sdcMicro grouping',
   'Joint typed histories; temporal features and category/event counts','Joint histories with actual sdcMicro grouping',
   'Common time grid; retain every recorded event','Declared fixed cells with explicit preserved labels',
   'Label-specific adaptive cells with explicit preserved labels','Event-time MDAV with common repair and audit'),
  product=c(rep('regular_centroids',3),rep('joint_possible_history_sets',2),rep('timed_event_intervals',4)),
  model=c(rep('complete_curve_multiplicity',3),rep('whole_block_joint_positive_set_compatibility',2),
   rep('positive_activity_exact_point',4)),stringsAsFactors=FALSE)
 options$user_role<-ifelse(options$is_default,'standard entry','supported alternative')
 options$evidence<-c(rep('Recorded numerical comparisons; curve invariants',3),
  rep('Recorded mixed/numeric cohorts; exact sparse geometry and joint source/reader checks',2),
  'Recorded event application and independent content audits',
  rep('Recorded event comparisons; feasibility depends on preservation choices',3))
 options$requirements<-ifelse(options$method=='mdav','Optional sdcMicro backend; explicit domain contract','Base R; explicit domain contract')
 if(!is.null(type)) {
  type<-match.arg(type,c('regular','irregular','events'))
  options<-options[options$type==type,,drop=FALSE]
 }
 rownames(options)<-NULL
 class(options)<-c('la_anon_options','data.frame')
 options
}

#' Print available methods as a compact choice table
#' @param x Method options returned by anonymize_options().
#' @param ... Arguments passed to print.data.frame().
#' @return Invisibly x; the complete data frame remains available.
#' @export
print.la_anon_options <- function(x,...) {
 d<-x;class(d)<-'data.frame'
 if(!all(c('type','method','is_default','emphasis')%in%names(d))) {
  print.data.frame(d,...);return(invisible(x))
 }
 cat('longanon method choices (* = default)\n')
 shown<-d[c('type','method','emphasis')]
 shown$method<-paste0(ifelse(d$is_default,'* ', '  '),d$method)
 args<-list(...);if(is.null(args$row.names))args$row.names<-FALSE
 do.call(print.data.frame,c(list(x=shown),args))
 cat('Use method = "name" in anonymize(). Full product/model fields remain in this data frame.\n')
 invisible(x)
}

la_anonymize_history <- function(data,type,k,confidence,method,tasks,breaks,control,return_audit) {
 type<-match.arg(type,c('regular','irregular','events'))
 choices<-anonymize_options(type)
 if(is.null(method))method<-choices$method[choices$is_default]
 method<-match.arg(method,choices$method)
 if(!is.list(control)||length(control)&&(is.null(names(control))||anyNA(names(control))||
  any(!nzchar(names(control)))||anyDuplicated(names(control))))stop('control must be a uniquely named list.')
 call<-function(fun,args) {
  unknown<-setdiff(names(control),setdiff(names(formals(fun)),names(args)))
  if(length(unknown))stop('Unsupported control for ',type,': ',paste(unknown,collapse=', '),call.=FALSE)
  do.call(fun,c(args,control))
 }
 if(type=='regular') {
  x<-assert_data(data,'regular')
  finish<-function(out) {
   p<-attr(data,'preparation',exact=TRUE)
   if(is.null(p))return(out)
   if(!is.character(p$time_unit)||length(p$time_unit)!=1L||is.na(p$time_unit)||!nzchar(p$time_unit)||
      !is.character(p$protection_unit)||length(p$protection_unit)!=1L||is.na(p$protection_unit)||
      !p$protection_unit%in%c('person','case'))stop('Invalid prepared input clock or protection-unit declaration.')
   attach_units<-function(r) {
    r$parameters$time_unit<-p$time_unit;r$parameters$protection_unit<-p$protection_unit;r
   }
   if(return_audit)out$release<-attach_units(out$release)else out<-attach_units(out)
   out
  }
  if(!is.null(tasks)||!is.null(breaks))stop('Regular curves are analysed after release; declare queries in analyse_anon().')
  if(!is.null(confidence)&&!identical(as.numeric(confidence),1))
   stop('Regular centroid output uses complete-curve multiplicity. Use confidence=1 or omit it.')
  if(length(control))stop('Regular whole-curve methods require no additional control fields.')
  if(method=='mdav')return(finish(anonymize_sdc(x,k=k,method='mdav',return_audit=return_audit)))
  return(finish(anonymize_trajectories(x,k=k,distance=method,return_audit=return_audit)))
 }
 if(type=='irregular') {
  x<-la_assert_clinical(data)
  if(!is.null(breaks))stop('Native measurements use their recorded clocks; breaks is for event histories.')
  if(is.null(confidence))confidence<-if('sensitive'%in%names(x$subjects)).8 else 1
  args<-list(x=x,k=k,confidence=confidence,method=method,tasks=tasks,return_audit=return_audit)
  if(!'payload'%in%names(control))args$payload<-'complete'
  if(!'feature_window'%in%names(control)&&nrow(x$episodes)) {
   extent<-range(c(x$episodes$start,x$episodes$end))
   if(length(extent)==2&&all(is.finite(extent))&&diff(extent)>0)args$feature_window<-extent
  }
  if(!'sensitive'%in%names(x$subjects)&&!'sensitive'%in%names(control))
   args$sensitive<-stats::setNames(rep('unspecified',nrow(x$subjects)),x$subjects$id)
  if(!'features'%in%names(control))args$features<-'temporal'
  return(call(anonymize_measurements,args))
 }
 if(!inherits(data,'la_event_cohort'))stop('Event histories require event_cohort(); longitudinal_events() projects native events explicitly.')
 if(!is.null(tasks))stop('Event questions are supplied to analyse_anon(); producers receive no query list.')
 if(is.null(breaks))stop('Supply public event breaks, for example breaks=0:300.')
 if(is.null(confidence))confidence<-.8
 args<-list(x=data,breaks=breaks,k=k,confidence=confidence,return_audit=return_audit)
 if(method=='recurrent')return(call(anonymize_recurrent_events,args))
 args$partition<-method
 call(anonymize_temporal_events,args)
}

la_product_coordinates <- function(x) {
 a<-audit_anonymized(x)
 if(!isTRUE(a$passed))stop('Actual public product audit failed.')
 value<-function(z,default=NA_real_)if(is.null(z))default else z
 if(inherits(x,'la_release')) {
  product<-'regular_centroids';model<-'complete_curve_multiplicity'
  method<-x$method;grouping<-if(x$method=='native_mdav_sts')'adjacent slopes' else 'complete curve values'
  units<-a$units;clock<-paste(c('recorded common grid',x$parameters$time_unit),collapse='; ');records<-nrow(x$data)
 } else if(inherits(x,'la_tabular_release')) {
  product<-'numeric_centroids';model<-'complete_numeric_profile_and_category'
  method<-x$parameters$method;grouping<-'selected numeric variables'
  units<-nrow(x$data);clock<-'cross-section';records<-nrow(x$data)
 } else if(inherits(x,'la_measurement_release')) {
  product<-if(inherits(x,'la_history_release'))'joint_possible_history_sets'else 'possible_measurement_sets'
  model<-if(inherits(x,'la_history_release'))'whole_block_joint_positive_set_compatibility'else 'whole_block_positive_set_compatibility'
  method<-x$method;grouping<-paste(x$parameters$features,'measurement features')
  if(inherits(x,'la_history_release')) {
   routes<-x$parameters$category_routes
   category<-if(is.null(routes))'applied category route unrecorded' else if(identical(routes,'none'))
    'category ceiling disabled' else paste('category routes',paste(routes,collapse=' / '))
   grouping<-paste(value(x$parameters$mixed_metric,'standardized_counts'),x$parameters$features,'mixed features.',category)
  }
  units<-nrow(x$subjects);clock<-paste(x$time_reference,x$time_unit);records<-nrow(x$cells)
  if(inherits(x,'la_history_release'))records<-sum(vapply(x[c('cells','categorical_cells','event_cells','event_attribute_cells','episode_cells','metadata_cells')],nrow,integer(1)))
  if(inherits(x,'la_tabular_set_release')) {
   product<-'joint_numeric_categorical_table_sets';clock<-'cross-section; technical cell index, no time axis'
  }
 } else if(inherits(x,c('la_temporal_release','la_temporal_index'))) {
  product<-'timed_event_intervals';model<-'positive_activity_exact_point'
  method<-value(x$method,'temporal_index');grouping<-value(x$parameters$partition,'indexed event intervals')
  units<-nrow(x$subjects);clock<-paste(c(x$parameters$clock,x$parameters$time_unit),collapse='; ')
  records<-if(inherits(x,'la_temporal_index'))nrow(la_expand_temporal_index(x)$events) else nrow(x$events)
 } else {
  product<-if(inherits(x,'la_interval_synopsis'))'overlap_synopsis' else 'paired_interval_bounds'
  model<-'complete_interval_signature_and_category'
  method<-x$parameters$method;grouping<-value(x$parameters$grouping,'paired interval ranges')
  units<-nrow(x$subjects);clock<-paste('recorded paired endpoints',x$parameters$time_unit)
  records<-if(is.null(x$intervals))NA_integer_ else nrow(x$intervals)
 }
 data.frame(product=product,method=method,grouping=grouping,model=model,units=units,public_records=records,
  requested_support=x$privacy$k,achieved_support=a$minimum_support,
  category_ceiling=value(x$privacy$confidence),
  largest_category_share=value(a$maximum_posterior,value(a$maximum_sensitive_proportion)),
  knowledge_length=value(x$privacy$L),vacuous=isTRUE(a$vacuous),
  clock=value(clock,'declared recorded clock'),
  stringsAsFactors=FALSE)
}

la_point_readout <- function(x,queries) {
 tasks<-la_task_list(queries)
 d<-x$data;numeric_table<-inherits(x,'la_tabular_release')
 rows<-lapply(tasks,function(t) {
  if(!t$kind%in%c('mean','slope','change')||!is.null(t$contrast)||!is.null(t$episode)||
   !is.null(t$analysis))stop('Point readouts accept observed mean, slope and change tasks without episode or stratum contrasts.')
  summary<-if(is.null(t$options$summary))'mean' else t$options$summary
  if(!is.character(summary)||length(summary)!=1L||!summary%in%c('mean','sd','fraction_above')||
   any(!names(t$options)%in%c('summary','threshold')))stop('Point summary is mean, sd or fraction_above.')
  if(summary=='fraction_above') {
   scalar(t$options$threshold,'fraction threshold',-Inf,FALSE,FALSE)
  } else if(!is.null(t$options$threshold))stop('Point threshold belongs to fraction_above.')
  if(numeric_table) {
   if(t$kind!='mean'||!identical(as.numeric(t$window),c(0,Inf))||!t$variable%in%x$parameters$variables)
    stop('Numeric tables accept full-column mean tasks, with an optional distribution summary.')
   v<-d[[t$variable]]
  } else {
   if(!identical(t$variable,'value'))stop('Common-grid la_data uses variable="value".')
   v<-vapply(split(d,d$id),function(z) {
    a<-z[z$time>=t$window[1L]&z$time<t$window[2L],,drop=FALSE]
    if(!nrow(a))return(NA_real_)
    switch(t$kind,mean=mean(a$value),slope={
     dt<-a$time-mean(a$time);den<-sum(dt^2)
     if(any(!is.finite(dt))||!is.finite(den))stop('Slope computation overflow; rescale the recorded time unit.')
     if(den>0)sum(dt*(a$value-mean(a$value)))/den else NA_real_
    },change={
     b<-z[z$time>=t$baseline[1L]&z$time<t$baseline[2L],,drop=FALSE]
     if(nrow(b))mean(a$value)-mean(b$value) else NA_real_
    })
   },numeric(1))
  }
  if(any(is.infinite(v)|is.nan(v)))stop('Observed statistic overflow; rescale the numeric input.')
  good<-is.finite(v);n<-sum(good)
  estimate<-if(!n)NA_real_ else switch(summary,mean=mean(v[good]),sd=stats::sd(v[good]),
   fraction_above=mean(v[good]>t$options$threshold))
  if(is.infinite(estimate)||is.nan(estimate))stop('Point summary overflow; rescale the numeric input.')
  data.frame(query=t$name,component=paste(t$kind,summary,sep='_'),estimate=estimate,
   lower=NA_real_,upper=NA_real_,width=NA_real_,eligible_units=n,
   interpretation='released_point_statistic',status=if(is.finite(estimate))'ok' else 'insufficient_observations')
 })
 do.call(rbind,rows)
}

#' Analyse the typed public product of an anonymisation workflow
#'
#' Provides a common result table together with an actual-content protection
#' audit. Point statistics describe the released curves/table. Identification
#' bounds describe recorded source statistics through the public interval/set
#' contract. These interpretations are explicit in every result row.
#' @section Read the answers table:
#' `estimate` reports a statistic of released points when applicable.
#' `lower` and `upper` give the possible limits for an identified source
#' statistic, with `width = upper - lower`. A zero width means that the
#' release determines this answer for the named question. For a fraction,
#' width 0.25 corresponds to 25 percentage points. `eligible_units` gives
#' its denominator or the number of units contributing to a scalar statistic.
#' `interpretation` and `status` describe the result and its scope. These
#' limits reflect the published information for the observed cohort.
#' Population inference requires a separate sampling or observation model.
#'
#' @seealso [longanon-workflows], [compare_anon()], [temporal_query()],
#'   [longitudinal_task()], [evaluate_interval_product()]
#' @param x Public product. Private release/audit bundles are rejected.
#' @param queries Supported longitudinal_task definitions for point/native-set
#'   products, temporal_query definitions for events, or named interval queries.
#'   NULL selects all previously declared measurement tasks or numeric columns.
#'   Point task options can specify summary="mean", "sd" or "fraction_above";
#'   the last also requires a finite threshold.
#' @param max_states State budget for event-pattern evaluation.
#' @param thresholds For measurement-set products, a named list mapping
#'   published tasks without stratum contrasts to distinct finite cutoffs.
#'   Each row bounds the fraction of eligible units whose recorded statistic
#'   is at or above the cutoff. Bounds use the published eligible counts and
#'   attained extrema, with both endpoints included. With thresholds supplied,
#'   set queries explicitly to include ordinary task answers in the same table.
#'   Cutoffs can be chosen after release. The task, clock and eligibility
#'   stay as declared in the saved product.
#' @return la_anon_analysis with answers, protection coordinates and typed native
#'   results. Only the public product enters this calculation.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:8,each=4),time=rep(0:3,8),value=1:32))
#' r <- anonymize(x,type="regular",k=2)
#' q <- longitudinal_task("change","change",variable="value",
#'                        baseline=c(0,2),window=c(2,4))
#' analyse_anon(r,q)
analyse_anon <- function(x,queries=NULL,max_states=1000000L,thresholds=NULL) {
 if(is.list(x)&&all(c('release','audit')%in%names(x)))
  stop('Use analyse_anon(x$release, queries). Keep x$audit private; it contains source correspondence.',call.=FALSE)
 if(!is.null(thresholds)&&!inherits(x,'la_measurement_release'))
  stop('Thresholds require a measurement-set product with published task extrema and eligible counts.',call.=FALSE)
 if(is.null(queries)&&inherits(x,'la_release'))
  stop('Choose a question, for example longitudinal_task("mean", "mean", variable="value"), then call analyse_anon(x, question).',call.=FALSE)
 if(is.null(queries)&&inherits(x,c('la_temporal_release','la_temporal_index')))
  stop('Choose an event question with temporal_query(), for example temporal_query("purchase", c(0, 90)), then call analyse_anon(x, list(first90=question)).',call.=FALSE)
 coordinates<-la_product_coordinates(x)
 native<-NULL
 if(inherits(x,c('la_release','la_tabular_release'))) {
  if(is.null(queries)&&inherits(x,'la_tabular_release'))
   queries<-lapply(x$parameters$variables,function(v)longitudinal_task('mean',v,variable=v))
  answers<-la_point_readout(x,queries)
 } else if(inherits(x,'la_measurement_release')) {
  tasks<-x$parameters$tasks
  if(!length(tasks))stop('This release has no declared statistic tasks. Create a longitudinal_task() and pass tasks=task to anonymize(); then analyse_anon(release) can read its bounds.',call.=FALSE)
  if(!is.null(queries)) {
   chosen<-la_task_list(queries)
   for(name in names(chosen))if(is.null(tasks[[name]])||!identical(tasks[[name]],chosen[[name]]))
    stop('Measurement analysis requires the task definition declared in this product: ',name)
   tasks<-chosen
  }
  if (is.null(thresholds) || !is.null(queries)) {
   native<-measurement_task_intervals(x);z<-native[match(names(tasks),native$task),,drop=FALSE]
   answers<-data.frame(query=z$task,component=vapply(tasks,function(t)t$kind,character(1)),
    estimate=NA_real_,lower=z$lower,upper=z$upper,width=z$upper-z$lower,
    eligible_units=z$eligible_units,interpretation=z$interval_type,status=z$status,row.names=NULL)
  }
  if (!is.null(thresholds)) {
   threshold_rows <- la_threshold_answers(x,thresholds)
   if (is.null(queries)) answers <- threshold_rows else {
    answers$task <- answers$query
    answers$threshold <- NA_real_
    answers <- rbind(answers,threshold_rows)
   }
  }
 } else if(inherits(x,c('la_temporal_release','la_temporal_index'))) {
  native<-assess_temporal_release(x,queries,max_states=max_states)
  z<-native$answers
  answers<-data.frame(query=z$query,component='temporal_fraction',estimate=NA_real_,
   lower=z$lower,upper=z$upper,width=z$width,eligible_units=coordinates$units,
   interpretation='recorded_cohort_identification',status='ok')
 } else {
  native<-evaluate_interval_product(x,queries);z<-native$answers
  answers<-data.frame(query=z$query,component=z$type,estimate=NA_real_,lower=z$lower,
   upper=z$upper,width=z$width,eligible_units=z$eligible_units,
   interpretation='recorded_cohort_identification',status=z$status)
 }
 structure(list(answers=answers,protection=coordinates,queries=queries,native=native),class='la_anon_analysis')
}

#' Compare observed public analysis profiles
#'
#' Returns one row per product and question, retaining the product-specific
#' protection model, achieved support, clock and answer interpretation.
#' Use a common cohort, clock and question when comparing candidates.
#' Interpret achieved support under each row's protection model. For
#' identification bounds, compare widths in the same units for the same
#' question. For point releases, compare the statistics the recipient can
#' compute and use a private reference to assess preservation.
#' @seealso [analyse_anon()], [audit_anonymized()], [longanon-workflows]
#' @param releases Uniquely named list of public products.
#' @param queries Shared typed query definitions, as in analyse_anon.
#' @param max_states Event-pattern computation budget.
#' @param thresholds Shared published-task cutoffs, as in analyse_anon.
#' @return Data frame of observed coordinates and question-level results.
#' @export
compare_anon <- function(releases,queries=NULL,max_states=1000000L,thresholds=NULL) {
 if(!is.list(releases)||!length(releases)||is.null(names(releases))||anyNA(names(releases))||
  any(!nzchar(names(releases)))||anyDuplicated(names(releases)))stop('Supply uniquely named public products.')
 do.call(rbind,lapply(names(releases),function(name) {
  z<-analyse_anon(releases[[name]],queries,max_states=max_states,thresholds=thresholds)
  cbind(release=name,z$protection[rep(1L,nrow(z$answers)),,drop=FALSE],z$answers,row.names=NULL)
 }))
}

#' Print an observed public analysis profile
#' @param x Public analysis profile.
#' @param ... Unused.
#' @return Invisibly x.
#' @export
print.la_anon_analysis <- function(x,...) {
 p<-x$protection
 cat('longanon public analysis:',p$product,'\n')
 cat('Method:',p$method,'| Grouping:',p$grouping,'\n')
 cat('Model:',p$model,'\n')
 cat('Units:',p$units,'| Achieved support:',p$achieved_support,'| Requested:',p$requested_support,'\n')
 if(is.finite(p$knowledge_length))cat('Positive-knowledge length:',p$knowledge_length,'\n')
 if(is.finite(p$largest_category_share))cat('Largest category share:',
  format(p$largest_category_share,digits=3),'| Ceiling:',format(p$category_ceiling,digits=3),'\n')
 if(p$vacuous)cat('Observed event content: empty\n')
 cat('Clock:',p$clock,'\n')
 columns<-c('query',if(any(is.finite(x$answers$estimate)))'estimate',
  if(any(is.finite(x$answers$lower)))c('lower','upper','width'),'eligible_units')
 print(x$answers[columns],row.names=FALSE)
 cat('Answer meaning:',paste(unique(x$answers$interpretation),collapse='; '),'\n')
 if(any(is.finite(x$answers$width)))
  cat('Read bounds: lower <= source statistic <= upper; width = upper - lower. Width 0 means an exact answer for this question.\n')
 cat('eligible_units is the denominator for each answer. Support counts compatible outputs under the stated model; it is not an attack probability.\n')
 invisible(x)
}
