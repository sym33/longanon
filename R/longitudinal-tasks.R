#' Declare a domain-independent scientific task
#'
#' Numeric means, slopes and changes describe equal-unit-weighted OBSERVED
#' statistics, not latent or causal coefficients. Windows are left closed and
#' right open. Replicate rows retain their observation weight. Event clocks use
#' elapsed time since the original first recorded event. Forecast and survival
#' adapters require compatible point histories; interval sets are never replaced
#' by midpoints. Custom callbacks must return the documented result columns.
#' @param kind Mean, slope, change, category_fraction, record_count, event_time, event_fraction, event_rate, path,
#'   forecast, survival or custom.
#' @param name Unique public task identifier.
#' @param variable Measurement variable; category_fraction uses a categorical variable.
#' @param window Numeric lower/upper time bounds; upper may be Inf.
#' @param baseline Earlier nonoverlapping window for change.
#' @param event Target event label.
#' @param threshold Nonnegative strict-below threshold for event_fraction.
#' @param path Ordered nonempty event-label vector.
#' @param episode Optional positive ordinal episode index for numeric/survival tasks.
#' @param contrast Optional two public stratum levels: first mean minus second.
#' @param options category_fraction requires level. record_count requires
#'   table="measurements" or "events" and counts all recorded rows in the
#'   window (including explicit missing statuses). Optional variable/event
#'   restricts that count. Other named options are for forecast or survival; forecast needs origins,
#'   horizons and target_window, survival needs grid. Test data are supplied in
#'   evaluate_longitudinal_tasks(context=list(test=...)), not hidden in a task.
#' @param analysis Callback(original,candidate,task,context) for custom tasks.
#' @return A public la_longitudinal_task, containing no source observations.
#' @export
longitudinal_task <- function(kind=c('mean','slope','change','category_fraction','record_count','event_time','event_fraction',
 'event_rate','path','forecast','survival','custom'),name=kind,variable=NULL,window=c(0,Inf),
 baseline=NULL,event=NULL,threshold=NULL,path=NULL,episode=NULL,contrast=NULL,
 options=list(),analysis=NULL) {
 kind<-match.arg(kind);if(length(name)>1L) name<-kind
 one<-function(v) is.character(v)&&length(v)==1L&&!is.na(v)&&nzchar(v)
 bounds<-function(v) is.numeric(v)&&!is.complex(v)&&length(v)==2L&&!anyNA(v)&&is.finite(v[1L])&&v[2L]>v[1L]
 if(!one(name)||!bounds(window)) stop('Require a task name and increasing time window.')
 if(kind%in%c('mean','slope','change','category_fraction','forecast')&&!one(variable)) stop('Measurement/forecast task requires a variable.')
 if(kind=='change'&&(!bounds(baseline)||baseline[2L]>window[1L])) stop('Change needs an earlier nonoverlapping baseline window.')
 if(kind%in%c('event_time','event_fraction','event_rate','survival')&&!one(event)) stop('Task requires an event label.')
 if(kind=='event_fraction') scalar(threshold,'threshold',0,FALSE,FALSE)
 if(kind=='event_rate'&&!all(is.finite(window))) stop('Rate needs a finite declared exposure window.')
 if(kind=='path'&&(!is.character(path)||!length(path)||anyNA(path)||any(!nzchar(path)))) stop('Declare an ordered path.')
 if(!is.null(episode)) scalar(episode,'episode',1,TRUE,FALSE)
 if(!is.null(contrast)&&(!is.character(contrast)||length(contrast)!=2L||anyNA(contrast)||anyDuplicated(contrast))) stop('Contrast needs two distinct stratum levels.')
 if(!is.null(contrast)&&!kind%in%c('mean','slope','change','category_fraction','record_count')) stop('Built-in contrasts require an observed scalar-statistic task.')
 if(!is.null(episode)&&!kind%in%c('mean','slope','change','category_fraction','record_count','survival')) stop('Episode selection is supported for measurement/count and endpoint tasks; event patterns use explicit common-clock windows.')
 if(kind%in%c('event_time','event_fraction','forecast','survival')&&!identical(as.numeric(window),c(0,Inf))) stop('This task uses its full first-event history or explicit forecast/endpoint options, not a window filter.')
 if(!is.null(baseline)&&kind!='change') stop('Baseline is only used by change tasks.')
 if(!is.list(options)||length(options)&&(is.null(names(options))||anyDuplicated(names(options)))) stop('Options must be a named list.')
 if(kind=='category_fraction'&&(!identical(names(options),'level')||!is.character(options$level)||length(options$level)!=1||is.na(options$level))) stop('category_fraction requires options=list(level="category").')
 if(kind=='record_count'&&(!identical(names(options),'table')||!one(options$table)||!options$table%in%c('measurements','events'))) stop('record_count requires options=list(table="measurements") or table="events".')
 if(kind=='record_count'&&(!is.null(variable)&&(!one(variable)||options$table!='measurements')||
    !is.null(event)&&(!one(event)||options$table!='events'))) stop('record_count variable/event must match its declared table.')
 if(kind=='forecast'&&!all(c('origins','horizons','target_window')%in%names(options))) stop('Forecast needs origins, horizons and target_window.')
 if(kind=='survival'&&is.null(options$grid)) stop('Survival needs an explicit grid.')
 if(kind=='custom'&&!is.function(analysis)) stop('Custom task requires an analysis callback.')
 structure(list(kind=kind,name=name,variable=variable,window=window,baseline=baseline,
  event=event,threshold=threshold,path=path,episode=episode,contrast=contrast,options=options,analysis=analysis),class='la_longitudinal_task')
}

la_task_list <- function(tasks) {
 if(inherits(tasks,'la_longitudinal_task')) tasks<-list(tasks)
 if(!is.list(tasks)||!length(tasks)||any(!vapply(tasks,inherits,logical(1),'la_longitudinal_task'))) stop('Provide nonempty longitudinal tasks.')
 ids<-vapply(tasks,function(t) t$name,character(1));if(anyDuplicated(ids)) stop('Task names must be unique.')
 names(tasks)<-ids;tasks
}
la_public_strata <- function(x,strata=NULL) {
 ids<-x$subjects$id
 if(is.null(strata)) return(stats::setNames(rep('all',length(ids)),ids))
 if(is.character(strata)&&length(strata)==1L&&strata%in%names(x$subjects)) {
  v<-as.character(x$subjects[[strata]]);if(anyNA(v)||any(!nzchar(v))) stop('Public strata column must be complete and nonempty.')
  return(stats::setNames(v,ids))
 }
 if(!is.atomic(strata)||is.null(names(strata))||anyNA(strata)||anyDuplicated(names(strata))||!setequal(names(strata),ids)) stop('Supply a subject column name or complete named strata.')
 stats::setNames(as.character(strata[ids]),ids)
}
la_task_values <- function(x,t) {
 x<-la_assert_clinical(x)
 if(!t$kind%in%c('mean','slope','change','category_fraction','record_count')) stop('This task has no scalar unit-statistic representation.')
 if(t$kind!='record_count') {
  at<-match(t$variable,x$dictionary$variable)
  if(is.na(at)||((x$dictionary$kind[at]=='categorical')!=(t$kind=='category_fraction')))
   stop('Task variable kind does not match the declared statistic.')
 }
 if(t$kind=='record_count') {
  m<-if(t$options$table=='events')x$events else x$measurements
  if(!is.null(t$variable)) {
   if(!t$variable%in%x$dictionary$variable)stop('Unknown record_count measurement variable.')
   m<-m[m$variable==t$variable,,drop=FALSE]
  }
  if(!is.null(t$event))m<-m[m$event==t$event,,drop=FALSE]
 } else m<-x$measurements[x$measurements$variable==t$variable&x$measurements$status=='observed',,drop=FALSE]
 ep<-x$episodes;ord<-la_history_ordinal(x)
 if(!is.null(t$episode)) m<-m[ord[match(m$episode_id,ep$episode_id)]==t$episode,,drop=FALSE]
 id<-ep$id[match(m$episode_id,ep$episode_id)];answer<-stats::setNames(rep(NA_real_,nrow(x$subjects)),x$subjects$id)
 if(t$kind=='record_count') {
  at<-m$time>=t$window[1]&m$time<t$window[2]
  return(stats::setNames(as.numeric(tabulate(match(id[at],x$subjects$id),nbins=nrow(x$subjects))),x$subjects$id))
 }
 index<-split(seq_len(nrow(m)),factor(match(id,x$subjects$id),levels=seq_len(nrow(x$subjects))))
 for(j in seq_along(x$subjects$id)) {
  i<-x$subjects$id[j];d<-m[index[[j]],,drop=FALSE];a<-d[d$time>=t$window[1L]&d$time<t$window[2L],,drop=FALSE]
  if(!nrow(a)&&t$kind!='record_count') next
  value<-switch(t$kind,record_count=as.numeric(nrow(a)),category_fraction=mean(a$label==t$options$level),mean=mean(a$value),slope={
   dt<-a$time-mean(a$time);if(sum(dt^2)>0) sum(dt*(a$value-mean(a$value)))/sum(dt^2) else NA_real_
  },change={b<-d[d$time>=t$baseline[1L]&d$time<t$baseline[2L],,drop=FALSE];if(nrow(b)) mean(a$value)-mean(b$value) else NA_real_})
  if(!is.na(value)&&!is.finite(value)) stop('Observed task statistic overflow.')
  answer[i]<-value
 }
 answer
}
la_task_mean <- function(v,s,t) {
 if(is.null(t$contrast)) return(if(any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_)
 a<-v[s==t$contrast[1L]&is.finite(v)];b<-v[s==t$contrast[2L]&is.finite(v)]
 if(length(a)&&length(b)) mean(a)-mean(b) else NA_real_
}
la_task_row <- function(t,reference=NA_real_,estimate=NA_real_,lower=NA_real_,upper=NA_real_,
 interval_type='none',source_identified=FALSE,original_units=NA_integer_,eligible_units=NA_integer_,
 status='ok',scope='',component=t$kind,diagnostic=NA_real_) {
 data.frame(task=t$name,component=component,reference=reference,estimate=estimate,lower=lower,upper=upper,
  interval_type=interval_type,source_identified=source_identified,original_units=original_units,
  eligible_units=eligible_units,status=status,diagnostic=diagnostic,scope=scope,stringsAsFactors=FALSE)
}
la_task_bound_mean <- function(b,t) {
 one<-function(d) {
  d<-d[d$eligible>0,,drop=FALSE]
  if(!nrow(d)) return(c(lower=NA_real_,upper=NA_real_))
  c(lower=sum(d$eligible*d$lower)/sum(d$eligible),upper=sum(d$eligible*d$upper)/sum(d$eligible))
 }
 if(is.null(t$contrast)) return(one(b))
 a<-one(b[b$stratum==t$contrast[1L],,drop=FALSE]);z<-one(b[b$stratum==t$contrast[2L],,drop=FALSE])
 c(lower=unname(a[1L]-z[2L]),upper=unname(a[2L]-z[1L]))
}

#' Evaluate public task definitions against compatible longitudinal outputs
#'
#' Returns a PRIVATE evaluation table. Numeric generalized-set releases must
#' explicitly include the SAME declared task; source eligibility counts are
#' published only per whole block, never as individual eligibility labels.
#' Bounds use those counts, not private selection of an unobservable subset.
#' Event paths distinguish retained-history frequency from the original target.
#' No midpoint estimate or naive sampling CI is invented for interval output.
#' @param original Native original history.
#' @param candidate NULL for original controls; native point history; measurement
#'   release bundle; or temporal event bundle with private correspondence.
#' @param tasks One task or list of uniquely named tasks.
#' @param strata NULL, a subject column name, or complete named public strata.
#'   Contrasts use these levels. Measurement release must use the same strata.
#' @param context Extra explicit context; test holds an independent native
#'   test cohort for forecast tasks. No simulator truth is supplied implicitly.
#' @return Private task table with reference, public estimate if available,
#'   identification bounds, denominator, source-target flag and status.
#' @export
evaluate_longitudinal_tasks <- function(original,candidate=NULL,tasks,strata=NULL,context=list()) {
 x<-la_assert_clinical(original);tasks<-la_task_list(tasks);s<-la_public_strata(x,strata)
 r<-if(is.list(candidate)&&!is.null(candidate$release)) candidate$release else candidate
 if(inherits(r,'la_measurement_release')) la_validate_measurement_source(x,candidate)
 n<-nrow(x$subjects)
 rows<-lapply(tasks,function(t) tryCatch({
  if(t$kind%in%c('mean','slope','change','category_fraction','record_count')) {
   v<-la_task_values(x,t);ref<-la_task_mean(v,unname(s),t);eligible<-sum(is.finite(v)&(is.null(t$contrast)|s%in%t$contrast))
   if(inherits(r,'la_measurement_release')) {
    audit_measurements(r)
    if(is.null(r$parameters$tasks[[t$name]])||!identical(t,r$parameters$tasks[[t$name]]))
     return(la_task_row(t,ref,original_units=n,eligible_units=eligible,status='unsupported_output',scope='Task was not declared in this released payload.'))
    if(!is.list(candidate$audit)||!identical(unname(candidate$audit$strata[x$subjects$id]),unname(s))) stop('Task strata do not match the private source/release contract.')
    b<-r$task_bounds[r$task_bounds$task==t$name,,drop=FALSE];z<-la_task_bound_mean(b,t)
    la_task_row(t,ref,lower=z[1L],upper=z[2L],interval_type='identification',source_identified=is.finite(ref)&&all(is.finite(z)),
     original_units=n,eligible_units=eligible,status=if(is.finite(ref)&&all(is.finite(z))) 'ok' else 'no_eligible_units',
     scope='Fixed observed unit-statistic population; published block eligibility counts; no sampling confidence claim')
   } else if(is.null(r)||inherits(r,'la_clinical_history')) {
    y<-if(is.null(r)) x else la_assert_clinical(r);w<-la_task_values(y,t);sy<-la_public_strata(y,strata)
    value<-la_task_mean(w,unname(sy),t)
    la_task_row(t,ref,value,value,value,'point',is.null(r)||identical(x,y),n,eligible,
     if(is.finite(value)) 'ok' else 'no_eligible_units',scope='Observed equal-unit statistic; point output; no sampling CI')
   } else la_task_row(t,ref,original_units=n,eligible_units=eligible,status='unsupported_output',scope='Numeric task requires native point data or a declared measurement-set task.')
  } else if(t$kind%in%c('event_time','event_fraction','event_rate','path')) {
   sensitive<-if('sensitive'%in%names(x$subjects)) stats::setNames(as.character(x$subjects$sensitive),x$subjects$id) else stats::setNames(rep('unspecified',n),x$subjects$id)
   p<-longitudinal_events(x,sensitive,1e-6,ties='source_order',attributes='error',measurements='error',episode_policy='person_clock')$cohort
   a<-tlkc_source(p);time<-tlkc_original_relative_times(p,a)
   if(is.null(r)||inherits(r,'la_clinical_history')) {
    if(!is.null(r)&&!identical(x,la_assert_clinical(r))) stop('Point event adapter currently supports the original control; transformed points need explicit correspondence.')
    if(t$kind=='path') {
     value<-mean(vapply(a$subjects$id,function(id) sequence_contains(a$events$event[a$events$id==id&time>=t$window[1L]&time<t$window[2L]],t$path),logical(1)))
     return(la_task_row(t,value,value,value,value,'point',TRUE,n,n,scope='Original full-roster observed path frequency'))
    }
    at<-which(a$events$event==t$event)
    if(t$kind=='event_rate') value<-sum(time[at]>=t$window[1L]&time[at]<t$window[2L])/n/diff(t$window) else {
     at<-at[!duplicated(a$events$id[at])];value<-if(!length(at)) NA_real_ else if(t$kind=='event_time') mean(time[at]) else mean(time[at]<t$threshold)
    }
    return(la_task_row(t,value,value,value,value,'point',is.finite(value),n,if(t$kind=='event_rate') n else length(at),
     if(is.finite(value)) 'ok' else 'no_eligible_units',scope='Original observed event task; first-record clock'))
   }
   if(!inherits(r,'la_temporal_release')||is.null(candidate$audit)) return(la_task_row(t,original_units=n,status='unsupported_output',scope='Event task needs temporal output and private correspondence.'))
   # This validates the complete correspondence even for a path-only task.
   target<-if(t$kind=='path') t$path[1L] else t$event
   u<-evaluate_temporal_events(p,candidate,target,thresholds=if(t$kind=='event_fraction') t$threshold else numeric(),probabilities=numeric())
   b<-la_temporal_source(r);preserved<-r$parameters$preserve
   if(t$kind=='path') {
    original_count<-sum(vapply(a$subjects$id,function(id) sequence_contains(a$events$event[a$events$id==id&time>=t$window[1L]&time<t$window[2L]],t$path),logical(1)))
    definite<-b$events$time_lower>=t$window[1L]&b$events$time_upper<=t$window[2L]
    possible<-b$events$time_lower<t$window[2L]&b$events$time_upper>t$window[1L]
    count<-function(at) sum(vapply(b$subjects$id,function(id) sequence_contains(b$events$event[b$events$id==id&at],t$path),logical(1)))
    em<-candidate$audit$event_map;retained<-a$events[em$source_row,,drop=FALSE];rt<-time[em$source_row]
    actual<-sum(vapply(a$subjects$id,function(id) sequence_contains(retained$event[retained$id==id&rt>=t$window[1L]&rt<t$window[2L]],t$path),logical(1)))/n
    source<-all(t$path%in%preserved)
    return(la_task_row(t,original_count/n,if(count(definite)==count(possible)) count(definite)/n else NA_real_,count(definite)/n,count(possible)/n,
     'identification',source,n,n,scope=if(source) 'Original full-roster path; all path activities preserved' else 'RETAINED history path only; source path may have been lost',diagnostic=actual))
   }
   source<-t$event%in%preserved
   if(t$kind=='event_rate') {
    at<-a$events$event==t$event;ref<-sum(at&time>=t$window[1L]&time<t$window[2L])/n/diff(t$window)
    d<-b$events[b$events$event==t$event,,drop=FALSE]
    lo<-sum(d$time_lower>=t$window[1L]&d$time_upper<=t$window[2L])/n/diff(t$window)
    hi<-sum(d$time_lower<t$window[2L]&d$time_upper>t$window[1L])/n/diff(t$window)
    return(la_task_row(t,ref,lower=lo,upper=hi,interval_type='identification',source_identified=source,original_units=n,eligible_units=n,
     scope=if(source) 'Observed count per fixed public time and complete unit; not a latent recurrent-event hazard' else 'Retained observed rate only'))
   }
   if(t$kind=='event_time') {ref<-u$mean$original;lo<-u$mean$lower;hi<-u$mean$upper} else {ref<-u$cdf$original;lo<-u$cdf$lower;hi<-u$cdf$upper}
   la_task_row(t,ref,lower=lo,upper=hi,interval_type='identification',source_identified=source&&u$coverage$fixed_target_identified,
    original_units=n,eligible_units=u$coverage$original_target_cases,
    status=if(source&&u$coverage$fixed_target_identified) 'ok' else 'not_identified',scope='Original first-event target; requires public activity preservation, no causal interpretation')
  } else if(t$kind=='forecast') {
   if(!is.null(r)&&!inherits(r,'la_clinical_history')) return(la_task_row(t,original_units=n,status='unsupported_output',scope='Forecast learner requires point histories; interval midpoints are prohibited.'))
   if(!inherits(context$test,'la_clinical_history')) stop('Forecast needs an independent native test cohort in context$test.')
   z<-do.call(clinical_forecast,c(list(original=x,test=context$test,variable=t$variable,candidate=r),t$options))
   # Keep the native task detail; the adapter reports the explicitly named RMSE.
   metrics<-z$metrics
   do.call(rbind,lapply(seq_len(nrow(metrics)),function(i) la_task_row(t,reference=metrics$original_rmse[i],estimate=metrics$candidate_rmse[i],original_units=metrics$total_test_units[i],eligible_units=metrics$eligible_test_units[i],
    status=metrics$status[i],scope='Independent observed-target forecast RMSE; see native clinical_forecast for full denominators and baselines',component=paste0('forecast_horizon_',metrics$horizon[i]))))
  } else if(t$kind=='survival') {
   if(!is.null(r)&&!inherits(r,'la_clinical_history')) return(la_task_row(t,original_units=n,status='unsupported_output',scope='KM adapter requires point event/censor histories; no midpoint or invented interval-censor analysis.'))
   endpoint<-function(y) {
    y<-la_assert_clinical(y);rows<-list()
    for(id in y$subjects$id) {
     ep<-y$episodes[y$episodes$id==id,,drop=FALSE];ep<-ep[order(ep$start,ep$episode_id),,drop=FALSE]
     if(is.null(t$episode)&&nrow(ep)>1L) stop('Survival task needs one episode or an explicit episode index.')
     j<-if(is.null(t$episode)) 1L else t$episode;if(nrow(ep)<j) next
     ep<-ep[j,,drop=FALSE];e<-y$events[y$events$episode_id==ep$episode_id&y$events$event==t$event,,drop=FALSE]
     end<-if(nrow(e)) min(e$time) else ep$end;duration<-end-ep$start
     if(duration<=0) next
     rows[[length(rows)+1L]]<-data.frame(id=id,time=duration,status=as.integer(nrow(e)>0))
    }
    if(!length(rows)) stop('No eligible positive-duration endpoint units.')
    endpoint_history(do.call(rbind,rows))
   }
   a<-km_curve(endpoint(x),t$options$grid);b<-if(is.null(r)) a else km_curve(endpoint(r),t$options$grid)
   do.call(rbind,lapply(seq_len(nrow(a)),function(i) la_task_row(t,a$survival[i],b$survival[i],b$survival[i],b$survival[i],
    'point',is.null(r)||identical(x,la_assert_clinical(r)),n,scope='Descriptive KM; independent units and noninformative censoring assumptions; no CI',component=paste0('survival_',a$time[i]))))
  } else {
   z<-t$analysis(x,candidate,t,context)
   if(!is.data.frame(z)||!all(names(la_task_row(t))%in%names(z))) stop('Custom analysis must return the standard task-result columns.')
   for(name in c('reference','estimate','lower','upper','original_units','eligible_units','diagnostic'))
    if(!is.numeric(z[[name]])||is.complex(z[[name]])||any(!is.na(z[[name]])&!is.finite(z[[name]]))) stop('Custom task numeric fields must be finite or NA.')
   if(!is.logical(z$source_identified)||anyNA(z$source_identified)||any(!z$interval_type%in%c('point','identification','sampling','none'))||
    any(!is.na(z$lower)&!is.na(z$upper)&z$lower>z$upper)) stop('Invalid custom interval/target contract.')
   z[names(la_task_row(t))]
  }
 },error=function(e) la_task_row(t,original_units=n,status='analysis_error',scope=conditionMessage(e))))
 do.call(rbind,rows)
}
