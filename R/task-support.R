#' Diagnose observation and time support of declared longitudinal tasks
#'
#' Returns PRIVATE unit-level diagnostics for mean, slope, change, categorical
#' fraction and recorded-count tasks. Counts include empty units as zero.
#' A finite observed slope can have little useful time support: two distinct
#' timestamps separated by almost zero time can produce an arbitrarily large
#' coefficient under measurement noise. Repeated rows do not add distinct times.
#' This function diagnoses support; it never changes a task's eligibility, drops
#' units, changes an estimand or certifies inferential validity. Declare analysis
#' eligibility before protection rather than filtering a released set privately.
#' @param x Private native longitudinal history.
#' @param tasks Numeric, category_fraction or record_count longitudinal tasks.
#' @param min_span Explicit nonnegative span below which to flag time support,
#'   in the input time unit. Default zero flags no positive span as short.
#' @param min_distinct_times Diagnostic count threshold, at least two.
#' @return PRIVATE data frame with all original units per task, eligibility,
#'   observed and recorded row counts, distinct-time counts, spans, baseline counts/spans for change,
#'   and diagnostic flags. No sampling confidence interval is implied.
#' @export
diagnose_longitudinal_tasks <- function(x,tasks,min_span=0,min_distinct_times=3L) {
 x<-la_assert_clinical(x);tasks<-la_task_list(tasks)
 scalar(min_span,'min_span',0,FALSE,FALSE);scalar(min_distinct_times,'min_distinct_times',2,TRUE,FALSE)
 if(any(!vapply(tasks,function(t) t$kind%in%c('mean','slope','change','category_fraction','record_count'),logical(1)))) stop('Support diagnostics require observed measurement/fraction/count tasks.')
 ep<-x$episodes;ord<-integer(nrow(ep))
 for(id in x$subjects$id) {at<-which(ep$id==id);ord[at[order(ep$start[at],ep$end[at],ep$episode_id[at])]]<-seq_along(at)}
 summary<-function(a) {
  if(!nrow(a)) return(c(rows=0,distinct_times=0,span=NA_real_))
  c(rows=nrow(a),distinct_times=length(unique(a$time)),span=diff(range(a$time)))
 }
 out<-list();k<-0L
 for(t in tasks) {
  values<-la_task_values(x,t)
  if(t$kind=='record_count') {
   m<-if(t$options$table=='events')x$events else x$measurements
   if(!is.null(t$variable))m<-m[m$variable==t$variable,,drop=FALSE]
   if(!is.null(t$event))m<-m[m$event==t$event,,drop=FALSE]
  }else m<-x$measurements[x$measurements$variable==t$variable&x$measurements$status=='observed',,drop=FALSE]
  if(!is.null(t$episode)) m<-m[ord[match(m$episode_id,ep$episode_id)]==t$episode,,drop=FALSE]
  ids<-ep$id[match(m$episode_id,ep$episode_id)]
  for(id in x$subjects$id) {
   a<-m[ids==id,,drop=FALSE];w<-a[a$time>=t$window[1L]&a$time<t$window[2L],,drop=FALSE]
   main<-summary(w);base<-c(rows=NA_real_,distinct_times=NA_real_,span=NA_real_)
   if(t$kind=='change') base<-summary(a[a$time>=t$baseline[1L]&a$time<t$baseline[2L],,drop=FALSE])
   flags<-character()
   if(!is.finite(values[id])) flags<-c(flags,'ineligible')
   if(t$kind=='record_count') {
    if(main['rows']==0)flags<-c(flags,'empty_record_count_zero')
   }else {
    if(main['rows']>0 && main['distinct_times']==1) flags<-c(flags,'constant_clock')
    if(main['distinct_times']<min_distinct_times) flags<-c(flags,'few_distinct_times')
    if(is.finite(main['span']) && main['span']<=min_span) flags<-c(flags,'short_time_support')
   }
   k<-k+1L;out[[k]]<-data.frame(task=t$name,id=id,kind=t$kind,eligible=is.finite(values[id]),
    observed_rows=if(t$kind=='record_count'&&t$options$table=='measurements')sum(w$status=='observed')else unname(main['rows']),
    recorded_rows=unname(main['rows']),distinct_times=unname(main['distinct_times']),span=unname(main['span']),
    baseline_rows=unname(base['rows']),baseline_distinct_times=unname(base['distinct_times']),baseline_span=unname(base['span']),
    observed_statistic=unname(values[id]),diagnostic=if(length(flags)) paste(flags,collapse=';') else 'observed_support',
    min_span=min_span,min_distinct_times=min_distinct_times,time_unit=x$time_unit,
    scope='PRIVATE observed-unit support diagnostic; does not change eligibility or establish sampling validity',stringsAsFactors=FALSE)
  }
 }
 do.call(rbind,out)
}
