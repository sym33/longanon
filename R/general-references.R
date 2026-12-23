#' Create three reference configurations for each longitudinal data family
#'
#' Numeric configurations use the SAME measurement-set output and attribute
#' repair: actual sdcMicro MDAV on summary features, actual MDAV on temporal
#' features, and a farthest-group reference on temporal features. These separate
#' representation from grouping effects; they are not three new algorithms.
#' Event configurations use fixed, adaptive and actual MDAV partitions with the
#' SAME local event repair and final exact-point contract. They exclude episode
#' metadata explicitly on a person clock. No source-calibrated simulation is used.
#' @param tasks Public task lists by regular, irregular, events type.
#' @param strata Explicit public subject strata for numeric groups/contrasts.
#' @param feature_window Finite public temporal feature extent in native units.
#' @param time_width,value_width Public measurement cell widths.
#' @param event_breaks Public grid for adaptive/MDAV event intervals.
#' @param fixed_breaks Public fixed event grid, including broad controls when
#'   comparing unrestricted adaptive intervals. All source times must fit.
#' @param preserve Event labels to retain completely.
#' @param partition_multiplier Public singleton support multiplier times k for
#'   adaptive/MDAV event partitioning, not an extra joint-risk guarantee.
#' @param timeout Event-repair time budget.
#' @return Six method descriptors for benchmark_longitudinal. Callbacks require
#'   the engine's public longitudinal_type annotation and receive no truth.
#' @export
longitudinal_references <- function(tasks,strata=NULL,feature_window=c(0,3),
 time_width=.1,value_width=.25,event_breaks=seq(0,3,by=.05),fixed_breaks=c(0,3),
 preserve='target',partition_multiplier=4L,timeout=60) {
 tasks<-lapply(tasks,la_task_list);scalar(partition_multiplier,'partition_multiplier',1,TRUE,FALSE);scalar(timeout,'timeout')
 numeric<-function(name,method,features) {
  force(method);force(features)
  longitudinal_method(name,c('regular','irregular'),function(data,profile) {
   type<-attr(data,'longitudinal_type')
   if(is.null(type)) stop('Reference callback requires the benchmark public type annotation.')
   tt<-Filter(function(t) t$kind%in%c('mean','slope','change'),tasks[[type]])
   anonymize_measurements(data,k=profile$k,confidence=profile$confidence,strata=strata,method=method,features=features,
    time_width=time_width,value_width=value_width,feature_window=feature_window,tasks=if(length(tt)) tt else NULL,return_audit=TRUE)
  },'measurement_set',reference=if(method=='mdav') paste('Actual sdcMicro MDAV on',features,'features; common whole-unit set/attribute repair') else 'Existing farthest-group reference on temporal features; common set/attribute repair')
 }
 event<-function(name,partition) {
  force(partition)
  longitudinal_method(name,'events',function(data,profile) {
   sensitive<-stats::setNames(as.character(data$subjects$sensitive),data$subjects$id)
   p<-longitudinal_events(data,sensitive,time_width,ties='source_order',episode_policy='person_clock')
   z<-anonymize_temporal_events(p$cohort,if(partition=='fixed') fixed_breaks else event_breaks,
    k=profile$k,L=2L,confidence=profile$confidence,preserve=preserve,partition=partition,
    partition_support=profile$k*partition_multiplier,suppression='local',timeout=timeout,return_audit=TRUE)
   z$audit$projection<-p$audit;z
  },'temporal_intervals',reference=paste(partition,'partition; same local event repair and independent full-path exact-point audit'))
 }
 list(numeric('sdc_summary','mdav','summary'),numeric('sdc_temporal','mdav','temporal'),numeric('farthest_temporal','farthest','temporal'),
  event('event_fixed','fixed'),event('event_adaptive','adaptive'),event('event_mdav','mdav'))
}
