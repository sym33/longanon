#' Evaluate fixed-population timing and paths using private correspondence
#'
#' Uses the original first target occurrence, not the first surviving substitute.
#' A source correspondence is mandatory and checked for interval containment,
#' event label, unit membership and retained documentary order. Times are relative
#' to the original first event. Identification intervals are not confidence
#' intervals. The mean, quantiles and threshold fractions for the original target
#' population are reported only when every original first target remains.
#' @param original Private original event_cohort.
#' @param result List(release,audit) returned with return_audit=TRUE by
#'   anonymize_temporal_events. The audit must remain private.
#' @param event Fixed target activity.
#' @param thresholds Finite nonnegative times; report the fraction strictly below
#'   each threshold, from the original first record rather than admission/onset.
#' @param probabilities Quantile probabilities between zero and one; empirical inverse CDF
#'   (type 1) is used for exact values and interval bounds.
#' @param paths List of positive ordered label vectors; frequencies use the full
#'   original roster, including originally or subsequently empty histories.
#' @return PRIVATE coverage, precision, mean/quantile/CDF identification intervals,
#'   path frequencies and per-activity retention. No causal inference is asserted.
#' @export
evaluate_temporal_events <- function(original,result,event,thresholds=c(1,3,6,24),
 probabilities=c(.25,.5,.75,.9),paths=list()) {
 if(!inherits(original,'la_event_cohort')||!is.list(result)||!inherits(result$release,'la_temporal_release')||!is.list(result$audit))
  stop('Require original cohort and temporal release with its separate private correspondence.')
 if(!is.character(event)||length(event)!=1L||is.na(event)||!nzchar(event)) stop('Provide one fixed target event.')
 if(!is.numeric(thresholds)||is.complex(thresholds)||any(!is.finite(thresholds))||any(thresholds<0)||anyDuplicated(thresholds)) stop('Invalid threshold times.')
 if(!is.numeric(probabilities)||is.complex(probabilities)||any(!is.finite(probabilities))||any(probabilities<0|probabilities>1)||anyDuplicated(probabilities)) stop('Invalid quantile probabilities.')
 if(!is.list(paths)||any(!vapply(paths,function(p) is.character(p)&&length(p)>0&&!anyNA(p)&&all(nzchar(p)),logical(1)))) stop('Provide a list of positive label paths.')
 a<-tlkc_source(original);b<-la_temporal_source(result$release);audit<-result$audit
 sm<-audit$subject_map;em<-audit$event_map
 if(!is.data.frame(sm)||!identical(names(sm),c('original_id','released_id'))||anyNA(sm)||
  anyDuplicated(sm$original_id)||anyDuplicated(sm$released_id)||!setequal(sm$original_id,a$subjects$id)||!setequal(sm$released_id,b$subjects$id)||
  !is.data.frame(em)||!identical(names(em),c('source_row','released_id','position'))||anyNA(em)||
  !is.numeric(em$source_row)||anyDuplicated(em$source_row)||any(em$source_row<1|em$source_row>nrow(a$events)|em$source_row!=floor(em$source_row))||
  nrow(em)!=nrow(b$events)||anyDuplicated(em[c('released_id','position')])) stop('Invalid complete private correspondence.')
 # Tuple keys are serialised to avoid identifier/separator collisions.
 key<-function(id,pos) vapply(seq_along(id),function(i) paste(as.integer(serialize(list(id[i],pos[i]),NULL,version=2)),collapse=','),character(1))
 at<-match(key(b$events$id,b$events$position),key(em$released_id,em$position))
 if(anyNA(at)) stop('Missing released event correspondence.')
 rows<-em$source_row[at];expected_id<-sm$released_id[match(a$events$id[rows],sm$original_id)]
 t<-tlkc_original_relative_times(original,a)
 if(any(b$events$id!=expected_id)||any(b$events$event!=a$events$event[rows])||
  any(t[rows]<b$events$time_lower|t[rows]>=b$events$time_upper)||
  any(b$subjects$sensitive!=a$subjects$sensitive[match(sm$original_id[match(b$subjects$id,sm$released_id)],a$subjects$id)]))
  stop('Correspondence violates source membership, label, sensitive category or truthful time containment.')
 for(id in unique(b$events$id)) if(any(diff(a$events$position[rows[b$events$id==id]])<=0)) stop('Released documentary order differs from source.')
 first<-which(a$events$event==event);first<-first[!duplicated(a$events$id[first])]
 matched<-match(first,rows);retained<-!is.na(matched);complete<-length(first)>0L&&all(retained)
 truth<-t[first];lo<-b$events$time_lower[matched];hi<-b$events$time_upper[matched]
 q<-function(v,p) if(length(v)) as.numeric(stats::quantile(v,p,type=1,names=FALSE)) else rep(NA_real_,length(p))
 bounds<-function(v) if(complete) v else NA_real_
 quantiles<-data.frame(probability=probabilities,original=q(truth,probabilities),
  lower=if(complete) q(lo,probabilities) else rep(NA_real_,length(probabilities)),
  upper=if(complete) q(hi,probabilities) else rep(NA_real_,length(probabilities)))
 cdf<-data.frame(threshold=thresholds,original=vapply(thresholds,function(z) if(length(truth)) mean(truth<z) else NA_real_,numeric(1)),
  lower=vapply(thresholds,function(z) bounds(mean(hi<=z)),numeric(1)),
  upper=vapply(thresholds,function(z) bounds(mean(lo<z)),numeric(1)))
 path_rows<-lapply(paths,function(p) {
  original_count<-sum(vapply(a$subjects$id,function(id) sequence_contains(a$events$event[a$events$id==id],p),logical(1)))
  released_count<-sum(vapply(b$subjects$id,function(id) sequence_contains(b$events$event[b$events$id==id],p),logical(1)))
  data.frame(path=paste(p,collapse=' -> '),original_cases=original_count,released_cases=released_count,
   original_frequency=original_count/nrow(a$subjects),released_frequency=released_count/nrow(a$subjects))
 })
 labels<-sort(unique(a$events$event))
 counts<-data.frame(event=labels,original_events=as.numeric(table(factor(a$events$event,levels=labels))),
  released_events=as.numeric(table(factor(b$events$event,levels=labels))))
 widths<-hi[retained]-lo[retained]
 list(coverage=data.frame(original_cases=nrow(a$subjects),original_events=nrow(a$events),released_events=nrow(b$events),
  original_target_cases=length(first),retained_original_first_targets=sum(retained),
  original_first_target_retention=if(length(first)) mean(retained) else NA_real_,fixed_target_identified=complete),
  mean=data.frame(original=if(length(truth)) mean(truth) else NA_real_,lower=bounds(mean(lo)),upper=bounds(mean(hi))),
  quantiles=quantiles,cdf=cdf,paths=if(length(path_rows)) do.call(rbind,path_rows) else data.frame(),activity_retention=counts,
  precision=data.frame(retained_targets=length(widths),median_width=q(widths,.5),p90_width=q(widths,.9),
   maximum_width=if(length(widths)) max(widths) else NA_real_,mean_width=if(length(widths)) mean(widths) else NA_real_),
  scope='PRIVATE fixed original first-target and full-roster descriptive utility; bounds are identification intervals, not sampling confidence intervals or treatment-quality measures')
}
