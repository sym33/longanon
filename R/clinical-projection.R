#' Project clinical events explicitly to the bounded sequence-knowledge interface
#'
#' The projection preserves exact clock values and source documentary positions,
#' including ties. Ties require an explicit source_order choice and complete
#' documented positions; no jitter is used. Source order does not establish
#' strict clinical precedence at equal times. Discarding attributes/measurements
#' must be requested, and neither is covered by protection of this projection.
#' Only one episode per declared protection unit is currently supported.
#' @param x Private clinical_history.
#' @param sensitive Complete named categorical vector over the declared units.
#' @param time_width Positive bin width in x's time unit.
#' @param ties Error on ties or use the explicit documentary source_order.
#' @param attributes Error on event attributes or explicitly exclude them.
#' @param measurements Error on measurements or explicitly exclude them.
#' @return Private cohort for audit_tlkc/anonymize_tlkc plus projection audit.
#' @export
clinical_event_cohort <- function(x,sensitive,time_width,ties=c('error','source_order'),
                                  attributes=c('error','exclude'),measurements=c('error','exclude')) {
 x<-la_assert_clinical(x);ties<-match.arg(ties);attributes<-match.arg(attributes);measurements<-match.arg(measurements)
 scalar(time_width,'time_width')
 if(anyDuplicated(x$episodes$id)) stop('Event bridge supports one episode per declared unit; multiple episodes remain native and unsupported here.')
 if(nrow(x$event_attributes)&&attributes=='error') stop('Explicitly exclude event attributes; they are not protected by this projection.')
 if(nrow(x$measurements)&&measurements=='error') stop('Explicitly exclude measurements; they are not protected by this projection.')
 if(!is.atomic(sensitive)||anyNA(sensitive)||is.null(names(sensitive))||anyDuplicated(names(sensitive))||
    !setequal(names(sensitive),x$subjects$id)||any(!nzchar(as.character(sensitive)))) stop('Supply complete named sensitive categories.')
 d<-x$events;has_ties<-anyDuplicated(d[c('episode_id','time')])>0
 if(has_ties&&ties=='error') stop('Tied event times require an explicit documentary-order convention.')
 if(has_ties&&anyNA(d$source_order)) stop('Documentary source order must be complete for tied event histories.')
 unit_ids<-x$episodes$id[match(d$episode_id,x$episodes$episode_id)]
 order_rows<-if(ties=='source_order'&&all(!is.na(d$source_order))) order(match(unit_ids,x$subjects$id),d$source_order) else
  order(match(unit_ids,x$subjects$id),d$time)
 d<-d[order_rows,,drop=FALSE]
 if(ties=='source_order') for(ep in unique(d$episode_id)) {
  t<-d$time[d$episode_id==ep]
  if(any(diff(t)<0)) stop('Documentary source order is not chronological; no silent resorting.')
 }
 id<-x$episodes$id[match(d$episode_id,x$episodes$episode_id)]
 position<-if(nrow(d)) as.integer(stats::ave(seq_len(nrow(d)),id,FUN=seq_along)) else integer()
 lower<-floor(d$time/time_width)*time_width;upper<-lower+time_width
 if(any(!is.finite(c(lower,upper)))||any(upper<=lower)) stop('Invalid clock-bin arithmetic.')
 s<-data.frame(id=x$subjects$id,sensitive=as.character(sensitive[x$subjects$id]))
 e<-data.frame(id=id,position=position,event=d$event,time_lower=lower,time_upper=upper,stringsAsFactors=FALSE)
 cohort<-structure(list(subjects=s,events=e,origin_times=d$time,time_width=time_width,
  scope=paste('PRIVATE',x$protection_unit,'event projection; other clinical payload excluded')),class='la_event_cohort')
 checked<-cohort;class(checked)<-'la_pattern_release';validate_pattern_release(checked)
 list(cohort=cohort,audit=list(protection_unit=x$protection_unit,time_unit=x$time_unit,
  ties=ties,tied_times_present=has_ties,input_events=nrow(x$events),output_events=nrow(e),
  excluded_event_attributes=nrow(x$event_attributes),excluded_measurements=nrow(x$measurements),
  private_event_map=data.frame(id=id,position=position,event_id=d$event_id),
  scope='PRIVATE projection only; bounded-pattern protection does not cover excluded payload or biological ordering'))
}

#' Create an explicitly lossy one-variable clinical numeric view
#' @param x Private clinical_history.
#' @param variable One numeric variable in its original units.
#' @param duplicates Error on exact within-unit time replicates or average them.
#' @param missing Error on explicit unobserved rows or omit them.
#' @return Private la_data and an explicit projection-loss ledger. Empty units
#'   remain in the ledger; this view alone cannot protect the full history.
#' @export
clinical_numeric_view <- function(x,variable,duplicates=c('error','mean'),missing=c('error','omit')) {
 x<-la_assert_clinical(x);duplicates<-match.arg(duplicates);missing<-match.arg(missing)
 if(!is.character(variable)||length(variable)!=1||is.na(variable)||!variable%in%x$dictionary$variable||
    x$dictionary$kind[match(variable,x$dictionary$variable)]=='categorical') stop('Select one numeric clinical variable.')
 if(anyDuplicated(x$episodes$id)) stop('One-variable legacy views support one episode per declared unit.')
 d<-x$measurements[x$measurements$variable==variable,,drop=FALSE];unobserved<-sum(d$status!='observed')
 if(unobserved&&missing=='error') stop('Explicitly choose how to handle unobserved cells.')
 d<-d[d$status=='observed',,drop=FALSE]
 z<-data.frame(id=x$episodes$id[match(d$episode_id,x$episodes$episode_id)],time=d$time,value=d$value)
 repeated<-sum(duplicated(z[c('id','time')]))
 if(repeated&&duplicates=='error') stop('Replicate measurements require an explicit aggregation convention.')
 if(repeated) z<-stats::aggregate(value~id+time,z,mean)
 if(!nrow(z)) stop('No observed values for this numeric projection.')
 type<-tryCatch({la_data(z,'regular');'regular'},error=function(e) 'irregular')
 list(data=la_data(z,type),audit=list(variable=variable,unit=x$dictionary$unit[match(variable,x$dictionary$variable)],
  protection_unit=x$protection_unit,input_measurements=nrow(x$measurements),selected_rows=nrow(d),output_rows=nrow(z),
  omitted_unobserved=unobserved,replicates_combined=repeated,excluded_events=nrow(x$events),
  excluded_event_attributes=nrow(x$event_attributes),empty_unit_ids=setdiff(x$subjects$id,z$id),
  scope='PRIVATE lossy one-variable view; no full-history anonymisation guarantee'))
}

#' Assess a fixed originally documented activity after event suppression
#'
#' Checks coverage of the original activity before reporting a retained-case
#' conditional mean interval. A suppressed original target is not recoded as
#' never treated or excluded without reporting the target failure. This is a
#' descriptive private diagnostic, not a clinical causal/time-to-treatment model.
#' @param original The private cohort returned by clinical_event_cohort.
#' @param released A TLKC output from the same suppression problem.
#' @param event The prespecified original activity label.
#' @return Original/released coverage, retained-case mean interval and explicit
#'   fixed-target identification status. No confidence coverage is asserted.
#' @export
clinical_event_utility <- function(original,released,event) {
 a<-tlkc_source(original);b<-tlkc_source(released)
 if(!inherits(original,'la_event_cohort')||!inherits(released,'la_tlkc_release')||
    !is.character(event)||length(event)!=1||is.na(event)||!nzchar(event)) stop('Require original cohort, TLKC suppression output and one fixed event.')
 if(nrow(a$subjects)!=nrow(b$subjects)) stop('Original and released rosters differ in size.')
 first<-function(d) {
  d<-d[d$event==event,,drop=FALSE]
  if(!nrow(d)) return(data.frame(lower=numeric(),upper=numeric()))
  do.call(rbind,lapply(split(d,d$id),function(p) {
   i<-which.min(p$position);data.frame(lower=p$time_lower[i],upper=p$time_upper[i])
  }))
 }
 aa<-first(a$events);bb<-first(b$events)
 if(nrow(bb)>nrow(aa)) stop('Release is not compatible with pure target suppression.')
 list(event=event,original_cases=nrow(a$subjects),original_target_cases=nrow(aa),released_target_cases=nrow(bb),
  target_case_retention=if(nrow(aa)) nrow(bb)/nrow(aa) else NA_real_,
  fixed_target_status=if(!nrow(aa)) 'absent_in_original' else if(nrow(bb)<nrow(aa)) 'not_identified_after_suppression' else 'retained_in_binned_form',
  retained_case_mean_lower=if(nrow(bb)) mean(bb$lower) else NA_real_,
  retained_case_mean_upper=if(nrow(bb)) mean(bb$upper) else NA_real_,
  scope='PRIVATE same-problem suppression diagnostic; retained-case means change their population when targets are lost; no causal or inferential guarantee')
}
