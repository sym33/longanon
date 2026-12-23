#' Compute first-target indicators from a public temporal release alone
#'
#' Public postprocessing for an event explicitly named in the release's hard
#' preservation contract. When the producer has retained ALL occurrences of
#' that label on the original first-record clock, the first released occurrence
#' is the original first recorded target. Only the public release is required;
#' passing a private release/audit bundle is rejected.
#'
#' Reports finite-cohort IDENTIFICATION bounds, not sampling confidence
#' intervals or a latent completion/survival model. Mean and empirical type-1
#' quantiles condition on units with a RECORDED target. Fractions are reported
#' both for this denominator and for the complete public roster. Units without
#' a recorded target contribute zero to the full-roster recorded-target fraction;
#' this does not assert that an unrecorded real-world outcome never occurred.
#' All thresholds use strict time < threshold; released intervals are half open.
#'
#' Public structural auditing cannot verify the producer's source-preservation
#' claim without the private original. It checks the actual output and metadata
#' under the declared positive knowledge model, which excludes membership,
#' known absence, extra attributes and repeated-release protection.
#' @param x Public la_temporal_release, never the private release/audit bundle.
#' @param event One hard-preserved target activity.
#' @param thresholds Distinct finite nonnegative strict-before thresholds.
#' @param probabilities Distinct empirical quantile probabilities from zero to one.
#' @return A public la_temporal_indicators list: counts, conditional mean,
#'   conditional type-1 quantiles, threshold fractions for both denominators,
#'   time/clock/protection metadata and explicit interpretation. No source
#'   correspondence, source values, midpoint or sampling CI.
#' @export
#' @examples
#' d <- data.frame(id=rep(letters[1:8],each=2),time=rep(c(0,2),8),
#'                 value=rep(c("start","finish"),8))
#' cohort <- event_cohort(d,data.frame(id=letters[1:8],
#'                 sensitive=rep(c("a","b"),4)))
#' z <- anonymize_temporal_events(cohort,c(0,10),k=2,
#'                 preserve="finish",suppression="local")
#' temporal_indicators(z,"finish",thresholds=c(1,3,10))
temporal_indicators <- function(x,event,thresholds=c(1,3,6,24),
                                probabilities=c(.25,.5,.75,.9)) {
 if(!inherits(x,'la_temporal_release')) stop('Provide only the PUBLIC temporal release, not its private audit bundle.')
 if(!is.character(event)||length(event)!=1L||is.na(event)||!nzchar(event)) stop('Declare one target event.')
 valid<-function(v) is.numeric(v)&&!is.complex(v)&&all(is.finite(v))&&!anyDuplicated(v)
 if(!valid(thresholds)||any(thresholds<0)) stop('Thresholds must be distinct finite nonnegative times.')
 if(!valid(probabilities)||any(probabilities<0|probabilities>1)) stop('Quantile probabilities must be distinct and in [0,1].')
 allowed<-c('subjects','events','method','privacy','parameters','verification')
 if(!setequal(names(x),allowed)) stop('Unexpected public payload fields; source maps and audits must remain private.')
 if(!is.list(x$parameters)||!event%in%x$parameters$preserve) stop('Original first-target indicators require ALL target occurrences to be hard-preserved.')
 if(!identical(x$parameters$clock,'elapsed since ORIGINAL first recorded event')) stop('Unsupported clock; preserve the original first-record anchor.')
 for(name in c('time_unit','protection_unit')) {
  value<-x$parameters[[name]]
  if(!is.character(value)||length(value)!=1L||is.na(value)||!nzchar(value)) stop('Invalid public time/protection-unit metadata.')
 }
 audit<-audit_temporal_events(x)
 if(!isTRUE(audit$complete)||!isTRUE(audit$passed)) stop('The actual public temporal release failed its declared audit.')
 n<-nrow(x$subjects)
 if(n<1L) stop('A complete nonempty public roster is required.')
 e<-x$events[x$events$event==event,,drop=FALSE]
 e<-e[order(match(e$id,x$subjects$id),e$position),,drop=FALSE]
 first<-e[!duplicated(e$id),,drop=FALSE];m<-nrow(first)
 if(!m) stop('The hard-preserved observed target is absent from this release; its source contract cannot be accepted.')
 lo<-first$time_lower;hi<-first$time_upper
 if(any(lo<0)) stop('Elapsed target intervals must be nonnegative.')
 q<-function(v) if(length(v)) as.numeric(stats::quantile(v,probabilities,type=1,names=FALSE)) else rep(NA_real_,length(probabilities))
 fractions<-data.frame(threshold=thresholds,
   lower_full_roster=vapply(thresholds,function(t) sum(hi<=t)/n,numeric(1)),
   upper_full_roster=vapply(thresholds,function(t) sum(lo<t)/n,numeric(1)),
   lower_conditional=vapply(thresholds,function(t) mean(hi<=t),numeric(1)),
   upper_conditional=vapply(thresholds,function(t) mean(lo<t),numeric(1)))
 structure(list(
   counts=data.frame(roster_units=n,units_with_recorded_target=m,
     preserved_target_events=nrow(e),recorded_target_fraction=m/n),
   mean=data.frame(lower=mean(lo),upper=mean(hi),
     denominator=m,status='identified_interval'),
   quantiles=data.frame(probability=probabilities,lower=q(lo),upper=q(hi),denominator=rep(m,length(probabilities))),
   fractions=fractions,
   definition=list(event=event,time_unit=x$parameters$time_unit,
     protection_unit=x$parameters$protection_unit,clock=x$parameters$clock,
     inequality='strictly before threshold; half-open release intervals',
     interval_type='finite_cohort_identification',
     mean_quantile_population='Units with an original recorded target, under hard preservation',
     full_roster_population='All original recorded units; absent recorded targets contribute zero, not a latent-outcome assertion'),
   assurance=list(source_preservation='Producer contract; source-free checking cannot certify an unseen original',
     release_model=list(k=x$privacy$k,L=x$privacy$L,confidence=x$privacy$confidence,
       knowledge='Bounded positive activity/exact-elapsed-point subsequences'),
     scope='Public postprocessing only; no source/audit access, new privacy query, sampling CI, survival or causal assertion')),
   class='la_temporal_indicators')
}

#' @rdname temporal_indicators
#' @param ... Unused print arguments.
#' @export
print.la_temporal_indicators <- function(x,...) {
 cat('Public first-target identification bounds:',x$definition$event,'\n')
 print(x$counts,row.names=FALSE)
 cat('Conditional mean on',x$mean$denominator,'recorded-target units:\n')
 print(x$mean[c('lower','upper','status')],row.names=FALSE)
 cat('Threshold fractions (full roster and recorded-target population):\n')
 print(x$fractions,row.names=FALSE)
 invisible(x)
}
