#' Construct domain-independent native longitudinal histories
#'
#' The same validated tables as clinical_history, with domain-independent
#' naming. Native times, episodes, mixed variable types, repeats, ties and
#' missing statuses are retained. This is a PRIVATE input, not a release.
#' @inheritParams clinical_history
#' @return A private la_longitudinal_history, also accepted by the existing
#'   clinical-history APIs. Person/case identity is a caller declaration.
#' @export
longitudinal_history <- function(subjects,episodes,measurements=NULL,events=NULL,
 dictionary=NULL,event_attributes=NULL,time_unit,protection_unit=c('person','case'),
 time_reference=c('episode','person')) {
 x<-clinical_history(subjects,episodes,measurements,events,dictionary,event_attributes,
  time_unit,protection_unit,time_reference)
 x$scope<-'PRIVATE native longitudinal input; no privacy guarantee'
 class(x)<-c('la_longitudinal_history','la_clinical_history');x
}

#' Print longitudinal table counts without showing records
#' @param x Native longitudinal history.
#' @param ... Unused.
#' @return Invisibly x.
#' @export
print.la_longitudinal_history <- function(x,...) {
 cat('PRIVATE longitudinal history:',nrow(x$subjects),x$protection_unit,'units;',nrow(x$episodes),'episodes\n')
 cat(nrow(x$measurements),'measurement rows;',nrow(x$events),'events; clock in',x$time_unit,'\n')
 la_print_preparation(x)
 invisible(x)
}

#' Subset complete longitudinal protection units
#' @param x Native longitudinal history.
#' @param ids Distinct complete unit identifiers, including empty histories.
#' @return Native longitudinal history retaining entire episodes and tables.
#' @export
subset_longitudinal <- function(x,ids) {
 y<-subset_clinical(x,ids);class(y)<-c('la_longitudinal_history','la_clinical_history');y
}

#' Explicitly project native events onto a whole-unit relative clock
#'
#' One-episode data use the existing explicit projection. Multiple episodes
#' require episode_policy='person_clock' and person-relative times. Episode
#' metadata are excluded, events and the complete roster are retained, and the
#' ledger records this loss. Existing episode-boundary event labels remain.
#' No boundary events, jitter, interpolation or implicit episode offset is added.
#' The protected clock is elapsed from the ORIGINAL first recorded event.
#' @param x Native longitudinal/clinical history.
#' @param sensitive Complete named unit-level sensitive categories.
#' @param time_width Public positive width in the native time unit.
#' @param ties Documentary source order or error on tied timestamps.
#' @param attributes,measurements Explicitly error or exclude unprotected payload.
#' @param episode_policy Error on multiple episodes, or explicitly flatten a
#'   person-relative clock while excluding episode metadata.
#' @return Private list(cohort,audit), compatible with temporal event methods.
#' @export
longitudinal_events <- function(x,sensitive,time_width,ties=c('error','source_order'),
 attributes=c('error','exclude'),measurements=c('error','exclude'),
 episode_policy=c('error','person_clock')) {
 x<-la_assert_clinical(x);episode_policy<-match.arg(episode_policy)
 original_episodes<-nrow(x$episodes);multiple<-anyDuplicated(x$episodes$id)>0
 if(multiple) {
  if(episode_policy!='person_clock'||x$time_reference!='person') stop('Multiple episodes require explicit person_clock projection and person-relative input times.')
  id<-x$episodes$id[match(x$events$episode_id,x$episodes$episode_id)]
  mid<-x$episodes$id[match(x$measurements$episode_id,x$episodes$episode_id)]
  eps<-lapply(x$subjects$id,function(i) {
   e<-x$episodes[x$episodes$id==i,,drop=FALSE]
   if(!nrow(e)) return(NULL)
   data.frame(id=i,episode_id=paste0('projection_',match(i,x$subjects$id)),start=min(e$start),end=max(e$end))
  })
  x$episodes<-do.call(rbind,eps)
  x$events$episode_id<-x$episodes$episode_id[match(id,x$episodes$id)]
  x$measurements$episode_id<-x$episodes$episode_id[match(mid,x$episodes$id)]
  # Positions are local to input episodes. Rebuild a PRIVATE documentary order
  # on the declared common clock; equal-time across-episode ambiguity is rejected.
  for(i in unique(id)) {
   at<-which(id==i);d<-x$events[at,,drop=FALSE]
   if(anyNA(d$source_order)||anyDuplicated(d[c('time','source_order')])) stop('Ambiguous cross-episode documentary order; supply a unique common-clock order.')
   o<-order(d$time,d$source_order);x$events$source_order[at[o]]<-seq_along(at)
  }
 }
 z<-clinical_event_cohort(x,sensitive,time_width,ties,attributes,measurements)
 z$audit$original_episodes<-original_episodes;z$audit$episode_policy<-episode_policy
 z$audit$excluded_episode_metadata<-multiple
 z$cohort$time_unit<-x$time_unit;z$cohort$protection_unit<-x$protection_unit
 z
}

la_preserve_rng <- function(envir = parent.frame()) {
 kinds <- RNGkind()
 withr::local_preserve_seed(envir)
 # Restore the RNG kind even if the caller had no seed to restore.
 withr::defer(suppressWarnings(do.call(RNGkind, as.list(kinds))), envir = envir)
}

la_rng_simulation <- function(seed,fun) {
 scalar(seed,'seed',0,TRUE,FALSE)
 if(seed>.Machine$integer.max) stop('Seed exceeds integer range.')
 la_preserve_rng()
 set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
 fun()
}
