#' Diagnose joint disclosure across explicitly linkable temporal releases
#'
#' Intersects public anonymous-unit candidate sets for each declared positive
#' exact-point query. Stable keys must be EXPLICITLY asserted by the producer;
#' equal-looking default aliases from independent releases are not evidence of
#' linkage. Requires the same complete public roster, time/protection units,
#' original clock and immutable sensitive category across the supplied files.
#'
#' This is a finite-query diagnostic, not a new general serial-privacy theorem.
#' A failure rejects the declared joint-knowledge check. Passing these probes
#' alone never certifies an entire release plan, membership protection, unknown
#' content linkage or changing sensitive states. No original/private map enters.
#' @param releases Named list of actual public temporal releases.
#' @param knowledge List of queries, each exactly event and time vectors of equal
#'   length one or two in nondecreasing elapsed time.
#' @param stable_keys Explicit TRUE only for genuinely persistent public aliases.
#' @param k,confidence Joint requirements; defaults to the most demanding supplied
#'   minimum support and category ceiling.
#' @return la_temporal_history_audit with per-file/joint candidate counts,
#'   sensitive composition, anonymous candidates and a qualified decision.
#' @export
audit_temporal_history <- function(releases,knowledge,stable_keys=FALSE,k=NULL,confidence=NULL) {
 if(!isTRUE(stable_keys)) stop('Joint linkage requires explicit genuinely stable public keys; independent aliases must not be aligned by spelling.')
 if(!is.list(releases)||length(releases)<2L) stop('Provide at least two public files.')
 if(is.null(names(releases))) names(releases)<-paste0('release',seq_along(releases))
 if(anyNA(names(releases))||anyDuplicated(names(releases))||any(!nzchar(names(releases)))) stop('Invalid file names.')
 releases<-lapply(releases,la_public_temporal)
 base<-releases[[1L]]
 for(r in releases) {
  if(!setequal(r$subjects$id,base$subjects$id)) stop('This diagnostic requires the same complete linked roster.')
  for(n in c('clock','time_unit','protection_unit'))
   if(!identical(r$parameters[[n]],base$parameters[[n]])) stop('Incompatible clocks or units across files.')
  if(!identical(as.character(r$subjects$sensitive[match(base$subjects$id,r$subjects$id)]),
                as.character(base$subjects$sensitive))) stop('Changing sensitive states are outside this diagnostic.')
 }
 if(is.null(k)) k<-max(vapply(releases,function(r)r$privacy$k,numeric(1)))
 if(is.null(confidence)) confidence<-min(vapply(releases,function(r)r$privacy$confidence,numeric(1)))
 scalar(k,'k',2,TRUE,FALSE);scalar(confidence,'confidence')
 if(confidence>1) stop('Invalid joint category ceiling.')
 if(!is.list(knowledge)||!length(knowledge)) stop('Declare positive point probes.')
 if(is.null(names(knowledge))) names(knowledge)<-paste0('probe',seq_along(knowledge))
 if(anyNA(names(knowledge))||anyDuplicated(names(knowledge))||any(!nzchar(names(knowledge)))) stop('Invalid probe names.')
 for(q in knowledge) {
  if(!is.list(q)||anyDuplicated(names(q))||!setequal(names(q),c('event','time'))||
     !is.character(q$event)||!length(q$event)||length(q$event)>2L||
     anyNA(q$event)||any(!nzchar(q$event))||!is.numeric(q$time)||
     is.complex(q$time)||length(q$time)!=length(q$event)||
     any(!is.finite(q$time))||any(q$time<0)||any(diff(q$time)<0)) stop('Invalid ordered positive point query.')
  if(any(vapply(releases,function(r)length(q$event)>r$privacy$L,logical(1))))
   stop('Probe exceeds a supplied single-file knowledge model.')
 }
 candidates<-function(r,q) {
  hit<-vapply(r$subjects$id,function(id) {
   e<-r$events[r$events$id==id,,drop=FALSE];e<-e[order(e$position),]
   end<-0L
   for(j in seq_along(q$event)) {
    at<-which(seq_len(nrow(e))>end&e$event==q$event[j]&
      e$time_lower<=q$time[j]&q$time[j]<e$time_upper)
    if(!length(at)) return(FALSE)
    end<-at[1L]
   }
   TRUE
  },logical(1))
  r$subjects$id[hit]
 }
 share<-function(ids) if(length(ids))
   max(table(base$subjects$sensitive[match(ids,base$subjects$id)]))/length(ids) else NA_real_
 per_file<-joint<-list();sets<-list()
 for(name in names(knowledge)) {
  ss<-lapply(releases,candidates,q=knowledge[[name]])
  for(file in names(ss)) per_file[[length(per_file)+1L]]<-data.frame(
   query=name,release=file,candidates=length(ss[[file]]),
   maximum_sensitive_proportion=share(ss[[file]]))
  at<-Reduce(intersect,ss);p<-share(at)
  # A probe with no candidate is outside the observed joint compatibility set,
  # not evidence of successful protection. Keep it explicitly unassessed.
  passed<-if(length(at))length(at)>=k&&p<=confidence else NA
  joint[[name]]<-data.frame(query=name,candidates=length(at),
    maximum_sensitive_proportion=p,passed=passed,
    status=if(!length(at))'no_compatible_case' else if(passed)'passes_this_probe_only' else 'joint_violation')
  sets[[name]]<-at
 }
 j<-do.call(rbind,joint)
 structure(list(per_release=do.call(rbind,per_file),joint=j,candidate_ids=sets,
   decision=if(any(j$status=='joint_violation'))'reject_declared_joint_knowledge_check' else 'finite_probes_only_no_plan_certificate',
   parameters=list(k=k,confidence=confidence,stable_keys=TRUE,
     time_unit=base$parameters$time_unit,protection_unit=base$parameters$protection_unit),
   scope='PUBLIC-input finite positive-query linkage diagnostic; same roster/clock and immutable sensitive values; no full serial, membership or hidden-linkage guarantee'),
   class='la_temporal_history_audit')
}

#' @rdname audit_temporal_history
#' @param x Temporal history audit.
#' @param ... Unused print arguments.
#' @export
print.la_temporal_history_audit <- function(x,...) {
 cat('Joint temporal release diagnostic:',x$decision,'\n')
 print(x$joint,row.names=FALSE);invisible(x)
}
