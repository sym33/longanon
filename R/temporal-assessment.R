#' Describe the temporal utility of a public file
#'
#' Computes recorded-cohort fractions and their identification widths using
#' temporal_patterns(). Each query contributes its own result to a utility
#' profile. Optional reference widths and decision thresholds annotate that
#' profile. The function reports exact answers, mean widths and ranges by role.
#' Source containment and preservation are verified separately by the producer.
#' @param x Public temporal release or temporal index.
#' @param queries Named temporal_query definitions.
#' @param references Optional data frame for any subset of queries: query,
#'   reference_width between zero and one, or NA, role, and decision_threshold between zero and one, or NA.
#'   max_width is accepted as an alias for reference_width. Roles are labels.
#' @param max_states Computation budget passed to temporal_patterns.
#' @param return_units Include public anonymous-unit bounds.
#' @param requirements Compatibility alias for references.
#' @return la_temporal_assessment with per-query answers, width summaries,
#'   optional annotations, public analysis and protection coordinates.
#' @export
assess_temporal_release <- function(x,queries,references=NULL,max_states=1000000L,
 return_units=FALSE,requirements=NULL) {
 if(!inherits(x,c('la_temporal_release','la_temporal_index')))
  stop('Require only a public temporal file or index; private bundles rejected.')
 queries<-la_temporal_queries(queries)
 if(!is.null(requirements)) {
  if(!is.null(references))stop('Supply references or the compatibility alias requirements, once.')
  references<-requirements
 }
 req<-data.frame(query=names(queries),role='analysis',reference_width=NA_real_,
  decision_threshold=NA_real_)
 if(!is.null(references)) {
  v<-references
  if(!is.data.frame(v)||anyDuplicated(names(v))||!'query'%in%names(v)||
   any(!names(v)%in%c('query','reference_width','max_width','role','decision_threshold'))||
   !is.character(v$query)||anyNA(v$query)||anyDuplicated(v$query)||
   any(!v$query%in%names(queries)))stop('Reference rows must name distinct supplied queries.')
  if(all(c('reference_width','max_width')%in%names(v)))stop('Supply one width-reference column.')
  if('max_width'%in%names(v))names(v)[names(v)=='max_width']<-'reference_width'
  for(name in intersect(c('reference_width','decision_threshold'),names(v))) {
   value<-v[[name]]
   if(!is.numeric(value)||any(!is.na(value)&(!is.finite(value)|value<0|value>1)))
    stop('Reference widths and decision thresholds must be numeric probabilities or NA.')
  }
  if('role'%in%names(v)&&(!is.character(v$role)||anyNA(v$role)||any(!nzchar(v$role))))
   stop('Roles must be nonempty labels.')
  at<-match(v$query,req$query)
  for(name in setdiff(names(v),'query'))req[[name]][at]<-v[[name]]
 }
 a<-temporal_patterns(x,queries,max_states=max_states,return_units=return_units)
 public<-if(inherits(x,'la_temporal_index'))la_expand_temporal_index(x) else x
 actual<-audit_temporal_events(public)
 achieved<-list(minimum_support=actual$minimum_support,
  maximum_category_share=actual$maximum_posterior,
  checked_patterns=actual$checked_patterns,vacuous=actual$vacuous)
 z<-a$fractions[match(req$query,a$fractions$query),,drop=FALSE]
 z$role<-req$role;z$width<-z$upper-z$lower
 z$reference_width<-req$reference_width
 z$within_reference<-ifelse(is.na(req$reference_width),NA,z$width<=req$reference_width)
 z$decision_threshold<-req$decision_threshold;z$decision<-'not_requested'
 at<-which(!is.na(z$decision_threshold));z$decision[at]<-'unresolved'
 z$decision[at[z$upper[at]<z$decision_threshold[at]]]<-'below'
 z$decision[at[z$lower[at]>=z$decision_threshold[at]]]<-'at_or_above'
 # Per-query compatibility fields retain their numerical interpretation.
 z$max_width<-z$reference_width;z$precision_met<-z$within_reference
 roles<-do.call(rbind,lapply(unique(z$role),function(role) {
  h<-z[z$role==role,,drop=FALSE];annotated<-!is.na(h$reference_width)
  data.frame(role=role,queries=nrow(h),exact_answers=sum(h$width==0),
   mean_width=mean(h$width),smallest_width=min(h$width),largest_width=max(h$width),
   reference_queries=sum(annotated),
   within_reference=if(any(annotated))sum(h$within_reference[annotated]) else NA_integer_)
 }))
 structure(list(answers=z,references=req,by_role=roles,analysis=a,
  protection=x$privacy,achieved=achieved,
  scope=paste('Recorded-cohort temporal utility profile under the declared',
   'positive-knowledge model. Bounds describe the released records;',
   'source containment and preservation are verified by the producer.')),
  class='la_temporal_assessment')
}

#' @rdname assess_temporal_release
#' @param ... Unused.
#' @export
print.la_temporal_assessment <- function(x,...) {
 cat('Public temporal utility profile\n')
 cat('Declared model: k =',x$protection$k,'; L =',x$protection$L,
  '; category ceiling =',x$protection$confidence,'\n')
 cat('Observed output: minimum support =',x$achieved$minimum_support,
  '; largest category share =',format(x$achieved$maximum_category_share,digits=3),'\n')
 for(i in seq_len(nrow(x$by_role))) {
  z<-x$by_role[i,];cat(z$role,':',z$queries,'queries;',z$exact_answers,
   'exact; mean width',format(z$mean_width,digits=3),
   '; largest width',format(z$largest_width,digits=3),'\n')
  if(z$reference_queries>0)cat('  Within supplied width reference:',
   z$within_reference,'of',z$reference_queries,'\n')
 }
 invisible(x)
}
