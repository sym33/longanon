la_public_temporal <- function(x) {
 if(!inherits(x,'la_temporal_release')||!is.list(x)||
    anyDuplicated(names(x))||!setequal(names(x),c('subjects','events','method','privacy','parameters','verification')))
  stop('Require only the public temporal release; private bundles and extended payloads are rejected.')
 a<-audit_temporal_events(x)
 if(!isTRUE(a$complete)||!isTRUE(a$passed)) stop('Public temporal audit failed.')
 if(!identical(x$parameters$clock,'elapsed since ORIGINAL first recorded event'))
  stop('Unsupported temporal clock.')
 for(n in c('time_unit','protection_unit')) {
  z<-x$parameters[[n]]
  if(!is.character(z)||length(z)!=1L||is.na(z)||!nzchar(z)) stop('Declare time and protection units.')
 }
 x
}

#' Declare a positive timed subsequence query
#'
#' Positions follow documentary source order, including tied times. All selected
#' events must lie in the half-open window. Consecutive selected events have
#' elapsed gaps in the closed range min_gap to max_gap. A match uses distinct
#' positions and may skip intervening events. This is existential recorded-event
#' analysis, not direct succession, absence, treatment response or causality.
#' @param pattern Nonempty character vector, at most five labels.
#' @param window Finite lower and finite or infinite upper endpoint.
#' @param min_gap,max_gap Nonnegative scalar or one value per selected gap.
#' @return Public la_temporal_query definition.
#' @export
#' @examples
#' temporal_query(c("A","B","A"),window=c(0,12),max_gap=c(2,4))
temporal_query <- function(pattern,window=c(0,Inf),min_gap=0,max_gap=Inf) {
 if(!is.character(pattern)||!length(pattern)||length(pattern)>5L||
    anyNA(pattern)||any(!nzchar(pattern))) stop('Declare one to five event labels.')
 if(!is.numeric(window)||is.complex(window)||length(window)!=2L||anyNA(window)||
    !is.finite(window[1L])||window[1L]<0||window[2L]<=window[1L]||
    !(is.finite(window[2L])||window[2L]==Inf)) stop('Invalid half-open time window.')
 expand<-function(v,infinite=FALSE) {
  if(length(pattern)==1L&&!length(v)&&is.numeric(v)) return(numeric())
  if(!is.numeric(v)||is.complex(v)||!length(v)||anyNA(v)||any(v<0)||
     any(!is.finite(v)&!(infinite&v==Inf))) stop('Invalid gap bounds.')
  if(length(v)==1L) v<-rep(v,length(pattern)-1L)
  if(length(v)!=length(pattern)-1L) stop('Require one bound per selected gap.')
  as.numeric(v)
 }
 lower<-expand(min_gap);upper<-expand(max_gap,TRUE)
 if(any(lower>upper)) stop('Minimum gap exceeds maximum gap.')
 structure(list(pattern=pattern,window=as.numeric(window),
   min_gap=lower,max_gap=upper),class='la_temporal_query')
}

la_temporal_queries <- function(queries) {
 if(inherits(queries,'la_temporal_query')) queries<-list(query=queries)
 if(!is.list(queries)||!length(queries)) stop('Provide temporal_query definitions.')
 if(is.null(names(queries))) names(queries)<-paste0('q',seq_along(queries))
 if(anyNA(names(queries))||anyDuplicated(names(queries))||any(!nzchar(names(queries))))
  stop('Query names must be distinct and nonempty.')
 lapply(queries,function(q) {
  if(!inherits(q,'la_temporal_query')||anyDuplicated(names(q))||
     !setequal(names(q),c('pattern','window','min_gap','max_gap'))) stop('Invalid query payload.')
  temporal_query(q$pattern,q$window,q$min_gap,q$max_gap)
 })
}

la_span_union <- function(z) {
 if(!length(z)) return(matrix(numeric(),ncol=2L))
 z<-matrix(z,ncol=2L);z<-z[z[,2L]>z[,1L],,drop=FALSE]
 if(!nrow(z)) return(z)
 z<-z[order(z[,1L],z[,2L]),,drop=FALSE]
 out<-z[1L,,drop=FALSE]
 if(nrow(z)>1L) for(i in 2:nrow(z)) {
  j<-nrow(out)
  if(z[i,1L]<=out[j,2L]) out[j,2L]<-max(out[j,2L],z[i,2L])
  else out<-rbind(out,z[i,])
 }
 out
}

# Bound a sum of IEEE binary64 values in the requested direction (-1 or +1).
la_time_sum <- function(x, y, direction) {
 total <- x + y
 overflow <- is.infinite(total) & is.finite(x) & is.finite(y) & total * direction < 0
 total[overflow] <- -.Machine$double.xmax * direction
 finite <- which(is.finite(total) & !overflow)
 if (!length(finite)) return(total)

 # FastTwoSum recovers the exact residual when the larger operand comes first.
 x_is_larger <- abs(x) >= abs(y)
 large <- ifelse(x_is_larger, x, y)[finite]
 small <- ifelse(x_is_larger, y, x)[finite]
 residual <- small - (total[finite] - large)
 adjust <- finite[residual * direction > 0]
 if (!length(adjust)) return(total)

 # Move one representable value. The half-spacing at a power of two may
 # round back to the original value, so retry with twice the step there.
 value <- total[adjust]
 step <- pmax(abs(value) * (.Machine$double.eps / 2),
              .Machine$double.xmin * .Machine$double.eps)
 moved <- value + direction * step
 same <- moved == value
 moved[same] <- value[same] + direction * (2 * step[same])
 total[adjust] <- moved
 total
}

# Fixed-tuple certainty uses outward gap bounds. Possible matching propagates
# unions of outward enclosures of feasible last-time intervals.
la_timed_match <- function(e,q,budget) {
 if(!nrow(e)) return(c(lower=FALSE,upper=FALSE))
 e<-e[order(e$position),,drop=FALSE];h<-nrow(e)
 time_lower<-as.numeric(e$time_lower);time_upper<-as.numeric(e$time_upper)
 low<-pmax(time_lower,q$window[1L]);high<-pmin(time_upper,q$window[2L])
 sure_node<-time_lower>=q$window[1L]&time_upper<=q$window[2L]
 possible<-vector('list',h);sure<-rep(FALSE,h)
 at<-which(e$event==q$pattern[1L]&low<high)
 for(i in at) possible[[i]]<-matrix(c(low[i],high[i]),ncol=2L)
 sure[at]<-sure_node[at]
 if(length(q$pattern)>1L) for(step in 2:length(q$pattern)) {
  min_gap<-q$min_gap[step-1L];max_gap<-q$max_gap[step-1L]
  next_possible<-vector('list',h);next_sure<-rep(FALSE,h)
  for(i in which(e$event==q$pattern[step]&low<high)) {
   previous<-which(seq_len(h)<i&lengths(possible)>0L)
   spans<-list()
   for(j in previous) {
    budget$used<-budget$used+nrow(possible[[j]])
    if(budget$used>budget$limit) stop('Timed-query state budget exhausted; no partial result returned.')
    p<-possible[[j]]
    a<-pmax(low[i],la_time_sum(p[,1L],min_gap,-1L))
    b<-pmin(high[i],la_time_sum(p[,2L],max_gap,1L))
    keep<-a<b
    if(any(keep)) spans[[length(spans)+1L]]<-cbind(a[keep],b[keep])
    if(sure[j]&&sure_node[i]&&
       (min_gap==0||la_time_sum(time_lower[i],-time_upper[j],-1L)>=min_gap)&&
       (max_gap==Inf||la_time_sum(time_upper[i],-time_lower[j],1L)<=max_gap))
     next_sure[i]<-TRUE
   }
   if(length(spans)) next_possible[[i]]<-la_span_union(do.call(rbind,spans))
  }
  possible<-next_possible;sure<-next_sure
 }
 c(lower=any(sure),upper=any(lengths(possible)>0L))
}

la_project_temporal_query <- function(q,preserve) {
 at<-which(q$pattern%in%preserve)
 if(!length(at)) return(NULL)
 lower<-upper<-numeric(length(at)-1L)
 for(i in seq_along(lower)) {
  edges<-seq.int(at[i],at[i+1L]-1L)
  lower[i]<-Reduce(function(x,y) la_time_sum(x,y,-1L),q$min_gap[edges])
  upper[i]<-Reduce(function(x,y) la_time_sum(x,y,1L),q$max_gap[edges])
 }
 temporal_query(q$pattern[at],q$window,lower,upper)
}

#' Evaluate repeated timed patterns from public interval events
#'
#' Lower bounds count cases with a fixed retained match that satisfies the
#' query for every contained time. Upper bounds count possible matches of the
#' pattern projected onto ALL-preserved labels, summing intervening gap limits.
#' If no query label is preserved the upper bound is the complete roster.
#' Missing context is never interpreted as original absence.
#'
#' Bounds are conservative finite-cohort identification bounds, conditional on
#' the producer's truthful containment, documentary-order and hard-preservation
#' contract. Time and gap intervals are rounded outward in floating-point
#' calculations, which can widen the bounds. They are not sampling CIs.
#' Query length does not extend the release's bounded-positive-knowledge
#' privacy model.
#' @param x Public la_temporal_release or its la_temporal_index.
#' @param queries One temporal_query or named list of definitions.
#' @param max_states Finite per-query computation budget.
#' @param return_units Return public anonymous-unit indicators when TRUE.
#' @return la_temporal_patterns with fractions, definitions and explicit scope.
#' @export
temporal_patterns <- function(x,queries,max_states=1000000L,return_units=FALSE) {
 indexed<-inherits(x,'la_temporal_index')
 if(indexed) x<-la_expand_temporal_index(x)
 x<-la_public_temporal(x);queries<-la_temporal_queries(queries)
 scalar(max_states,'max_states',1,TRUE,FALSE)
 if(!is.logical(return_units)||length(return_units)!=1L||is.na(return_units)) stop('Invalid return_units flag.')
 if(indexed&&any(!unlist(lapply(queries,function(q)q$pattern))%in%x$parameters$index_labels))
  stop('Query labels are outside this index projection.')
 split_events<-lapply(x$subjects$id,function(id) x$events[x$events$id==id,,drop=FALSE])
 summary<-units<-list()
 for(name in names(queries)) {
  q<-queries[[name]];p<-la_project_temporal_query(q,x$parameters$preserve)
  budget<-new.env(parent=emptyenv());budget$used<-0;budget$limit<-max_states
  z<-t(vapply(split_events,function(e) {
   a<-la_timed_match(e,q,budget)['lower']
   b<-if(is.null(p)) TRUE else la_timed_match(e,p,budget)['upper']
   c(lower=unname(a),upper=unname(b))
  },logical(2)))
  if(any(z[,1L]>z[,2L])) stop('Inconsistent pattern bounds.')
  summary[[name]]<-data.frame(query=name,roster_units=nrow(z),
    definitely_matches=sum(z[,1L]),possibly_matches=sum(z[,2L]),
    lower=mean(z[,1L]),upper=mean(z[,2L]),states=budget$used)
  if(return_units) units[[name]]<-data.frame(query=name,id=x$subjects$id,
    lower=z[,1L],upper=z[,2L])
 }
 structure(list(fractions=do.call(rbind,summary),queries=queries,
   units=if(return_units)do.call(rbind,units) else NULL,
   definition=list(clock=x$parameters$clock,time_unit=x$parameters$time_unit,
     protection_unit=x$parameters$protection_unit,
     meaning='Existential noncontiguous documentary subsequences; half-open windows; closed nonnegative gap bounds',
     uncertainty='Conservative recorded-cohort identification; no population CI'),
   assurance='Conditional source preservation/order/containment; actual public audit passed. No membership, absence or repeated-release guarantee.'),
   class='la_temporal_patterns')
}

#' Build a public dictionary index for selected temporal labels
#'
#' Lossless for temporal_patterns queries using the selected labels. Other
#' events and their counts are dropped; positions are reconstructed within
#' selected sequences. This is postprocessing of the SAME protected artifact,
#' not a new anonymisation algorithm or DP guarantee.
#' @param x Public temporal release.
#' @param labels Distinct selected labels, including labels absent in this file.
#' @return Public la_temporal_index containing only a roster, token dictionary,
#'   anonymous-unit token sequences and the restricted release contract.
#' @export
temporal_index <- function(x,labels) {
 x<-la_public_temporal(x)
 if(!is.character(labels)||!length(labels)||anyNA(labels)||anyDuplicated(labels)||any(!nzchar(labels)))
  stop('Declare distinct nonempty index labels.')
 e<-x$events[x$events$event%in%labels,,drop=FALSE]
 d<-unique(e[c('event','time_lower','time_upper')]);rownames(d)<-NULL
 token<-integer(nrow(e))
 for(i in seq_len(nrow(d))) token[e$event==d$event[i]&e$time_lower==d$time_lower[i]&e$time_upper==d$time_upper[i]]<-i
 sequences<-stats::setNames(lapply(x$subjects$id,function(id) {
  at<-which(e$id==id);token[at[order(e$position[at])]]
 }),x$subjects$id)
 parameters<-x$parameters
 parameters$preserve<-intersect(parameters$preserve,labels)
 parameters$index_labels<-labels
 out<-structure(list(subjects=x$subjects,dictionary=d,sequences=sequences,
   privacy=x$privacy,parameters=parameters),class='la_temporal_index')
 la_public_temporal(la_expand_temporal_index(out))
 out
}

la_expand_temporal_index <- function(x) {
 if(!inherits(x,'la_temporal_index')||!is.list(x)||anyDuplicated(names(x))||
    !setequal(names(x),c('subjects','dictionary','sequences','privacy','parameters')))
  stop('Invalid public index payload.')
 d<-x$dictionary;s<-x$subjects
 if(!is.data.frame(d)||!identical(names(d),c('event','time_lower','time_upper'))||
    !is.list(x$sequences)||!identical(names(x$sequences),s$id)) stop('Invalid index dictionary/roster.')
 rows<-lapply(seq_along(x$sequences),function(i) {
  z<-x$sequences[[i]]
  if(!is.numeric(z)||anyNA(z)||any(!is.finite(z))||any(z<1|z>nrow(d)|z!=floor(z)))
   stop('Invalid index tokens.')
  data.frame(id=rep(s$id[i],length(z)),position=seq_along(z),d[z,,drop=FALSE])
 })
 e<-do.call(rbind,rows);rownames(e)<-NULL
 structure(list(subjects=s,events=e,method='temporal_index_projection',
   privacy=x$privacy,parameters=x$parameters,verification=list(complete=TRUE,passed=TRUE)),
   class='la_temporal_release')
}

#' @rdname temporal_patterns
#' @param ... Unused print arguments.
#' @export
print.la_temporal_patterns <- function(x,...) {
 cat('Public timed-pattern identification bounds\n')
 print(x$fractions,row.names=FALSE);invisible(x)
}

#' @rdname temporal_index
#' @param ... Unused print arguments.
#' @export
print.la_temporal_index <- function(x,...) {
 cat('Public temporal dictionary index:',nrow(x$subjects),'units,',
     nrow(x$dictionary),'tokens,',sum(lengths(x$sequences)),'selected events\n')
 invisible(x)
}
