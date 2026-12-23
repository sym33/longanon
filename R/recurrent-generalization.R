#' Coarsen a common time partition until recurrent joint queries pass
#'
#' Preserves EVERY original event and the original first-record clock. Starting
#' from the public grid, each step audits all singleton/pair activity-point
#' patterns and merges an adjacent pair of time cells touching a violation.
#' Among these local choices it minimizes the event-weighted increase in interval
#' width. All labels use the same partition, preserving monotone endpoints.
#' Every change is re-audited; sensitive proportions are NOT assumed monotone.
#'
#' A single-cell feasibility check rejects source label-pattern conflicts that
#' no time coarsening in this no-deletion family can repair. At most B-1 merges
#' are possible for B initial cells, subject to explicit budgets. This is a
#' qualified greedy joint-grid generalisation, not a global optimum or a
#' reproduction of an independently named original algorithm.
#'
#' This addresses the preservation conflict of repeated labels when a singleton
#' partition is followed only by deletion. It retains the same LIMITED positive
#' exact-point L<=2 model, not DP, membership, absence or serial protection.
#' @param x Private event_cohort.
#' @param breaks Finite increasing public time grid starting at zero.
#' @param k,L,confidence Required actual point-query compatibility coordinates.
#' @param max_merges Finite allowed number of adjacent-cell merges.
#' @param max_patterns,timeout Explicit audit/resource budgets.
#' @param return_audit Return separate PRIVATE correspondence and merge diagnostics.
#' @return Public la_temporal_release or list(release,audit).
#' @export
anonymize_recurrent_events <- function(x,breaks,k=5L,L=2L,confidence=.8,
 max_merges=1000L,max_patterns=100000L,timeout=30,return_audit=FALSE) {
 if(!inherits(x,'la_event_cohort')) stop('Require a private event_cohort.')
 scalar(k,'k',2,TRUE,FALSE);scalar(L,'L',1,TRUE,FALSE);scalar(confidence,'confidence')
 scalar(max_merges,'max_merges',0,TRUE,FALSE);scalar(max_patterns,'max_patterns',1,TRUE,FALSE);scalar(timeout,'timeout')
 if(L>2||confidence>1||nrow(x$subjects)<k) stop('Invalid recurrent-event protection contract.')
 if(!is.numeric(breaks)||is.complex(breaks)||length(breaks)<2L||any(!is.finite(breaks))||
    breaks[1]!=0||any(diff(breaks)<=0)) stop('Declare finite increasing public breaks from zero.')
 if(!is.logical(return_audit)||length(return_audit)!=1L||is.na(return_audit)) stop('Invalid audit flag.')
 y<-tlkc_source(x);time<-tlkc_original_relative_times(x,y)
 if(any(time<0|time>=utils::tail(breaks,1))) stop('Source times outside the declared grid.')
 preserve<-sort(unique(y$events$event))
 permutation<-sample.int(nrow(y$subjects));s<-y$subjects[permutation,,drop=FALSE]
 old<-s$id;s$id<-paste0('r',seq_len(nrow(s)));rownames(s)<-NULL
 original<-y$events
 make<-function(grid) {
  e<-original;bin<-findInterval(time,grid)
  e$time_lower<-grid[bin];e$time_upper<-grid[bin+1L]
  e$id<-s$id[match(e$id,old)]
  e$position<-as.integer(stats::ave(seq_len(nrow(e)),e$id,FUN=seq_along))
  e<-e[order(match(e$id,s$id),e$position),,drop=FALSE];rownames(e)<-NULL
  structure(list(subjects=s,events=e,method='recurrent_joint_grid',
   privacy=list(k=k,L=L,confidence=confidence,
     knowledge='positive activity/exact-elapsed-point subsequences; disjoint half-open intervals'),
   parameters=list(breaks=grid,partition='joint_grid',preserve=preserve,
     time_unit=if(is.null(x$time_unit))'unspecified' else x$time_unit,
     protection_unit=if(is.null(x$protection_unit))'declared_roster_unit' else x$protection_unit,
     clock='elapsed since ORIGINAL first recorded event',order='documentary source order, including ties'),
   verification=list(complete=TRUE,passed=TRUE)),class='la_temporal_release')
 }
 start<-proc.time()[3];grid<-breaks
 coarse<-audit_temporal_events(make(c(0,utils::tail(breaks,1))),max_patterns=max_patterns)
 if(!coarse$passed) stop('Preservation conflicts with the untimed source label model; no feasible no-deletion joint-grid release.')
 rounds<-0L
 repeat {
  if(proc.time()[3]-start>timeout) stop('Joint-grid time budget exhausted; no release returned.')
  r<-make(grid);a<-audit_temporal_events(r,max_patterns=max_patterns)
  if(a$passed) break
  if(rounds>=max_merges) stop('Joint-grid merge budget exhausted; no release returned.')
  bad<-a$census[a$census$support<k|a$census$maximum_posterior>confidence,,drop=FALSE]
  bad<-bad[order(bad$support,-bad$maximum_posterior,bad$first,bad$second),,drop=FALSE]
  tokens<-c(bad$first[1L],bad$second[1L]);tokens<-tokens[tokens>0]
  bins<-match(a$cells$time_lower[tokens],utils::head(grid,-1))
  boundary<-sort(unique(c(bins,bins+1L)))
  boundary<-boundary[boundary>1L&boundary<length(grid)]
  if(!length(boundary)) stop('No admissible joint-grid merge; no release returned.')
  count<-tabulate(findInterval(time,grid),nbins=length(grid)-1L)
  width<-diff(grid)
  cost<-vapply(boundary,function(j)count[j-1L]*width[j]+count[j]*width[j-1L],numeric(1))
  grid<-grid[-boundary[which.min(cost)]];rounds<-rounds+1L
 }
 if(!return_audit) return(r)
 e<-original;e$id<-s$id[match(e$id,old)]
 e$position<-as.integer(stats::ave(seq_len(nrow(e)),e$id,FUN=seq_along))
 list(release=r,audit=list(subject_map=data.frame(original_id=old,released_id=s$id),
   event_map=data.frame(source_row=seq_len(nrow(e)),released_id=e$id,position=e$position),
   merges=rounds,verification=a,
   scope='PRIVATE greedy merge count and source correspondence; all original events retained; no global optimality claim'))
}
