# Disjoint intervals make point containment equivalent to one token per label.
# This validation is essential: equality-only checking of overlapping intervals
# is not a complete audit of point background knowledge.
la_temporal_source <- function(x) {
 if(!inherits(x,c('la_temporal_release','la_event_cohort'))) stop('Require a temporal release or private event cohort.')
 y<-x;class(y)<-'la_pattern_release';y<-validate_pattern_release(y)
 for(label in unique(y$events$event)) {
  b<-unique(y$events[y$events$event==label,c('time_lower','time_upper'),drop=FALSE])
  b<-b[order(b$time_lower,b$time_upper),,drop=FALSE]
  if(nrow(b)>1L&&any(b$time_lower[-1L]<b$time_upper[-nrow(b)]))
   stop('Intervals for an activity overlap; equality-token checking cannot certify point knowledge.')
 }
 # Unqueried neighbours must not tighten effective intervals. With both bounds
 # nondecreasing, contained chronological query points extend to the full path.
 for(id in unique(y$events$id)) {
  e<-y$events[y$events$id==id,,drop=FALSE]
  if(any(diff(e$time_lower)<0)||any(diff(e$time_upper)<0))
   stop('Interval endpoints are not nondecreasing in documentary order; neighbouring events can tighten point compatibility.')
 }
 y
}

la_temporal_tokens <- function(e) {
 cells<-unique(e[c('event','time_lower','time_upper')]);rownames(cells)<-NULL
 if(!nrow(e)) return(list(cells=cells,tokens=integer()))
 # Exact numeric matching; strings are used only for the categorical label.
 tokens<-integer(nrow(e))
 for(i in seq_len(nrow(cells))) tokens[e$event==cells$event[i]&e$time_lower==cells$time_lower[i]&e$time_upper==cells$time_upper[i]]<-i
 list(cells=cells,tokens=tokens)
}

#' Audit joint event and exact elapsed-time knowledge
#'
#' Positive ordered, noncontiguous knowledge has length at most two. A known
#' point matches a half-open released interval by containment. Distinct intervals
#' of each activity must be disjoint, so all possible point queries reduce to
#' the enumerated interval-token queries. Both endpoint sequences must also be
#' nondecreasing within each case; otherwise unqueried neighbours tighten times.
#' Contained chronological query points then extend to the full ordered path.
#' This does not cover uncertain time
#' ranges spanning intervals, known absence, path length, extra covariates,
#' repeated releases or membership privacy. Documentary order includes ties.
#' The complete roster and sensitive marginal are disclosed. Private output.
#' @param x Private event cohort or la_temporal_release.
#' @param k,L,confidence Bounds, defaulting to release metadata. L is 1 or 2.
#' @param max_patterns Enumeration budget; incomplete audits error.
#' @return Private complete audit, worst-case support and posterior and pattern
#'   census. An empty census is explicitly vacuous, not useful protection.
#' @export
audit_temporal_events <- function(x,k=NULL,L=NULL,confidence=NULL,max_patterns=100000L) {
 y<-la_temporal_source(x)
 if(is.null(k)) k<-x$privacy$k
 if(is.null(L)) L<-x$privacy$L
 if(is.null(confidence)) confidence<-x$privacy$confidence
 scalar(k,'k',2,TRUE,FALSE);scalar(L,'L',1,TRUE,FALSE);scalar(confidence,'confidence')
 scalar(max_patterns,'max_patterns',1,TRUE,FALSE)
 if(L>2||confidence>1||nrow(y$subjects)<k) stop('Require L <= 2, confidence <= 1 and at least k roster units.')
 t<-la_temporal_tokens(y$events);P<-nrow(t$cells)
 # Independent of the recursive miner used to build optimisation constraints.
 # Each case contributes once per singleton/pair, including repeated tokens.
 keys<-list();cats<-list();levels<-sort(unique(y$subjects$sensitive))
 for(i in seq_len(nrow(y$subjects))) {
  a<-t$tokens[y$events$id==y$subjects$id[i]];n<-length(a)
  if(!n) next
  q<-paste0(a,':0')
  if(L==2L&&n>1L) for(j in seq_len(n-1L)) q<-c(q,paste0(a[j],':',a[seq.int(j+1L,n)]))
  q<-unique(q)
  if(length(q)) {keys[[length(keys)+1L]]<-q;cats[[length(cats)+1L]]<-rep(match(y$subjects$sensitive[i],levels),length(q))}
 }
 allkeys<-as.character(unlist(keys,use.names=FALSE));symbols<-sort(unique(allkeys))
 if(length(symbols)>max_patterns) stop('Pattern budget exhausted; no partial temporal audit returned.')
 counts<-matrix(0,length(symbols),length(levels))
 if(length(allkeys)) {
  code<-match(allkeys,symbols)+(unlist(cats,use.names=FALSE)-1L)*length(symbols)
  counts[]<-tabulate(code,nbins=length(counts))
 }
 support<-rowSums(counts);posterior<-if(length(symbols)) apply(counts/support,1L,max) else numeric()
 bad<-support<k|posterior>confidence
 parts<-strsplit(symbols,':',fixed=TRUE)
 census<-data.frame(first=as.integer(vapply(parts,`[`,character(1),1L)),
  second=as.integer(vapply(parts,`[`,character(1),2L)),support=support,maximum_posterior=posterior)
 list(complete=TRUE,passed=!any(bad),vacuous=!length(symbols),checked_patterns=length(symbols),
  violating_patterns=sum(bad),minimum_support=if(length(support)) min(support) else NA_real_,
  maximum_posterior=if(length(posterior)) max(posterior) else NA_real_,
  cells=t$cells,census=census,scope='PRIVATE bounded positive exact-point/label knowledge; disjoint intervals; no membership, absence or external-knowledge guarantee')
}

# Minimum total event-instance width over all segmentations of ordered occupied
# base cells. The privacy support uses the union of CASES, not event counts.
la_temporal_partition <- function(e,s,k,confidence,max_width=Inf) {
 if(!nrow(e)) return(e)
 b<-unique(e[c('time_lower','time_upper')]);b<-b[order(b$time_lower,b$time_upper),,drop=FALSE];m<-nrow(b)
 bin<-integer(nrow(e))
 for(j in seq_len(m)) bin[e$time_lower==b$time_lower[j]&e$time_upper==b$time_upper[j]]<-j
 membership<-matrix(FALSE,nrow(s),m)
 membership[cbind(match(e$id,s$id),bin)]<-TRUE
 instances<-tabulate(bin,nbins=m);lev<-unique(s$sensitive);category<-match(s$sensitive,lev)
 cost<-rep(Inf,m+1L);cost[1L]<-0;previous<-rep(NA_integer_,m)
 for(start in seq_len(m)) {
  if(!is.finite(cost[start])) next
  hit<-rep(FALSE,nrow(s));n_events<-0
  for(end in seq.int(start,m)) {
   width<-b$time_upper[end]-b$time_lower[start]
   if(width>max_width) break
   hit<-hit|membership[,end];n_events<-n_events+instances[end];support<-sum(hit)
   if(support<k||max(tabulate(category[hit],nbins=length(lev)))/support>confidence) next
   candidate<-cost[start]+n_events*width
   if(!is.finite(candidate)) stop('Interval objective overflow; rescale time.')
   if(candidate<cost[end+1L]) {cost[end+1L]<-candidate;previous[end]<-start}
  }
 }
 if(!is.finite(cost[m+1L])) return(NULL)
 end<-m
 while(end>0L) {
  start<-previous[end];at<-bin>=start&bin<=end
  e$time_lower[at]<-b$time_lower[start];e$time_upper[at]<-b$time_upper[end];end<-start-1L
 }
 attr(e,'singleton_width_objective')<-cost[m+1L];e
}

la_temporal_mdav <- function(e,t,breaks,k) {
 if(!requireNamespace('sdcMicro',quietly=TRUE)) stop('Install sdcMicro for actual MDAV grouping.')
 # Too few events cannot have k distinct cases; retain one envelope for the
 # common repair/check, which can delete it or reject a preservation conflict.
 means<-if(length(t)<k) rep(mean(t),length(t)) else
  as.numeric(sdcMicro::microaggregation(data.frame(time=t),aggr=k,method='mdav')$mx[,1L])
 if(length(means)!=length(t)||any(!is.finite(means))) stop('Invalid actual MDAV result.')
 for(v in unique(means)) {
  at<-means==v;cell<-findInterval(t[at],breaks)
  e$time_lower[at]<-breaks[min(cell)];e$time_upper[at]<-breaks[max(cell)+1L]
 }
 # Means can coincide; common envelopes are intentionally combined. Public-grid
 # envelopes can overlap, so merge their connected components before auditing.
 b<-unique(e[c('time_lower','time_upper')]);b<-b[order(b$time_lower,b$time_upper),,drop=FALSE]
 components<-list();lo<-b$time_lower[1L];hi<-b$time_upper[1L]
 if(nrow(b)>1L) for(i in 2:nrow(b)) {
  if(b$time_lower[i]<hi) hi<-max(hi,b$time_upper[i]) else {
   components[[length(components)+1L]]<-c(lo,hi);lo<-b$time_lower[i];hi<-b$time_upper[i]
  }
 }
 components[[length(components)+1L]]<-c(lo,hi)
 oldlo<-e$time_lower;oldhi<-e$time_upper
 for(b in components) {at<-oldlo>=b[1L]&oldhi<=b[2L];e$time_lower[at]<-b[1L];e$time_upper[at]<-b[2L]}
 e
}

la_temporal_suppress <- function(y,k,L,confidence,preserve,weights,max_patterns,timeout) {
 tok<-la_temporal_tokens(y$events);P<-nrow(tok$cells)
 seqs<-lapply(y$subjects$id,function(id) tok$tokens[y$events$id==id])
 levels<-unique(y$subjects$sensitive);cat<-match(y$subjects$sensitive,levels)
 singleton<-enumerate_sequence_support(seqs,max_patterns,max_length=1L)
 badone<-vapply(singleton$supports,function(ids) length(ids)<k||max(tabulate(cat[ids],nbins=length(levels)))/length(ids)>confidence,logical(1))
 forced<-as.integer(unlist(singleton$patterns[badone],use.names=FALSE))
 if(any(tok$cells$event[forced]%in%preserve)) stop('Preservation conflicts with joint knowledge in the selected partition; coarser partitions or other mechanisms were not ruled out.')
 work<-lapply(seqs,function(a) a[!a%in%forced])
 scan<-enumerate_sequence_support(work,max_patterns,max_length=L)
 bad<-vapply(scan$supports,function(ids) length(ids)<k||max(tabulate(cat[ids],nbins=length(levels)))/length(ids)>confidence,logical(1))
 clauses<-c(lapply(forced,function(j) j),lapply(scan$patterns[bad],unique))
 # Hit all ordered endpoint inversions as well. This sufficient structural
 # family permits complete point auditing without ignoring other emitted rows.
 inversions<-list()
 for(a in seqs) if(length(a)>1L) for(i in seq_len(length(a)-1L)) {
  later<-unique(a[seq.int(i+1L,length(a))]);first<-a[i]
  bad_order<-tok$cells$time_lower[first]>tok$cells$time_lower[later]|
   tok$cells$time_upper[first]>tok$cells$time_upper[later]
  if(any(bad_order)) for(second in later[bad_order]) inversions[[length(inversions)+1L]]<-sort(unique(c(first,second)))
 }
 clauses<-c(clauses,inversions)
 if(length(clauses)) clauses<-clauses[!duplicated(vapply(clauses,paste,character(1),collapse=','))]
 solution<-rep(0,P);solver<-'Identity: no violations';objective<-0
 if(length(clauses)) {
  if(!requireNamespace('highs',quietly=TRUE)) stop('Install highs for exact interval-token suppression.')
  if(!requireNamespace('Matrix',quietly=TRUE)) stop('Install Matrix for sparse exact interval-token suppression.')
  if(sum(lengths(clauses))>2e6) stop('Finite sparse interval-token optimisation budget exceeded.')
  a<-Matrix::sparseMatrix(i=rep(seq_along(clauses),lengths(clauses)),j=unlist(clauses,use.names=FALSE),
   x=1,dims=c(length(clauses),P))
  upper<-as.numeric(!tok$cells$event%in%preserve)
  if(any(as.numeric(a%*%upper)<1)) stop('Preservation conflicts with joint knowledge in the selected partition; coarser partitions or other mechanisms were not ruled out.')
  costs<-as.numeric(tabulate(tok$tokens,nbins=P))*weights[tok$cells$event]
  if(any(!is.finite(costs))) stop('Suppression objective overflow.')
  fit<-highs::highs_solve(L=as.numeric(costs),lower=rep(0,P),upper=upper,A=a,lhs=rep(1,nrow(a)),rhs=rep(Inf,nrow(a)),
   types=rep('I',P),control=list(time_limit=timeout,log_to_console=FALSE,mip_rel_gap=0,mip_abs_gap=0))
  if(!identical(as.integer(fit$status),7L)) stop(paste('No proven optimal conditional token suppression:',fit$status_message))
  solution<-fit$primal_solution
  if(length(solution)!=P||any(!is.finite(solution))||any(abs(solution-round(solution))>1e-6)) stop('Invalid token integer solution.')
  solution<-round(solution)
  if(any(solution<0|solution>upper)||any(as.numeric(a%*%solution)<1)) stop('Independent token-suppression feasibility check failed.')
  objective<-sum(costs*solution);solver<-'HiGHS exact suppression conditional on partition'
 }
 list(keep=!tok$tokens%in%which(solution==1),objective=objective,solver=solver,
  violating_patterns=length(forced)+sum(bad),order_constraints=length(inversions),removed_cells=tok$cells[solution==1,,drop=FALSE])
}

#' Generalise event times and suppress unsafe joint interval patterns
#'
#' All times are elapsed from each original first event, before deletion.
#' Adaptive partitioning minimises total event-instance interval width subject
#' to singleton case support and sensitive posterior, over contiguous unions of
#' public base cells. Then a binary hitting set optimally deletes interval tokens
#' for the joint length-one/two contract, conditional on that partition. This is
#' restricted to outputs with both interval endpoints nondecreasing within a
#' case, preventing extra timing inference from unqueried neighbouring events.
#' It is not joint optimality over all partitions and suppressions. Preserved activities
#' retain every occurrence or the procedure fails without output.
#' Local suppression is an alternative: per-case exact endpoint chains and
#' pattern cuts are combined greedily with complete repeated verification.
#' It avoids mandatory global token removal but has no global optimum claim.
#'
#' Fixed partitioning uses the supplied base cells unchanged. MDAV partitioning
#' executes actual sdcMicro within each activity on event times, envelopes each
#' mean group on the public grid, coalesces overlaps, and applies the same
#' singleton repair without splitting those groups. Means are not published.
#' This adapted pipeline is not an intrinsic sdcMicro longitudinal guarantee.
#' Final checking counts distinct cases, including for repeated events.
#'
#' The public release contains only the common event/interval payload and bounds.
#' Raw clocks, source correspondence and optimisation diagnostics are separate
#' PRIVATE data when return_audit=TRUE. Data-dependent partition selection is
#' not differentially private. The bounded model does not provide full EHR,
#' membership, absence, length or repeated-release protection.
#' @param x Private event_cohort with complete roster and raw source clocks.
#' @param breaks Finite strictly increasing nonnegative public cell boundaries,
#'   starting at zero. All original elapsed times must be below the last bound.
#' @param k,L,confidence Support/posterior bounds; L is 1 or 2.
#' @param preserve Public activity labels whose every occurrence must remain.
#' @param partition Adaptive, fixed, or actual MDAV plus common repair.
#' @param max_width Positive maximum interval width, scalar or complete named
#'   activity vector; Inf allowed. Constraints apply before suppression. Failure
#'   concerns the selected finite partition family, not every possible mechanism.
#' @param weights Positive public activity weights for deleted event instances,
#'   scalar or complete named vector; default one.
#' @param max_patterns Complete pattern budget, failing closed.
#' @param timeout Positive HiGHS time limit in seconds in global mode (requiring
#'   optimal status), or total repair time budget in local mode.
#' @param partition_support Singleton partition support target, at least k.
#'   Larger public targets explore coarser partitions before joint suppression.
#'   For each activity it is capped at its distinct-case count, but never below k.
#'   This tuning parameter is not an additional joint-risk guarantee.
#' @param suppression Global optimal token deletion, or local event deletion.
#'   Local repair first keeps a maximum-weight endpoint chain in each case, then
#'   greedily eliminates unsafe patterns using exact minimum-cost per-case cuts.
#'   All patterns are re-mined until safe; newly unsafe patterns are not ignored.
#'   Deletions cannot create positive patterns, so it terminates within the event
#'   count or fails on a budget/preservation conflict. It is not globally optimal.
#' @param return_audit Return release and separate PRIVATE correspondence/audit.
#' @return la_temporal_release, or list(release,audit). Only the release is the
#'   protected payload. An independent final audit must pass before return.
#' @references Rafiei, Wagner and van der Aalst (2020), TLKC-Privacy Model for
#'   Process Mining. https://www.vdaalst.com/publications/p1153.pdf
#' @export
anonymize_temporal_events <- function(x,breaks,k=5L,L=2L,confidence=.8,preserve=character(),
 partition=c('adaptive','fixed','mdav'),max_width=Inf,weights=1,max_patterns=100000L,timeout=30,return_audit=FALSE,partition_support=k,
 suppression=c('global','local')) {
 if(!inherits(x,'la_event_cohort')) stop('Require original private event_cohort.')
 partition<-match.arg(partition);suppression<-match.arg(suppression);scalar(k,'k',2,TRUE,FALSE);scalar(L,'L',1,TRUE,FALSE)
 scalar(confidence,'confidence');scalar(timeout,'timeout');scalar(max_patterns,'max_patterns',1,TRUE,FALSE)
 scalar(partition_support,'partition_support',k,TRUE,FALSE)
 if(L>2||confidence>1||nrow(x$subjects)<k) stop('Require L <= 2, confidence <= 1 and roster size >= k.')
 if(!is.logical(return_audit)||length(return_audit)!=1L||is.na(return_audit)) stop('return_audit must be logical.')
 if(!is.numeric(breaks)||is.complex(breaks)||length(breaks)<2L||any(!is.finite(breaks))||breaks[1L]!=0||any(diff(breaks)<=0)) stop('Provide finite increasing public breaks starting at zero.')
 y<-tlkc_source(x);t<-tlkc_original_relative_times(x,y)
 if(any(t<0|t>=utils::tail(breaks,1L))) stop('Original elapsed times lie outside the public time grid.')
 labels<-sort(unique(y$events$event))
 if(!is.character(preserve)||anyNA(preserve)||anyDuplicated(preserve)||any(!preserve%in%labels)) stop('Preserved labels must be distinct observed activities.')
 expand<-function(v,name,infinite=FALSE) {
  if(!is.numeric(v)||is.complex(v)||anyNA(v)||any(v<=0)||any(!is.finite(v)&!(infinite&v==Inf))) stop(paste('Invalid',name))
  if(length(v)==1L&&is.null(names(v))) return(stats::setNames(rep(v,length(labels)),labels))
  if(is.null(names(v))||anyNA(names(v))||anyDuplicated(names(v))||!setequal(names(v),labels)) stop(paste('Require scalar or complete named',name))
  v[labels]
 }
 max_width<-expand(max_width,'max_width',TRUE);weights<-expand(weights,'weights')
 at<-findInterval(t,breaks);y$events$time_lower<-breaks[at];y$events$time_upper<-breaks[at+1L]
 singleton_removed<-character();partition_objective<-0
 for(label in labels) {
  rows<-which(y$events$event==label);e<-y$events[rows,,drop=FALSE]
  if(partition=='mdav') e<-la_temporal_mdav(e,t[rows],breaks,k)
  stage_k<-max(k,min(partition_support,length(unique(e$id))))
  if(partition!='fixed') e<-la_temporal_partition(e,y$subjects,stage_k,confidence,max_width[label]) else
   if(any(e$time_upper-e$time_lower>max_width[label])) e<-NULL
  if(is.null(e)) {
   if(label%in%preserve) stop(paste('Preserved activity has no feasible singleton partition under the public grid/width budget:',label))
   singleton_removed<-c(singleton_removed,label)
  } else {
   y$events[rows,c('time_lower','time_upper')]<-e[c('time_lower','time_upper')]
   partition_objective<-partition_objective+sum(e$time_upper-e$time_lower)
  }
 }
 source_rows<-which(!y$events$event%in%singleton_removed);y$events<-y$events[source_rows,,drop=FALSE]
 # Cross-activity endpoint inversions are repaired by the optimiser. Validate
 # the full structural contract after repair, not at this intermediate stage.
 repair<-if(suppression=='global') la_temporal_suppress else la_temporal_local_suppress
 opt<-repair(y,k,L,confidence,preserve,weights,max_patterns,timeout)
 source_rows<-source_rows[opt$keep];e<-y$events[opt$keep,,drop=FALSE];s<-y$subjects
 old<-s$id;permutation<-sample.int(nrow(s));s<-s[permutation,,drop=FALSE];old<-s$id;s$id<-paste0('r',seq_len(nrow(s)))
 e$id<-s$id[match(e$id,old)]
 if(nrow(e)) e$position<-as.integer(stats::ave(seq_len(nrow(e)),e$id,FUN=seq_along))
 event_map<-data.frame(source_row=source_rows,released_id=e$id,position=e$position)
 e<-e[order(match(e$id,s$id),e$position),,drop=FALSE];rownames(s)<-rownames(e)<-NULL
 out<-structure(list(subjects=s,events=e,method=paste0('temporal_intervals_',partition),
  privacy=list(k=k,L=L,confidence=confidence,knowledge='positive activity/exact-elapsed-point subsequences; disjoint half-open intervals'),
  parameters=list(breaks=breaks,partition=partition,preserve=preserve,max_width=max_width,partition_support=partition_support,suppression=suppression,
   time_unit=if(is.null(x$time_unit)) 'unspecified' else x$time_unit,
   protection_unit=if(is.null(x$protection_unit)) 'declared_roster_unit' else x$protection_unit,
   clock='elapsed since ORIGINAL first recorded event',order='documentary source order, including ties')),
  class='la_temporal_release')
 check<-audit_temporal_events(out,max_patterns=max_patterns)
 if(!check$passed) stop('Independent final joint temporal audit failed; no release returned.')
 # Do not put the source-dependent pattern census in the public payload.
 out$verification<-list(complete=TRUE,passed=TRUE)
 if(!return_audit) return(out)
 list(release=out,audit=list(subject_map=data.frame(original_id=old,released_id=s$id),event_map=event_map,
  singleton_removed=singleton_removed,singleton_width_objective=partition_objective,
  conditional_suppression_objective=opt$objective,solver=opt$solver,removed_cells=opt$removed_cells,order_constraints=opt$order_constraints,
  conditional_optimal=suppression=='global',repair_rounds=opt$rounds,verification=check,
  scope='PRIVATE source-dependent correspondence and optimisation diagnostics; never append to release'))
}
