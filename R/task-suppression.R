#' Optimise global activity suppression under bounded TLKC knowledge and task constraints
#'
#' An exact alternative to the published greedy TLKC algorithm, not its
#' reproduction. A surviving positive subsequence keeps its original case
#' support and sensitive posterior under global activity deletion. Thus every
#' originally violating pattern must lose at least one of its activity labels.
#' A binary weighted hitting-set model minimises removed event-instance cost,
#' while hard constraints retain every occurrence of declared activities.
#' Optimality is only within global whole-activity suppression, not arbitrary
#' individual-event editing, generalisation or all anonymisation mechanisms.
#' Both MIP gap targets are zero; numerical solver tolerances still apply.
#' Relative mode anchors times before deletion, preserving this argument.
#' Sequence mode does not protect absolute time, length, absence or membership.
#' @param x Original private event_cohort, including an explicit complete roster.
#' @param k,L,confidence Bounded positive-knowledge support/posterior parameters.
#' @param preserve Public activity labels whose occurrences must not be removed.
#'   Infeasible constraints fail without a release.
#' @param weights Optional complete named positive public per-instance costs for
#'   observed activity labels. Default one; source event counts form private costs.
#' @param knowledge Labels only or label/relative-time knowledge.
#' @param max_patterns Enumeration budget, including independent final checking.
#' @param timeout Positive HiGHS time limit. Only a proven optimal solution returns.
#' @param return_audit Return a separate PRIVATE optimisation certificate/cost log.
#' @return A la_tlkc_release, or release plus private audit. Excluded clinical
#'   attributes are not attached; this is not full clinical-record anonymity.
#' @references Rafiei, Wagner and van der Aalst, TLKC-Privacy Model for Process
#'   Mining, formal bounded-knowledge contract. https://www.vdaalst.com/publications/p1153.pdf
#' @export
anonymize_tlkc_optimal <- function(x,k=5L,L=2L,confidence=.8,preserve=character(),weights=NULL,
                                  knowledge=c('sequence','relative'),max_patterns=100000L,
                                  timeout=30,return_audit=FALSE) {
 if(!inherits(x,'la_event_cohort')) stop('Require an original event_cohort.')
 knowledge<-match.arg(knowledge);scalar(timeout,'timeout')
 if(!is.logical(return_audit)||length(return_audit)!=1||is.na(return_audit)) stop('return_audit must be TRUE or FALSE.')
 source<-tlkc_source(x)
 if(knowledge=='relative'&&nrow(source$events)) {
  relative<-tlkc_original_relative_times(x,source)
  source$events$time_lower<-floor(relative/x$time_width)*x$time_width
  source$events$time_upper<-source$events$time_lower+x$time_width
 }
 labels<-sort(unique(source$events$event));P<-length(labels)
 if(!is.character(preserve)||anyNA(preserve)||anyDuplicated(preserve)||any(!preserve%in%labels)) stop('Preserved activities must be distinct observed labels.')
 if(is.null(weights)) weights<-stats::setNames(rep(1,P),labels)
 if(!is.numeric(weights)||is.complex(weights)||length(weights)!=P||any(!is.finite(weights))||any(weights<=0)||
    is.null(names(weights))||anyDuplicated(names(weights))||!setequal(names(weights),labels)) stop('Provide positive named public activity weights.')
 # A violating singleton forces global removal of its activity. Eliminate
 # these activities before longer mining: all their supersets are already hit.
 first<-tlkc_scan(source,k,1L,confidence,max_patterns,knowledge)
 first_activity<-match(source$events$event[match(seq_along(first$symbols),first$tokens)],labels)
 forced<-sort(unique(unlist(lapply(first$full$patterns[first$bad],function(p) first_activity[p]),use.names=FALSE)))
 if(any(labels[forced]%in%preserve)) stop('Preserved activities conflict with the declared knowledge/privacy constraints; no release returned.')
 work<-source;work$events<-work$events[!work$events$event%in%labels[forced],,drop=FALSE]
 scan<-tlkc_scan(work,k,L,confidence,max_patterns,knowledge)
 symbol_activity<-match(work$events$event[match(seq_along(scan$symbols),scan$tokens)],labels)
 clauses<-c(lapply(forced,function(j) j),lapply(scan$full$patterns[scan$bad],function(p) sort(unique(symbol_activity[p]))))
 if(length(clauses)) {
  keys<-vapply(clauses,paste,character(1),collapse=',');clauses<-clauses[!duplicated(keys)]
 }
 costs<-as.numeric(table(factor(source$events$event,levels=labels)))*weights[labels]
 if(any(!is.finite(costs))) stop('Objective overflow; rescale public activity weights.')
 solution<-rep(0,P);objective<-0;solver<-'No violations; identity';solver_version<-NA_character_
 if(length(clauses)) {
  if(P*length(clauses)>2e7) stop('Exact activity-suppression problem exceeds finite matrix budget.')
  a<-matrix(0,length(clauses),P)
  for(i in seq_along(clauses)) a[i,clauses[[i]]]<-1
  upper<-rep(1,P);upper[match(preserve,labels)]<-0
  if(any(drop(a%*%upper)<1)) stop('Preserved activities conflict with the declared knowledge/privacy constraints; no release returned.')
  if(!requireNamespace('highs',quietly=TRUE)) stop('Install highs for the actual exact activity-suppression solver.')
  fit<-highs::highs_solve(L=as.numeric(costs),lower=rep(0,P),upper=upper,A=a,lhs=rep(1,nrow(a)),rhs=rep(Inf,nrow(a)),
    types=rep('I',P),control=list(time_limit=timeout,log_to_console=FALSE,mip_rel_gap=0,mip_abs_gap=0))
  if(!identical(as.integer(fit$status),7L)) stop(paste('No proven optimal activity-suppression solution:',fit$status_message))
  solution<-fit$primal_solution
  if(length(solution)!=P||any(!is.finite(solution))||max(abs(solution-round(solution)))>1e-6) stop('Invalid integer suppression solution.')
  solution<-round(solution)
  if(any(solution<0|solution>upper)||any(drop(a%*%solution)<1)) stop('Independent suppression feasibility check failed.')
  objective<-sum(costs*solution);solver<-'HiGHS exact weighted hitting set';solver_version<-as.character(utils::packageVersion('highs'))
 }
 removed<-labels[solution==1];e<-source$events[!source$events$event%in%removed,,drop=FALSE];s<-source$subjects
 permutation<-sample.int(nrow(s));s<-s[permutation,,drop=FALSE];old<-s$id;s$id<-paste0('r',seq_len(nrow(s)))
 e$id<-s$id[match(e$id,old)];e<-e[order(match(e$id,s$id),e$position),,drop=FALSE]
 if(nrow(e)) e$position<-as.integer(stats::ave(seq_len(nrow(e)),e$id,FUN=seq_along))
 rownames(s)<-rownames(e)<-NULL
 out<-structure(list(subjects=s,events=e,method='task_constrained_global_activity_suppression',
  privacy=list(k=k,L=L,confidence=confidence,knowledge_mode=knowledge,
   knowledge=paste(knowledge,'positive subsequences only; no membership/absence/length/external knowledge or DP')),
  parameters=list(time_width=x$time_width,preserve=preserve,objective_policy='weighted removed event instances within global whole-activity deletion',solver=solver)),class='la_tlkc_release')
 out$verification<-audit_tlkc(out,max_patterns=max_patterns)
 if(!out$verification$passed) stop('Independent final bounded-knowledge verification failed; no release returned.')
 if(!return_audit) return(out)
 list(release=out,audit=list(optimal=TRUE,objective=as.numeric(objective),removed_activities=removed,
  label_costs=stats::setNames(as.numeric(costs),labels),violating_constraints=length(clauses),
  solver=solver,solver_version=solver_version,
  scope='PRIVATE source-dependent optimisation certificate; not a privacy/clinical superiority certificate'))
}
