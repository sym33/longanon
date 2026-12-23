la_native_query <- function(x,id,knowledge,spread,type) {
 if(type=='measurements') {
  ep<-x$episodes;ord<-integer(nrow(ep))
  for(unit in unique(ep$id)) {at<-which(ep$id==unit);ord[at[order(ep$start[at],ep$episode_id[at])]]<-seq_along(at)}
  m<-x$measurements;owner<-ep$id[match(m$episode_id,ep$episode_id)]
  d<-m[owner==id&m$status=='observed',,drop=FALSE]
  if(!nrow(d)) return(NULL)
  d$episode<-ord[match(d$episode_id,ep$episode_id)];d<-d[order(d$episode,d$time,d$variable,d$observation_id),,drop=FALSE]
 } else {
  ep<-x$episodes;e<-x$events;owner<-ep$id[match(e$episode_id,ep$episode_id)]
  d<-e[owner==id,,drop=FALSE]
  if(!nrow(d)) return(NULL)
  d<-d[order(d$time,d$source_order),,drop=FALSE];d$time<-d$time-min(d$time)
 }
 n<-min(knowledge,nrow(d));at<-if(spread=='prefix') seq_len(n) else unique(as.integer(round(seq(1,nrow(d),length.out=n))))
 d[at,,drop=FALSE]
}
la_native_query_score <- function(query,r,stratum=NULL) {
 if(is.null(query)) return(NA_real_)
 if(inherits(r,'la_measurement_release')) {
  blocks<-unique(r$subjects$block[if(is.null(stratum)) rep(TRUE,nrow(r$subjects)) else r$subjects$stratum==stratum])
  if(!length(blocks)) return(0)
  c<-r$cells[r$cells$block%in%blocks&r$cells$status=='observed',,drop=FALSE]
  matched<-unlist(lapply(seq_len(nrow(query)),function(i) unique(c$block[c$episode==query$episode[i]&c$variable==query$variable[i]&
    c$time_lower<=query$time[i]&query$time[i]<c$time_upper&c$value_lower<=query$value[i]&query$value[i]<c$value_upper])),use.names=FALSE)
  return(if(length(matched)) max(table(matched))/nrow(query) else 0)
 }
 if(nrow(query)<=2L) {
  e<-r$events
  a<-which(e$event==query$event[1L]&e$time_lower<=query$time[1L]&query$time[1L]<e$time_upper)
  if(nrow(query)==1L) return(as.numeric(length(a)>0L))
  b<-which(e$event==query$event[2L]&e$time_lower<=query$time[2L]&query$time[2L]<e$time_upper)
  common<-intersect(e$id[a],e$id[b])
  if(length(common)&&any(vapply(common,function(id) min(e$position[a[e$id[a]==id]])<max(e$position[b[e$id[b]==id]]),logical(1)))) return(1)
  return(if(length(a)||length(b)) .5 else 0)
 }
 # Longest common ordered match, allowing unknown events and skipped query
 # observations. It does not use source maps, latent truth or sensitive labels.
 best<-0
 for(id in r$subjects$id) {
  e<-r$events[r$events$id==id,,drop=FALSE];state<-rep(0,nrow(query)+1L)
  for(j in seq_len(nrow(e))) {
   old<-state
   for(i in seq_len(nrow(query))) {
    match<-e$event[j]==query$event[i]&&e$time_lower[j]<=query$time[i]&&query$time[i]<e$time_upper[j]
    state[i+1L]<-max(old[i+1L],state[i],old[i]+as.integer(match))
   }
  }
  best<-max(best,utils::tail(state,1L)/nrow(query))
 }
 best
}

#' Probe membership using partial native histories and independent calibration
#'
#' A fixed directed attack scores the largest compatible fraction of a declared
#' positive history. It uses ONLY protected public output, observed queries and
#' explicitly public numeric strata. Source maps, true labels of query membership
#' beyond evaluation, latent paths and sensitive query values are not features.
#' Member, nonmember test and calibration unit namespaces must be disjoint.
#' The expected random tie rule is calibrated on the separate nonmember cohort.
#' Reported AUC/TPR/FPR are empirical attack diagnostics, not a formal guarantee
#' or a point-estimate approval of a population risk budget. Knowledge longer
#' than the event contract's L is explicitly outside that contract.
#' @param members Original observed member histories known to the evaluator.
#' @param nonmembers Independent observed nonmember test histories.
#' @param calibration Separate independent observed nonmember calibration histories.
#' @param released Public measurement-set or temporal event release, not audit bundle.
#' @param knowledge Positive observations known per queried unit, at most available.
#' @param spread Prefix or observations spread across the observed history.
#' @param strata Public numeric strata column shared by cohorts, NULL for unknown
#'   strata, or a list of three complete named vectors. No sensitive-query labels.
#' @param fpr Target calibration false-positive rate strictly between zero and one.
#' @return PRIVATE attack rates, exact eligibility denominators, score arrays and
#'   scope. Empty observed query histories are excluded explicitly, not scored as
#'   membership failures. No learned/adaptive attack superiority is inferred.
#' @export
audit_native_membership <- function(members,nonmembers,calibration,released,knowledge=2L,
 spread=c('prefix','spread'),strata=NULL,fpr=.05) {
 members<-la_assert_clinical(members);nonmembers<-la_assert_clinical(nonmembers);calibration<-la_assert_clinical(calibration)
 scalar(knowledge,'knowledge',1,TRUE,FALSE);spread<-match.arg(spread);scalar(fpr,'fpr');if(fpr>=1) stop('fpr must be below one.')
 cohorts<-list(members,nonmembers,calibration)
 for(i in 1:2) for(j in seq.int(i+1L,3L)) if(length(intersect(cohorts[[i]]$subjects$id,cohorts[[j]]$subjects$id))) stop('Membership, test and calibration unit IDs must be disjoint.')
 if(inherits(released,'la_measurement_release')) {
  audit_measurements(released);type<-'measurements'
  if(!identical(members$dictionary[c('variable','kind','unit')],released$dictionary)||members$time_unit!=released$time_unit) stop('Query/release measurement units or variables differ.')
 } else if(inherits(released,'la_temporal_release')) {
  audit_temporal_events(released);type<-'events'
  unit<-released$parameters$time_unit
  if(!is.null(unit)&&unit!='unspecified'&&unit!=members$time_unit) stop('Query/release event time units differ.')
 } else stop('Require public native set or temporal output, without private correspondence.')
 for(x in cohorts[-1L]) if(!identical(x$time_unit,members$time_unit)||!identical(x$time_reference,members$time_reference)||
  type=='measurements'&&!identical(x$dictionary,members$dictionary)) stop('Query cohorts use incompatible clocks or measurement domains.')
 if(!is.null(strata)&&!is.list(strata)&&!(is.character(strata)&&length(strata)==1L&&is.null(names(strata)))) stop('Probe strata need a shared column or three complete cohort vectors.')
 if(is.list(strata)&&length(strata)!=3L) stop('Provide three query-cohort strata vectors.')
 scores<-lapply(seq_along(cohorts),function(j) {
  x<-cohorts[[j]];declared<-if(is.list(strata)) strata[[j]] else strata
  s<-if(type=='measurements'&&!is.null(declared)) la_public_strata(x,declared) else NULL
  vapply(x$subjects$id,function(id) la_native_query_score(la_native_query(x,id,knowledge,spread,type),released,if(is.null(s)) NULL else unname(s[id])),numeric(1))
 })
 eligible<-vapply(scores,function(v) sum(is.finite(v)),integer(1));totals<-vapply(cohorts,function(x) nrow(x$subjects),integer(1))
 if(any(eligible==0)) return(list(status='no_eligible_query_cohort',rates=c(auc=NA_real_,tpr=NA_real_,fpr=NA_real_),eligible=eligible,total=totals))
 rates<-calibrate_temporal_attack(scores[[1L]][is.finite(scores[[1L]])],scores[[2L]][is.finite(scores[[2L]])],
  scores[[3L]][is.finite(scores[[3L]])],fpr)
 list(status='evaluated',rates=rates,eligible=eligible,total=totals,scores=scores,
  knowledge=knowledge,spread=spread,within_event_contract=type!='events'||knowledge<=released$privacy$L,
  scope='PRIVATE fixed compatibility attack; separate calibration/test; finite-cohort rates and conditional nonempty-query denominators, not DP or a population risk bound')
}
