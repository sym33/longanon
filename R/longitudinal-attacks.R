# Preserve the explicit complete roster for timeline releases while using their
# exact emitted records in point-history attacks. Do not coerce generalized logs.
la_individual_audit_release <- function(x) {
  if(inherits(x,"la_timeline_release")) {
    roster<-as.character(x$subjects$id)
    if(!length(roster)||anyNA(roster)||anyDuplicated(roster)||any(!nzchar(roster))||
       !all(x$data$id %in% roster)) stop("Invalid complete timeline roster.")
    if(x$type=="regular") x$type<-"irregular"
    class(x)<-"la_release"
    x<-validate_release(x)
    attr(x,"complete_roster")<-roster
    return(x)
  }
  validate_release(x)
}

# Fixed order-preserving partial-history geometry. Deleting a query observation
# costs one; skipping target observations is free. No visit is reused. Costs are
# bounded so an empty/suppressed target has maximal rather than missing distance.
la_attack_parts <- function(x) split(x$data,x$data$id)
la_attack_setup <- function(auxiliary,time) {
  auxiliary <- assert_data(auxiliary); time <- match.arg(time,c("absolute","relative"))
  s <- function(v) { z<-stats::sd(v); if(is.finite(z)&&z>0) z else 1 }
  list(type=auxiliary$type,time=time,value_scale=if(auxiliary$type=="events") 1 else s(auxiliary$data$value),
    time_scale=s(if(time=="relative") unlist(lapply(la_attack_parts(auxiliary),function(p) p$time-p$time[1]),use.names=FALSE) else auxiliary$data$time))
}
la_attack_prepare <- function(d,setup) {
  if(setup$time=="relative" && nrow(d)) d$time<-d$time-d$time[1]
  d
}
la_history_distance <- function(query,target,setup) {
  query<-la_attack_prepare(query,setup);target<-la_attack_prepare(target,setup)
  nq<-nrow(query);nt<-nrow(target)
  if(!nq) stop("Attacker knowledge cannot be empty.")
  previous<-rep(0,nt+1L)
  for(i in seq_len(nq)) {
    if(!nt) { previous<-i; next }
    value<-if(setup$type=="events") as.numeric(query$value[i]!=target$value) else
      pmin(1,abs(query$value[i]-target$value)/setup$value_scale)
    timing<-pmin(1,abs(query$time[i]-target$time)/setup$time_scale)
    cost<-(value+timing)/2
    # Free target skips are a prefix minimum; vectorise the target axis while
    # preserving precisely the independently tested edit-path recurrence.
    candidate<-pmin(previous[-1L]+1,utils::head(previous,-1L)+cost)
    current<-c(i,cummin(pmin(i,candidate)))
    previous<-current
  }
  previous[nt+1L]/nq
}
la_temporal_scores <- function(x,targets,setup,knowledge) {
  parts<-la_attack_parts(x)
  vapply(parts,function(p) {
    q<-utils::head(p,knowledge)
    if(!length(targets)) return(-1)
    -min(vapply(targets,function(t) la_history_distance(q,t,setup),numeric(1)))
  },numeric(1))
}
la_attack_auc <- function(a,b) {
  n<-length(a);m<-length(b)
  (sum(rank(c(a,b),ties.method="average")[seq_len(n)])-n*(n+1)/2)/(n*m)
}
la_attack_independence <- function(objects) {
  ids<-lapply(objects,function(x) unique(x$data$id))
  for(i in seq_along(ids)) for(j in seq_len(i-1L))
    if(length(intersect(ids[[i]],ids[[j]]))) stop("Use distinct person identifiers across member/test/auxiliary roles; independence still requires study design.")
  invisible(TRUE)
}

#' Audit calibrated membership from a known temporal prefix
#'
#' Uses one fixed order-preserving level/time distance. Absolute or origin-relative
#' time is chosen in advance. Scales and threshold use independent auxiliary
#' nonmembers; evaluation nonmembers are never used for threshold selection.
#' Ties use expected randomized boundary acceptance, not optimistic deterministic
#' tie breaking. IDs must distinguish roles; this does not prove independence.
#' This attack is not exhaustive; low detection is not evidence of anonymity.
#' @param members Original member la_data.
#' @param nonmembers Independent population-matched evaluation la_data.
#' @param auxiliary Independent calibration nonmember la_data.
#' @param released Individual numeric/event la_release or timeline release; no aggregates/intervals.
#' @param knowledge Positive number of prefix observations, shorter histories use all.
#' @param time Absolute or relative-to-first-observation time.
#' @param fpr Nominal false positive rate strictly between zero and one.
#' @param direction Fixed 1 (near) or -1 (far), chosen before validation.
#' @return PRIVATE scores, AUC, member TPR, held-out FPR and tie calibration.
#' @export
audit_longitudinal_membership <- function(members,nonmembers,auxiliary,released,
    knowledge=4L,time=c("absolute","relative"),fpr=.05,direction=1) {
  members<-assert_data(members);nonmembers<-assert_data(nonmembers);auxiliary<-assert_data(auxiliary)
  r<-la_individual_audit_release(released);scalar(knowledge,"knowledge",1,TRUE,FALSE)
  scalar(fpr,"fpr");if(fpr>=1) stop("fpr must be below one.")
  if(!is.numeric(direction)||length(direction)!=1||is.na(direction)||!direction %in% c(-1,1)) stop("Declare fixed direction 1 or -1.")
  event<-function(x) x$type=="events"
  if(length(unique(vapply(list(members,nonmembers,auxiliary,r),event,logical(1))))!=1||is_aggregate_release(r))
    stop("Require compatible individual numeric or event histories.")
  la_attack_independence(list(members,nonmembers,auxiliary))
  setup<-la_attack_setup(auxiliary,match.arg(time));targets<-la_attack_parts(r)
  score<-lapply(list(members,nonmembers,auxiliary),function(x)
    direction*la_temporal_scores(x,targets,setup,knowledge))
  cal<-score[[3]];threshold<-sort(cal,decreasing=TRUE)[ceiling(length(cal)*fpr)]
  tie_probability<-(length(cal)*fpr-sum(cal>threshold))/sum(cal==threshold)
  rate<-function(v) mean(as.numeric(v>threshold)+tie_probability*as.numeric(v==threshold))
  list(auc=la_attack_auc(score[[1]],score[[2]]),tpr=rate(score[[1]]),fpr=rate(score[[2]]),
    calibration_fpr=rate(cal),nominal_fpr=fpr,threshold=threshold,tie_probability=tie_probability,
    scores=data.frame(role=rep(c("member","test_nonmember","auxiliary"),lengths(score)),
      id=unlist(lapply(score,names),use.names=FALSE),score=unlist(score,use.names=FALSE)),
    geometry=setup,knowledge=knowledge,direction=direction,
    scope="PRIVATE fixed temporal-prefix membership experiment; no identity claim or privacy certification; independence assumed, not established by IDs.")
}

#' Audit next-observation attribute inference from temporal prefixes
#'
#' Predicts the value at visit knowledge+1 using nearest known prefixes. The
#' baseline uses only independent auxiliary histories; the release-assisted
#' predictor uses the union of auxiliary and emitted histories. Ties choose the
#' first auxiliary record before release records; no target value selects ties.
#' Inference concerns visit order, not a common elapsed-time prediction horizon.
#' Suppressed/generalized events are not silently turned into exact labels.
#' @param queries Original held-out evaluation people or members under study.
#' @param auxiliary Independent population-matched baseline la_data.
#' @param released Compatible individual numeric/event or timeline release.
#' @param knowledge Number of known prefix observations, positive integer.
#' @param time Absolute or relative time geometry, fixed before evaluation.
#' @return PRIVATE predictions, eligibility counts, baseline and assisted loss.
#' @export
audit_longitudinal_attribute <- function(queries,auxiliary,released,knowledge=2L,
    time=c("absolute","relative")) {
  queries<-assert_data(queries);auxiliary<-assert_data(auxiliary);r<-la_individual_audit_release(released)
  scalar(knowledge,"knowledge",1,TRUE,FALSE)
  if(is_aggregate_release(r)||length(unique(vapply(list(queries,auxiliary,r),function(x) x$type=="events",logical(1))))!=1)
    stop("Require compatible individual numeric/event histories.")
  la_attack_independence(list(queries,auxiliary))
  setup<-la_attack_setup(auxiliary,match.arg(time));parts<-la_attack_parts(queries)
  enough<-function(p) nrow(p)>knowledge
  base<-Filter(enough,la_attack_parts(auxiliary));extra<-Filter(enough,la_attack_parts(r))
  eligible<-Filter(enough,parts)
  if(!length(base)||!length(eligible)) stop("No eligible query/baseline histories; target visit is knowledge+1.")
  predict_one<-function(q,pool) {
    scores<-vapply(pool,function(p) la_history_distance(utils::head(q,knowledge),utils::head(p,knowledge),setup),numeric(1))
    pool[[which.min(scores)]]$value[knowledge+1L]
  }
  truth<-vapply(eligible,function(q) q$value[knowledge+1L],if(setup$type=="events") character(1) else numeric(1))
  pred<-lapply(list(base,c(base,extra)),function(pool) vapply(eligible,predict_one,
    if(setup$type=="events") character(1) else numeric(1),pool=pool))
  loss<-function(p) if(setup$type=="events") mean(p!=truth) else sqrt(mean((p-truth)^2))
  baseline<-loss(pred[[1]]);assisted<-loss(pred[[2]])
  list(metric=if(setup$type=="events") "misclassification_rate" else "rmse",
    baseline_loss=baseline,assisted_loss=assisted,improvement=baseline-assisted,
    eligible_queries=length(eligible),total_queries=length(parts),excluded_queries=length(parts)-length(eligible),
    eligible_release_histories=length(extra),
    predictions=data.frame(id=names(eligible),truth=truth,baseline=pred[[1]],assisted=pred[[2]]),
    scope="PRIVATE next-observed-visit inference; auxiliary-only versus auxiliary-plus-release; no general conditional disclosure guarantee.")
}
