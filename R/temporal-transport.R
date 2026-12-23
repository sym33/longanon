#' Evaluate release-trained forecasts on independent original people
#'
#' Fits a ridge-stabilised linear transition predictor on observed training pairs
#' near each declared elapsed-time horizon. Tests use the last observation before
#' origin and first observed target at/after origin+horizon, without extrapolating
#' hidden outcomes. Three or more synthetic draws can be supplied as a list;
#' predictions are averaged, never treated as independent extra test people.
#' @param original Original numeric training la_data.
#' @param released Numeric individual release, or list of such releases.
#' @param test Independent original numeric la_data with distinct person IDs.
#' @param horizons Positive elapsed-time horizons.
#' @param origin Public forecast origin.
#' @param tolerance Positive training-pair time tolerance.
#' @param max_pairs Finite training pair allocation limit.
#' @param gap_support Error (default), explicitly exclude test targets outside
#'   any original/candidate training-gap range, or allow with diagnostics. The
#'   original pair-window learner is retained; clinical_forecast instead uses
#'   identical landmark extraction for training and testing.
#' @return PRIVATE baseline/released RMSE, paired predictions and eligibility counts.
#' @export
forecast_transport <- function(original,released,test,horizons=c(.5,1.5),origin=2.5,tolerance=.15,max_pairs=1e6,gap_support=c('error','exclude','allow')) {
  gap_support<-match.arg(gap_support)
  original<-assert_data(original,c('regular','irregular'));test<-assert_data(test,c('regular','irregular'))
  la_attack_independence(list(original,test));scalar(origin,'origin',0,strict=FALSE)
  scalar(tolerance,'tolerance');scalar(max_pairs,'max_pairs',1,TRUE,FALSE)
  if(!is.numeric(horizons)||!length(horizons)||any(!is.finite(horizons))||any(horizons<=0)||anyDuplicated(horizons)) stop('Declare distinct positive elapsed-time horizons.')
  if(inherits(released,c('la_release','la_timeline_release'))) released<-list(released)
  if(!is.list(released)||!length(released)) stop('Individual numeric releases required.')
  released<-lapply(released,function(r) {
    r<-la_individual_audit_release(r)
    if(r$type=='events'||is_aggregate_release(r)) stop('Numeric individual releases required.')
    if(length(intersect(r$data$id,test$data$id))) stop('Test people must have distinct identifiers from released records.')
    r
  })
  parts<-split(test$data,test$data$id)
  design<-function(d) cbind(1,d$last,d$dt,d$time)
  fit<-function(data,h) {
    people<-split(data,data$id)
    count<-sum(vapply(people,function(p) nrow(p)*(nrow(p)-1)/2,numeric(1)))
    if(count>max_pairs) stop('Pair allocation guard exceeded.')
    z<-do.call(rbind,lapply(people,function(p) {
      if(nrow(p)<2) return(NULL)
      ij<-utils::combn(nrow(p),2);dt<-p$time[ij[2,]]-p$time[ij[1,]]
      keep<-abs(dt-h)<=tolerance;ij<-ij[,keep,drop=FALSE];dt<-dt[keep]
      if(!length(dt)) return(NULL)
      data.frame(y=p$value[ij[2,]],last=p$value[ij[1,]],dt=dt,time=p$time[ij[1,]])
    }))
    if(is.null(z)||nrow(z)<5) stop('Insufficient observed training pairs near the requested horizon.')
    x<-design(z);list(beta=solve(crossprod(x)+diag(1e-6,ncol(x)),crossprod(x,z$y)),gap=range(z$dt))
  }
  metrics<-predictions<-supports<-list()
  for(h in horizons) {
    q<-do.call(rbind,lapply(parts,function(p) {
      a<-which(p$time<=origin);b<-which(p$time>=origin+h)
      if(!length(a)||!length(b)) return(NULL)
      a<-utils::tail(a,1);b<-b[1]
      data.frame(id=p$id[1],y=p$value[b],last=p$value[a],time=p$time[a],dt=p$time[b]-p$time[a],target_time=p$time[b])
    }))
    if(is.null(q)||!nrow(q)) stop('No independently observed test targets; no hidden-outcome imputation.')
    fits<-c(list(original=fit(original$data,h)),lapply(released,function(r) fit(r$data,h)))
    outside<-vapply(fits,function(f) q$dt<f$gap[1]-1e-10|q$dt>f$gap[2]+1e-10,logical(nrow(q)))
    outside<-matrix(outside,nrow=nrow(q));bad<-apply(outside,1,any)
    supports[[length(supports)+1L]]<-data.frame(horizon=h,model=c('original',paste0('candidate_',seq_along(released))),
      training_gap_min=vapply(fits,function(f) f$gap[1],numeric(1)),training_gap_max=vapply(fits,function(f) f$gap[2],numeric(1)),
      test_targets_before_screen=nrow(q),outside_count=colSums(outside),outside_fraction=colMeans(outside),policy=gap_support)
    excluded_support<-if(gap_support=='exclude') sum(bad) else 0L
    if(any(bad)&&gap_support=='error') stop(paste(sum(bad),'test targets outside original/candidate training-gap support; choose an explicit policy or clinical_forecast.'))
    if(gap_support=='exclude') q<-q[!bad,,drop=FALSE]
    if(!nrow(q)) stop('No common within-support test targets; all exclusions recorded by the declared gap-support rule.')
    base<-drop(design(q)%*%fits[[1]]$beta)
    draws<-lapply(fits[-1],function(f) drop(design(q)%*%f$beta))
    pred<-Reduce('+',draws)/length(draws)
    metrics[[length(metrics)+1L]]<-data.frame(horizon=h,total_test_people=length(parts),eligible_people=nrow(q),
      excluded_people=length(parts)-nrow(q),excluded_gap_support=excluded_support,mean_target_delay=mean(q$target_time-origin-h),
      original_rmse=sqrt(mean((base-q$y)^2)),released_rmse=sqrt(mean((pred-q$y)^2)),draws=length(draws))
    predictions[[length(predictions)+1L]]<-data.frame(id=q$id,horizon=h,truth=q$y,original=base,released=pred,target_time=q$target_time)
  }
  list(metrics=do.call(rbind,metrics),predictions=do.call(rbind,predictions),gap_support=do.call(rbind,supports),
    scope='PRIVATE simple transition-model transport; no universal forecast optimality or inference guarantee; eligible observed targets only.')
}

#' Construct temporal-prefix attack features for frozen development classifiers
#' @param queries Numeric/event query la_data.
#' @param auxiliary Independent population-reference la_data for scales.
#' @param released Individual point-history release.
#' @param knowledge Maximum known observations per person.
#' @param spread Prefix or spread over observed history.
#' @param value_quantum,time_quantum Nonnegative known-measurement rounding units.
#' @return Private numeric features with person IDs only as row names. No labels
#'   enter feature construction. Use fit_temporal_attack on separate development people.
#' @export
temporal_attack_features <- function(queries,auxiliary,released,knowledge=4L,spread=c('prefix','spread'),value_quantum=0,time_quantum=0) {
  queries<-assert_data(queries);auxiliary<-assert_data(auxiliary);r<-la_individual_audit_release(released)
  scalar(knowledge,'knowledge',1,TRUE,FALSE);scalar(value_quantum,'value_quantum',0,strict=FALSE);scalar(time_quantum,'time_quantum',0,strict=FALSE)
  spread<-match.arg(spread)
  if(is_aggregate_release(r)||length(unique(vapply(list(queries,auxiliary,r),function(x) x$type=='events',logical(1))))!=1) stop('Require compatible point-record individual histories.')
  setup<-la_attack_setup(auxiliary,'absolute');targets<-la_attack_parts(r)
  if(!length(targets)) stop('No emitted histories to score; empty output is not a privacy success.')
  out<-t(vapply(la_attack_parts(queries),function(p) {
    q<-la_known_history(p,knowledge,spread,value_quantum,time_quantum)
    d<-vapply(targets,function(t) la_history_distance(q,t,setup),numeric(1))
    v<-sort(d)
    c(nearest=min(v),mean5=mean(utils::head(v,5)),exact_fraction=mean(v==0),mean_distance=mean(v))
  },numeric(4)))
  as.data.frame(out)
}
