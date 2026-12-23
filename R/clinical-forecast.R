#' Evaluate a clinical landmark forecast under one shared task definition
#'
#' Original, candidate and test data use the identical landmark extraction rule.
#' Features use only values at or before origin; future target times, outcomes
#' and event attributes are never predictors. The response is the mean of
#' replicates at the first observed time in the declared future target window.
#' This conditions evaluation on observation in that window; it does not predict
#' the visit clock, infer an unobserved biological value or establish causality.
#' Ridge training and RMSE average protection units equally, even when a unit has
#' many episodes/landmarks. Complete unit rosters supply exclusion denominators.
#' @param original Private training clinical_history.
#' @param test Independent test clinical_history with disjoint declared unit ids.
#' @param variable A numeric continuous variable, in matching documented units.
#' @param origins Prespecified numeric landmark times, in the declared clock.
#' @param horizons Positive prespecified elapsed-time horizons.
#' @param target_window Positive allowable delay after origin plus horizon.
#' @param candidate Optional training clinical_history representing a candidate
#'   output. NULL uses identity. Its presence does not certify protection.
#' @param predictors Optional additional numeric/binary/ordinal measurement
#'   variables. Each uses its own past clock, value/mean/slope/count/age and an
#'   availability indicator. Unavailable predictor features are explicitly zero
#'   coded with availability zero; original records are never imputed.
#' @param max_age Maximum age of the last pre-origin value; Inf permits all.
#' @param ridge Positive fixed ridge penalty, not selected on test outcomes.
#' @return PRIVATE metrics, unit-level loss rows, predictions and extraction
#'   counts, including unsuccessful tasks and persistence/history-mean baselines.
#' @export
clinical_forecast <- function(original,test,variable,origins,horizons,target_window,
                              candidate=NULL,max_age=Inf,ridge=.01,predictors=NULL) {
 original<-la_assert_clinical(original);test<-la_assert_clinical(test)
 if(is.null(candidate)) candidate<-original else candidate<-la_assert_clinical(candidate)
 if(!is.character(variable)||length(variable)!=1||is.na(variable)||!nzchar(variable)) stop('Declare one continuous numeric variable.')
 predictors<-unique(c(variable,predictors))
 if(!is.character(predictors)||anyNA(predictors)||any(!nzchar(predictors))) stop('Predictor names must be nonempty strings.')
 info<-lapply(list(original,candidate,test),function(x) {
  at<-match(variable,x$dictionary$variable)
  if(is.na(at)||x$dictionary$kind[at]!='numeric') stop('Clinical forecast requires one supported continuous numeric variable.')
  pi<-match(predictors,x$dictionary$variable)
  if(anyNA(pi)||any(x$dictionary$kind[pi]=='categorical')) stop('Predictors require declared numeric/binary/ordinal variables.')
  list(unit=x$dictionary$unit[at],time=x$time_unit,clock=x$time_reference,protection=x$protection_unit,
   predictor_units=x$dictionary$unit[pi],predictor_kinds=x$dictionary$kind[pi])
 })
 if(!identical(info[[1]],info[[2]])||!identical(info[[1]],info[[3]])) stop('Clinical forecast requires matching variable units, clocks and declared protection units.')
 if(length(intersect(original$subjects$id,test$subjects$id))||length(intersect(candidate$subjects$id,test$subjects$id))) stop('Training and test protection units must be disjoint.')
 for(v in list(origins,horizons)) if(!is.numeric(v)||is.complex(v)||!length(v)||any(!is.finite(v))||anyDuplicated(v)) stop('Declare finite distinct landmarks/horizons.')
 if(any(horizons<=0)) stop('Horizons must be positive.')
 scalar(target_window,'target_window');scalar(ridge,'ridge')
 if(!is.numeric(max_age)||length(max_age)!=1||is.na(max_age)||max_age<=0) stop('max_age must be positive or Inf.')
 train<-la_clinical_landmarks(original,variable,origins,horizons,target_window,max_age,predictors)
 cand<-la_clinical_landmarks(candidate,variable,origins,horizons,target_window,max_age,predictors)
 hold<-la_clinical_landmarks(test,variable,origins,horizons,target_window,max_age,predictors)
 features<-c('origin',unlist(lapply(seq_along(predictors),function(j) paste0('p',j,'_',c('last','mean','slope','age','n','available')))))
 fit<-function(d) {
  if(nrow(d)<4||length(unique(d$id))<4) return(NULL)
  z<-as.matrix(d[features]);w<-1/as.numeric(table(d$id)[d$id]);w<-w/sum(w)
  center<-colSums(z*w);centered<-sweep(z,2,center,'-')
  scale<-sqrt(colSums(centered^2*w));scale[scale<1e-10]<-1
  xx<-cbind(1,sweep(centered,2,scale,'/'));penalty<-diag(c(0,rep(ridge,length(features))))
  beta<-solve(crossprod(xx,xx*w)+penalty,crossprod(xx,d$y*w))
  list(beta=beta,center=center,scale=scale,gap_range=range(d$target_time-d$last_time))
 }
 predict<-function(model,d) {
  if(is.null(model)||!nrow(d)) return(rep(NA_real_,nrow(d)))
  xx<-cbind(1,sweep(sweep(as.matrix(d[features]),2,model$center,'-'),2,model$scale,'/'))
  drop(xx%*%model$beta)
 }
 unit_loss<-function(y,p,id) {
  if(!length(y)||any(!is.finite(p))) return(NA_real_)
  sqrt(mean(vapply(split((y-p)^2,id),mean,numeric(1))))
 }
 metrics<-predictions<-losses<-list()
 for(h in horizons) {
  a<-train[train$horizon==h,,drop=FALSE];b<-cand[cand$horizon==h,,drop=FALSE];q<-hold[hold$horizon==h,,drop=FALSE]
  fa<-fit(a);fb<-fit(b);pa<-predict(fa,q);pb<-predict(fb,q)
  status<-if(!nrow(q)) 'no_eligible_test_targets' else if(is.null(fa)) 'insufficient_original_training_units' else if(is.null(fb)) 'insufficient_candidate_training_units' else 'evaluated'
  outside<-function(model) if(is.null(model)||!nrow(q)) NA_real_ else mean((q$target_time-q$last_time)<model$gap_range[1]-1e-10|(q$target_time-q$last_time)>model$gap_range[2]+1e-10)
  metrics[[length(metrics)+1L]]<-data.frame(variable=variable,horizon=h,status=status,
   total_test_units=nrow(test$subjects),eligible_test_units=length(unique(q$id)),excluded_test_units=nrow(test$subjects)-length(unique(q$id)),
   test_targets=nrow(q),original_training_units=length(unique(a$id)),candidate_training_units=length(unique(b$id)),
   original_training_targets=nrow(a),candidate_training_targets=nrow(b),
   original_rmse=unit_loss(q$y,pa,q$id),candidate_rmse=unit_loss(q$y,pb,q$id),
   persistence_rmse=unit_loss(q$y,q$last,q$id),history_mean_rmse=unit_loss(q$y,q$history_mean,q$id),
   original_gap_extrapolation_fraction=outside(fa),candidate_gap_extrapolation_fraction=outside(fb))
  if(nrow(q)) {
   predictions[[length(predictions)+1L]]<-data.frame(id=q$id,episode_id=q$episode_id,origin=q$origin,horizon=h,
    target_time=q$target_time,last_time=q$last_time,truth=q$y,original=pa,candidate=pb,persistence=q$last,history_mean=q$history_mean)
   for(id in unique(q$id)) {
    at<-q$id==id
    losses[[length(losses)+1L]]<-data.frame(id=id,horizon=h,targets=sum(at),
     original_mse=mean((q$y[at]-pa[at])^2),candidate_mse=mean((q$y[at]-pb[at])^2),
     persistence_mse=mean((q$y[at]-q$last[at])^2),history_mean_mse=mean((q$y[at]-q$history_mean[at])^2))
   }
  }
 }
 list(metrics=do.call(rbind,metrics),predictions=if(length(predictions)) do.call(rbind,predictions) else data.frame(),
  unit_losses=if(length(losses)) do.call(rbind,losses) else data.frame(),
  task=list(variable=variable,unit=info[[1]]$unit,time_unit=original$time_unit,origins=origins,horizons=horizons,
   target_window=target_window,max_age=max_age,ridge=ridge,predictors=predictors,features=features,replicates='mean at identical time',future_predictors=FALSE),
  scope='PRIVATE shared-landmark observed-target utility; no future-clock, latent, causal, anonymity or superiority claim')
}
la_clinical_landmarks <- function(x,variable,origins,horizons,target_window,max_age,predictors) {
 m<-x$measurements;m<-m[m$variable%in%predictors&m$status=='observed',,drop=FALSE]
 parts<-split(m,m$episode_id);out<-list()
 for(ep in names(parts)) {
  all<-parts[[ep]]
  series<-lapply(predictors,function(v) {
   d<-all[all$variable==v,,drop=FALSE]
   if(!nrow(d)) return(data.frame(time=numeric(),value=numeric()))
   d<-stats::aggregate(value~time,d,mean);d[order(d$time),]
  })
  p<-series[[1L]];ei<-match(ep,x$episodes$episode_id);id<-x$episodes$id[ei]
  for(origin in origins) {
   if(origin<x$episodes$start[ei]||origin>x$episodes$end[ei]) next
   past<-p[p$time<=origin,,drop=FALSE]
   if(!nrow(past)) next
   last<-utils::tail(past,1);age<-origin-last$time
   if(age>max_age) next
   feature<-unlist(lapply(seq_along(series),function(j) {
    a<-series[[j]];a<-a[a$time<=origin,,drop=FALSE]
    if(!nrow(a)) values<-rep(0,6) else {
     tt<-a$time-mean(a$time);den<-sum(tt^2);tail<-utils::tail(a,1)
     values<-c(tail$value,mean(a$value),if(den>0) sum(tt*(a$value-mean(a$value)))/den else 0,
               origin-tail$time,nrow(a),1)
    }
    stats::setNames(values,paste0('p',j,'_',c('last','mean','slope','age','n','available')))
   }))
   for(h in horizons) {
    at<-which(p$time>=origin+h&p$time<=origin+h+target_window)
    if(!length(at)) next
    j<-at[1]
    row<-data.frame(id=id,episode_id=ep,origin=origin,horizon=h,
     target_time=p$time[j],last_time=last$time,y=p$value[j],last=last$value,history_mean=mean(past$value))
    for(name in names(feature)) row[[name]]<-unname(feature[name])
    out[[length(out)+1L]]<-row
   }
  }
 }
 if(length(out)) return(do.call(rbind,out))
 empty<-data.frame(id=character(),episode_id=character(),origin=numeric(),horizon=numeric(),
  target_time=numeric(),last_time=numeric(),y=numeric(),last=numeric(),history_mean=numeric())
 for(j in seq_along(predictors)) for(v in c('last','mean','slope','age','n','available')) empty[[paste0('p',j,'_',v)]]<-numeric()
 empty
}
