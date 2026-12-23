#' Assess explicitly supplied longitudinal operating requirements
#'
#' This PRIVATE simulation summary accepts one value per independent cohort and
#' metric. Requirements and tolerances have no defaults. It is not a legal
#' anonymity assessment, a formal privacy bound or an automatic method selector.
#' Mean intervals are approximate cohort t intervals; binary proportions use
#' Wilson intervals. Bonferroni adjustment is within each named family.
#' @param values Data frame with cohort, metric and numeric value (NA allowed).
#' @param requirements Data frame metric, limit, direction (le/ge), kind
#'   (mean/proportion), and optional family, lower_bound, upper_bound.
#' @param confidence Monte Carlo confidence level.
#' @param max_missing Maximum allowed fraction of missing cohort values before
#'   a metric must be inconclusive. Missing values are never silently successes.
#' @return Requirement-specific estimate, bounds, denominators and met/failed/
#'   inconclusive status. Mean endpoints condition on nonmissing cohort values.
#' @export
assess_longitudinal_requirements <- function(values,requirements,confidence=.95,max_missing=0) {
  if(!is.data.frame(values)||!all(c("cohort","metric","value") %in% names(values))||
     !is.numeric(values$value)||any(!is.finite(values$value)&!is.na(values$value))||
     anyNA(values[c("cohort","metric")])||anyDuplicated(values[c("cohort","metric")])) stop("Require unique cohort/metric numeric values.")
  needed<-c("metric","limit","direction","kind")
  if(!is.data.frame(requirements)||!all(needed %in% names(requirements))||!nrow(requirements)||
     anyNA(requirements[needed])||anyDuplicated(requirements$metric)||!is.numeric(requirements$limit)||
     any(!is.finite(requirements$limit))||!all(requirements$direction %in% c("le","ge"))||
     !all(requirements$kind %in% c("mean","proportion"))) stop("Invalid explicitly supplied requirements.")
  if(length(confidence)!=1||!is.finite(confidence)||confidence<=0||confidence>=1||
     length(max_missing)!=1||!is.finite(max_missing)||max_missing<0||max_missing>1) stop("Invalid confidence or missing fraction.")
  req<-requirements;if(!"family" %in% names(req)) req$family<-req$metric
  if(anyNA(req$family)) stop("Missing adjustment family.")
  if(!"lower_bound" %in% names(req)) req$lower_bound<--Inf
  if(!"upper_bound" %in% names(req)) req$upper_bound<-Inf
  if(!is.numeric(req$lower_bound)||!is.numeric(req$upper_bound)||anyNA(req[c("lower_bound","upper_bound")])||
     any(req$lower_bound>req$upper_bound)) stop("Invalid endpoint support bounds.")
  do.call(rbind,lapply(seq_len(nrow(req)),function(i) {
    r<-req[i,];v<-values$value[values$metric==r$metric];total<-length(v);missing<-sum(is.na(v));v<-v[!is.na(v)];n<-length(v)
    if(any(v<r$lower_bound|v>r$upper_bound)||r$kind=="proportion"&&any(!v %in% c(0,1))) stop("Values outside declared endpoint support.")
    alpha<-(1-confidence)/sum(req$family==r$family);estimate<-if(n) mean(v) else NA_real_;lo<-hi<-NA_real_
    if(n>=2) {
      if(r$kind=="proportion") {
        z<-stats::qnorm(1-alpha/2);center<-(estimate+z^2/(2*n))/(1+z^2/n)
        radius<-z*sqrt(estimate*(1-estimate)/n+z^2/(4*n^2))/(1+z^2/n);lo<-center-radius;hi<-center+radius
      } else {radius<-stats::qt(1-alpha/2,n-1)*stats::sd(v)/sqrt(n);lo<-estimate-radius;hi<-estimate+radius}
      lo<-max(r$lower_bound,lo);hi<-min(r$upper_bound,hi)
    }
    status<-"inconclusive"
    if(n>=2&&total>0&&missing/total<=max_missing) {
      if(r$direction=="le") {if(hi<=r$limit) status<-"met" else if(lo>r$limit) status<-"failed"} else {
        if(lo>=r$limit) status<-"met" else if(hi<r$limit) status<-"failed"
      }
    }
    data.frame(metric=r$metric,limit=r$limit,direction=r$direction,kind=r$kind,family=r$family,
      estimate=estimate,lower=lo,upper=hi,attempted=total,evaluable=n,missing=missing,
      adjusted_alpha=alpha,status=status,
      scope="Empirical simulation requirement; no formal privacy or general sufficiency certificate")
  }))
}
