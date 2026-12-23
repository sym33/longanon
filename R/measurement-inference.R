#' Analyse published measurement task bounds without the private source
#'
#' Uses only the protected block payload. Since task endpoints are the EXACT
#' observed extrema, at least one eligible member attains each endpoint. For
#' c>=2 eligible members the block mean lies in
#' `L+(U-L)/c` to `U-(U-L)/c`, rather than just `L` to `U`. This is a sharp scalar bound when
#' counts/extrema are the only constraints. It is not a sampling confidence set.
#' Public extrema can leak membership; this function does not improve privacy.
#' @param x Public la_measurement_release.
#' @return Public task identification intervals using eligible counts and exact
#'   extrema. No original observations, source map, midpoints or sampling CI.
#' @export
measurement_task_intervals <- function(x) {
 audit_measurements(x)
 tasks<-la_task_list(x$parameters$tasks)
 do.call(rbind,lapply(tasks,function(t) {
  b<-x$task_bounds[x$task_bounds$task==t$name,,drop=FALSE]
  one<-function(d) {
   d<-d[d$eligible>0,,drop=FALSE];n<-sum(d$eligible)
   if(!n) return(c(lower=NA_real_,upper=NA_real_,eligible=0))
   singleton<-d$eligible==1
   if(any(singleton&d$lower!=d$upper)) stop('A single exact statistic must have identical extrema.')
   lower<-d$lower;upper<-d$upper;at<-!singleton
   lower[at]<-d$lower[at]+(d$upper[at]-d$lower[at])/d$eligible[at]
   upper[at]<-d$upper[at]-(d$upper[at]-d$lower[at])/d$eligible[at]
   c(lower=sum(d$eligible*lower)/n,upper=sum(d$eligible*upper)/n,eligible=n)
  }
  if(is.null(t$contrast)) a<-one(b) else {
   left<-one(b[b$stratum==t$contrast[1L],]);right<-one(b[b$stratum==t$contrast[2L],])
   a<-c(lower=unname(left['lower']-right['upper']),upper=unname(left['upper']-right['lower']),eligible=unname(left['eligible']+right['eligible']))
  }
  data.frame(task=t$name,lower=unname(a['lower']),upper=unname(a['upper']),eligible_units=unname(a['eligible']),
   interval_type='finite_cohort_identification',status=if(all(is.finite(a[1:2]))) 'ok' else 'no_eligible_units',
   scope='Source-free sharp scalar block-extrema/count bounds; no sampling or membership guarantee')
 }))
}

la_threshold_answers <- function(x, thresholds) {
  tasks <- x$parameters$tasks
  task_names <- names(thresholds)
  if (!is.list(thresholds) || !length(thresholds) || is.null(task_names) ||
      anyNA(task_names) || any(!nzchar(task_names)) || anyDuplicated(task_names))
    stop('Supply a named list of cutoffs, for example thresholds=list(change=c(0, 1)).', call.=FALSE)
  unknown <- setdiff(task_names, names(tasks))
  if (length(unknown))
    stop('Thresholds require a published task: ', paste(unknown, collapse=', '), call.=FALSE)

  rows <- lapply(task_names, function(name) {
    cutoff <- thresholds[[name]]
    if (!is.numeric(cutoff) || is.complex(cutoff) || !is.null(dim(cutoff)) ||
        !length(cutoff) || any(!is.finite(cutoff)) || anyDuplicated(cutoff))
      stop('Supply distinct finite numeric cutoffs for task: ', name, call.=FALSE)
    if (!is.null(tasks[[name]]$contrast))
      stop('Thresholds require a task for individual statistics without a stratum contrast: ', name, call.=FALSE)

    b <- x$task_bounds[x$task_bounds$task == name & x$task_bounds$eligible > 0, ]
    n <- sum(b$eligible)
    if (any(b$eligible == 1 & b$lower != b$upper))
      stop('A single exact statistic must have identical extrema.', call.=FALSE)
    lower <- upper <- rep(NA_real_, length(cutoff))
    if (n > 0) {
      for (i in seq_along(cutoff)) {
        all_cross <- b$lower >= cutoff[i]
        any_cross <- b$upper >= cutoff[i]
        straddles <- sum(any_cross & !all_cross)
        lower[i] <- (sum(b$eligible[all_cross]) + straddles) / n
        upper[i] <- (sum(b$eligible[any_cross]) - straddles) / n
      }
    }
    data.frame(query=paste(name, '>=', as.character(cutoff)),
      component='fraction_at_or_above', estimate=NA_real_, lower=lower, upper=upper,
      width=upper-lower, eligible_units=n, interpretation='finite_cohort_identification',
      status=if (n > 0) 'ok' else 'no_eligible_units', task=name,
      threshold=as.numeric(cutoff))
  })
  do.call(rbind, rows)
}

#' Probe membership through the publicly released exact statistic extrema
#'
#' A PRIVATE empirical diagnostic for a stronger attacker knowing unit-level
#' task statistics. Exact endpoint matches can expose members even though each
#' block has k indistinguishable identifiers. This is different knowledge from
#' the earlier two-measurement probe. Independent calibration and nonmember test
#' cohorts remain separate. No private source map or eligibility identity is used.
#' @param members,nonmembers,calibration Disjoint private native cohorts.
#' @param released Public la_measurement_release, or its release/audit bundle.
#' @param strata Public group column shared across cohorts, or NULL.
#' @param fpr Target expected random-tie FPR on the calibration cohort.
#' @return PRIVATE membership metrics and scores, with full/eligible denominators.
#' @export
audit_statistic_membership <- function(members,nonmembers,calibration,released,strata=NULL,fpr=.05) {
 cohorts<-lapply(list(members,nonmembers,calibration),la_assert_clinical)
 ids<-lapply(cohorts,function(x) x$subjects$id)
 if(anyDuplicated(unlist(ids))) stop('Member, test and calibration unit namespaces must be disjoint.')
 r<-if(inherits(released,'la_measurement_release')) released else released$release
 audit_measurements(r);tasks<-r$parameters$tasks
 score<-function(x) {
  s<-if(is.null(strata)) rep(NA_character_,nrow(x$subjects)) else unname(la_public_strata(x,strata))
  values<-lapply(tasks,function(t) la_task_values(x,t))
  result<-rep(NA_real_,nrow(x$subjects))
  for(i in seq_len(nrow(x$subjects))) {
   eligible<-FALSE;hit<-FALSE
   for(task in names(tasks)) {
    value<-values[[task]][i];if(!is.finite(value)) next
    eligible<-TRUE;b<-r$task_bounds[r$task_bounds$task==task&r$task_bounds$eligible>0,,drop=FALSE]
    if(!is.na(s[i])) b<-b[b$stratum==s[i],,drop=FALSE]
    endpoints<-c(b$lower,b$upper)
    if(length(endpoints)) hit<-hit||any(abs(endpoints-value)<=8*.Machine$double.eps*pmax(1,abs(endpoints),abs(value)))
   }
   if(eligible) result[i]<-as.numeric(hit)
  }
  result
 }
 v<-lapply(cohorts,score);m<-v[[1L]][is.finite(v[[1L]])];n<-v[[2L]][is.finite(v[[2L]])];c<-v[[3L]][is.finite(v[[3L]])]
 if(!length(m)||!length(n)||!length(c)) stop('Endpoint probe requires eligible members and independent nonmember/calibration queries.')
 metrics<-calibrate_temporal_attack(m,n,c,fpr=fpr)
 list(auc=unname(metrics['auc']),tpr=unname(metrics['tpr']),fpr=unname(metrics['fpr']),calibration=metrics,
  eligible=c(members=length(m),nonmembers=length(n),calibration=length(c)),
  roster=c(members=length(v[[1L]]),nonmembers=length(v[[2L]]),calibration=length(v[[3L]])),
  scores=list(members=v[[1L]],nonmembers=v[[2L]],calibration=v[[3L]]),
  scope='PRIVATE exact-public-extrema membership probe using known unit task statistics; outside the earlier two-point knowledge model; not an exhaustive security assessment')
}
