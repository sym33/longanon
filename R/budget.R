#' Account conservatively for repeated declared DP releases
#'
#' Applies basic sequential composition: epsilon and delta add across listed
#' Gaussian curve/panel means, categorical state RR and bounded longitudinal
#' analysis releases. RR's whole-record
#' local DP implies the corresponding central replace-one bound. All mechanisms
#' must protect whole-patient values in fixed public cohorts with their documented
#' public settings. No disjoint-cohort/parallel-composition savings are assumed.
#'
#' This is a DECLARATION ACCOUNT, not a verifier of privacy or an enforced budget
#' service. It trusts supplied mechanism metadata and cannot detect omitted calls,
#' data-dependent tuning, private audits, membership leakage, forged objects or
#' reused noise. Each mechanism must remain DP conditional on preceding outputs,
#' for example by using fresh independent noise and valid public parameters.
#' Duplicate/postprocessed objects are conservatively counted again. Mixing a
#' k-signature release into this account is rejected; k cannot be converted to
#' epsilon. If the delta sum reaches one, no nontrivial DP bound is reported.
#' @param releases Nonempty list of la_release or la_panel_release objects from
#'   dp_mean_curve, dp_irregular_mean, dp_mean_panel, rr_event_states or
#'   release_longitudinal_estimates. Analysis objects use their documented
#'   fixed public count/stratum replacement relation; composition requires
#'   all supplied mechanisms to hold for the same intended neighbour relation.
#' @param epsilon_limit Optional positive finite policy limit.
#' @param delta_limit Optional finite policy limit in [0,1).
#' @return A metadata-only list containing a per-call table, summed epsilon/delta,
#'   nontrivial_bound flag, optional within_limits verdict and explicit scope.
#'   No original/released values or identifiers are retained in this account.
#' @references Dwork and Roth (2014), The Algorithmic Foundations of Differential
#'   Privacy, Theorem 3.16 and Appendix B. doi:10.1561/0400000042.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
#' a <- dp_mean_curve(x,.2,1e-6,40,2,6,1:3)
#' b <- dp_mean_curve(x,.3,1e-6,40,2,6,1:3)
#' dp_budget(list(a,b),epsilon_limit=.5,delta_limit=1e-5)
dp_budget <- function(releases,epsilon_limit=NULL,delta_limit=NULL) {
  if(!is.list(releases)||!length(releases)) stop("Provide a nonempty list of DP releases.")
  if(!is.null(epsilon_limit)) scalar(epsilon_limit,"epsilon_limit")
  if(!is.null(delta_limit)) {
    scalar(delta_limit,"delta_limit",0,strict=FALSE)
    if(delta_limit>=1) stop("delta_limit must be < 1.")
  }
  rows <- lapply(seq_along(releases),function(i) {
    x <- releases[[i]]
    if(inherits(x,'la_analysis_release')) {
      audit_longitudinal_estimates(x)
      return(data.frame(call=i,method='opendp_longitudinal_estimates',epsilon=x$privacy$epsilon,delta=0,
        public_n=sum(x$parameters$public_n),unit='whole_unit_replace_one_at_fixed_public_counts_within_strata'))
    }
    r <- if(inherits(x,"la_panel_release")) validate_panel_release(x) else validate_release(x)
    if(!r$method %in% c("dp_projected_mean","dp_joint_panel_mean","dp_functional_mean","opendp_functional_mean","rr_event_states"))
      stop("Only declared Gaussian means or state RR can enter this DP account; k-signature releases are incompatible.")
    epsilon <- r$privacy$epsilon; delta <- r$privacy$delta
    scalar(epsilon,"declared epsilon"); scalar(delta,"declared delta",0,strict=FALSE)
    scalar(r$parameters$public_n,"declared public_n",1,TRUE,FALSE)
    if(r$method %in% c("rr_event_states","opendp_functional_mean")) {
      if(delta!=0) stop("Pure-DP releases require declared delta zero.")
    } else if(epsilon>=1 || delta<=0 || delta>=1) {
      stop("Gaussian releases require 0 < epsilon < 1 and 0 < delta < 1.")
    }
    data.frame(call=i,method=r$method,epsilon=as.numeric(epsilon),delta=as.numeric(delta),
      public_n=r$parameters$public_n,unit="whole_patient_replace_one_values")
  })
  table <- do.call(rbind,rows)
  epsilon <- sum(table$epsilon); delta <- sum(table$delta)
  if(!is.finite(epsilon)||!is.finite(delta)) stop("Composition overflow.")
  nontrivial <- delta<1
  within <- if(is.null(epsilon_limit)&&is.null(delta_limit)) NA else
    nontrivial && (is.null(epsilon_limit)||epsilon<=epsilon_limit) &&
    (is.null(delta_limit)||delta<=delta_limit)
  list(calls=table,epsilon=epsilon,delta=delta,nontrivial_bound=nontrivial,
    limits=list(epsilon=epsilon_limit,delta=delta_limit),within_limits=within,
    scope="Declared basic sequential DP composition only; trusts metadata and conditional mechanism validity; no automatic enforcement or certificate.")
}
