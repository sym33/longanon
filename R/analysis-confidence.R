#' Refine public confidence intervals using a declared irregular sampling design
#'
#' Pure postprocessing: consumes only an already published analysis release.
#' For known sequential observation probabilities, the Horvitz--Thompson design
#' errors are martingale differences conditional on the potential curve. A
#' public variance bound is R^2*(1/4 + (1/p_min-1)*sum(q_j^2)), rather than the
#' much larger squared range bound of the weighted contribution. Bernstein and
#' Hoeffding radii depend only on public design/counts; their deterministic
#' smaller radius is valid without outcome-driven selection. Privacy/noise and
#' quantization bounds are unchanged. Other estimands keep their original bounds.
#' @param x Public la_analysis_release from release_longitudinal_estimates.
#' @return Public data frame of joint confidence intervals, with the applied
#'   public variance bound. No source, fitted variance or extra privacy spend.
#'   Validity still requires the declared known sequential sampling model.
#' @export
longitudinal_confidence <- function(x) {
 audit_longitudinal_estimates(x)
 e<-x$estimates;e$uncertainty_method<-'bounded_unit_hoeffding'
 e$public_variance_bound<-NA_real_
 Q<-nrow(x$components);alpha<-(1-x$parameters$confidence)/2
 for(i in seq_len(nrow(e))) {
  t<-x$estimands[[e$task[i]]];if(t$kind!='design_mean') next
  p<-x$components[x$components$task==t$name,,drop=FALSE]
  R<-diff(t$value_bounds);V<-R^2*(.25+(1/t$probability_floor-1)*sum(t$weights^2))
  B<-R/t$probability_floor;u<-log(2*Q/alpha)
  direct<-identical(x$parameters$aggregation,'direct_contrast')
  if(direct) {
   counts<-x$parameters$public_n
   V<-sum(counts)*V*sum(1/counts)
   B<-B*max(sum(counts)/counts)
  }
  bernstein<-sqrt(2*V*u/p$public_n)+2*B*u/(3*p$public_n)
  sampling<-pmin(p$sampling_bound,bernstein)
  radius<-p$noise_bound+p$quantization_bound+sampling
  domain<-t$value_bounds
  if(direct) {point<-p$estimate;lo<-point-radius;hi<-point+radius;domain<-c(-diff(domain),diff(domain))} else
  if(is.null(t$group)) {point<-p$estimate;lo<-point-radius;hi<-point+radius} else {
   first<-p$stratum==t$contrast[1L];second<-p$stratum==t$contrast[2L]
   point<-p$estimate[first]-p$estimate[second]
   lo<-point-radius[first]-radius[second];hi<-point+radius[first]+radius[second]
   domain<-c(-diff(domain),diff(domain))
  }
  lo<-max(domain[1L],lo);hi<-min(domain[2L],hi)
  if(lo>hi) {lo<-domain[1L];hi<-domain[2L]}
  e$lower[i]<-lo;e$upper[i]<-hi
  e$uncertainty_method[i]<-'public_design_variance_bernstein_or_hoeffding'
  e$public_variance_bound[i]<-V
 }
 attr(e,'privacy')<-x$privacy
 attr(e,'scope')<-'Public postprocessing only; no new release; joint confidence retains known-design and independent-unit assumptions'
 e
}
