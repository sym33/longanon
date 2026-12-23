#' Audit the public accounting and interval components of an analysis release
#' @param x Public la_analysis_release.
#' @return Public metadata check. Recomputes component bounds/radii/accounting;
#'   it cannot certify private input assumptions, provenance or service security.
#' @export
audit_longitudinal_estimates <- function(x) {
 if(!inherits(x,'la_analysis_release')||!setequal(names(x),c('estimates','components','estimands','privacy','parameters'))) stop('Malformed or extended analysis payload.')
 specs<-la_estimands(x$estimands);p<-x$components;e<-x$estimates
 expected<-c('task','stratum','component','public_n','estimate','noise_bound','quantization_bound','sampling_bound','radius','checked_epsilon','integer_diameter','noise_scale')
 if(!is.data.frame(p)||!identical(names(p),expected)||!is.data.frame(e)||!identical(names(e),c('task','estimate','lower','upper','confidence','interval_type','status','target','scope'))) stop('Unexpected public component/result fields.')
 if(!setequal(names(x$privacy),c('epsilon','delta','checked_epsilon','unit','composition','assurance'))||
  !setequal(setdiff(names(x$parameters),'aggregation'),c('public_n','resolution','confidence','time_unit','independence','output'))) stop('Unexpected analysis metadata fields.')
 direct<-identical(x$parameters$aggregation,'direct_contrast')
 if(!is.null(x$parameters$aggregation)&&!direct) stop('Unknown aggregation rule.')
 scalar(x$privacy$epsilon,'epsilon');scalar(x$parameters$confidence,'confidence');scalar(x$parameters$resolution,'resolution')
 if(x$privacy$delta!=0||x$parameters$confidence>=1||!identical(x$privacy$unit,'whole_unit_replace_one_at_fixed_public_counts_within_strata')) stop('Wrong analysis contract.')
 if(!setequal(e$task,names(specs))||anyDuplicated(e$task)||any(!is.finite(e$lower+e$upper))||any(e$lower>e$upper)) stop('Invalid public intervals.')
 Q<-nrow(p);alpha<-(1-x$parameters$confidence)/2;h<-x$parameters$resolution
 if(!Q||any(!is.finite(as.matrix(p[setdiff(names(p),c('task','stratum','component'))])))) stop('Nonfinite public components.')
 if(any(p$checked_epsilon<0)||sum(p$checked_epsilon)>x$privacy$epsilon||
  abs(sum(p$checked_epsilon)-x$privacy$checked_epsilon)>1e-10) stop('Invalid declared component composition.')
 for(i in seq_len(Q)) {
  t<-specs[[p$task[i]]];if(is.null(t)) stop('Unknown component task.')
  bounds<-switch(t$kind,completion=c(0,1),change=c(-diff(t$value_bounds),diff(t$value_bounds)),
   design_mean=c(t$value_bounds[1L],t$value_bounds[1L]+diff(t$value_bounds)/t$probability_floor))
  if(direct) {
   if(is.null(t$group)||p$stratum[i]!='contrast') stop('Direct aggregation needs a public contrast.')
   bounds<-c(-1,1)*max(sum(x$parameters$public_n)/x$parameters$public_n)*diff(bounds)/2
  }
  n<-p$public_n[i];scalar(n,'public_n',2,TRUE,FALSE)
  expected_n<-if(direct) sum(x$parameters$public_n) else if(is.null(t$group)) x$parameters$public_n else unname(x$parameters$public_n[p$stratum[i]])
  if(length(expected_n)!=1L||is.na(expected_n)||n!=expected_n) stop('Component/public roster count mismatch.')
  M<-ceiling(diff(bounds)/h)
  if(p$integer_diameter[i]!=M||p$noise_scale[i]<=0||M/p$noise_scale[i]>p$checked_epsilon[i]+1e-10) stop('Component sensitivity/scale mismatch.')
  noise<-(ceiling(p$noise_scale[i]*log(2*Q/alpha))+1)*h/n
  quant<-h/2+64*.Machine$double.eps*max(1,abs(bounds),M*h)
  sample<-diff(bounds)*sqrt(log(2*Q/alpha)/(2*n))
  actual<-unlist(p[i,c('noise_bound','quantization_bound','sampling_bound','radius')],use.names=FALSE)
  if(max(abs(actual-c(noise,quant,sample,noise+quant+sample)))>1e-10) stop('Public uncertainty component changed.')
 }
 list(passed=TRUE,components=Q,epsilon=x$privacy$epsilon,checked_epsilon=x$privacy$checked_epsilon,
  confidence=x$parameters$confidence,
  scope='Public sensitivity, composition and uncertainty arithmetic checked; no source-domain or complete-service privacy certification')
}
