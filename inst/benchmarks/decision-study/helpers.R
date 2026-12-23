.libPaths(c('tools/vendor/development-0.9.0-library','tools/vendor/library',.libPaths()))
library(longanon);source('validation/longitudinal-evaluation/helpers.R');source('validation/longitudinal-evaluation/event-helpers.R')
ds_analysis_environment<-new.env(parent=asNamespace('longanon'))
sys.source('R/temporal-utility.R',envir=ds_analysis_environment)
analyse_longitudinal_model<-ds_analysis_environment$analyse_longitudinal_model
ds_cells<-function() {
 r<-expand.grid(T=c(16L,64L),rho=c(0,.8),stringsAsFactors=FALSE);r$scenario<-'regular';r$informative<-FALSE
 r<-rbind(r,data.frame(T=64L,rho=0,scenario='irregular',informative=c(FALSE,TRUE)))
 r$cell<-paste0(r$scenario,'_T',r$T,'_rho',r$rho,ifelse(r$scenario=='irregular',ifelse(r$informative,'_informative','_exogenous'),''));r$index<-seq_len(nrow(r));r
}
ds_model<-function(cell) {m<-le_model(cell$scenario);m$T<-cell$T;m$time<-seq(0,6,length.out=m$T);m$rho<-cell$rho;m$informative<-cell$informative;m}
ds_generate<-function(n,model,prefix) {
 g<-rep(0:1,length.out=n);z<-matrix(rnorm(n*2),n);b0<-z[,1];b1<-.45*(.25*z[,1]+sqrt(1-.25^2)*z[,2]);quad<-if(model$scenario=='irregular') rnorm(n,0,.06) else rep(0,n)
 do.call(rbind,lapply(seq_len(n),function(i) {
  t<-model$time;if(model$scenario=='irregular') t[2:(length(t)-1)]<-t[2:(length(t)-1)]+runif(length(t)-2,-.025,.025)
  e<-rnorm(length(t),0,.3);if(model$rho!=0) for(j in 2:length(t)) e[j]<-model$rho*e[j-1]+sqrt(1-model$rho^2)*e[j]
  v<-b0[i]+(.2+.35*g[i]+b1[i])*t+quad[i]*(t-3)^2+e;keep<-rep(TRUE,length(t))
  if(model$scenario=='irregular') {
   keep<-runif(length(t))<if(model$informative) plogis(.6+.35*v) else .65
   drop<-runif(1)<if(model$informative) plogis(-1+.45*(b0[i]+6*b1[i])) else .3
   end<-if(drop) runif(1,3.2,5.5) else 6;keep<-keep&t<=end;keep[1:4]<-TRUE
  }
  data.frame(id=sprintf('%s%04d',prefix,i),time=t[keep],value=v[keep],group=g[i],visit=which(keep))
 }))
}
ds_configs<-function() {x<-le_configs();x[x$config!='flex_b5',]}
ds_profiles<-function() expand.grid(q=c(2L,8L),spread=c('prefix','spread'),quantum=c(0,.2),stringsAsFactors=FALSE)
# Only query rows ever used by declared profiles/inference are materialized.
# Original positions and row maps are preserved; interpolation is unchanged.
ds_cache_core<-function(query,reference) {
 q<-le_parts(query);r<-le_parts(reference)
 chosen<-lapply(q,function(p) {n<-nrow(p);sort(unique(c(seq_len(min(n,12)),max(1,n-1),n,round(c(n*.4,n*.6)),round(seq(1,n,length.out=min(8,n))))))})
 times<-unlist(Map(function(p,i) p$time[i],q,chosen),use.names=FALSE)
 pred<-time_distance<-matrix(NA_real_,length(times),length(r))
 for(j in seq_along(r)) {
  p<-r[[j]];if(nrow(p)>=2) pred[,j]<-approx(p$time,p$value,xout=times,rule=1,ties='ordered')$y
  ix<-findInterval(times,p$time);time_distance[,j]<-pmin(abs(times-p$time[pmax(1,ix)]),abs(times-p$time[pmin(nrow(p),ix+1)]))
 }
 offset<-c(0L,head(cumsum(lengths(chosen)),-1));rows<-Map(function(p,i,off) {out<-rep(NA_integer_,nrow(p));out[i]<-off+seq_along(i);out},q,chosen,offset)
 list(query=q,reference=r,pred=pred,time_distance=time_distance,rows=rows,
  qgroup=vapply(q,function(p) p$group[1],numeric(1)),rgroup=vapply(r,function(p) p$group[1],numeric(1)))
}
ds_original_cache_core<-le_cache_core
le_cache_core<-ds_cache_core
# Original API stays available: the study helper alone changes query allocation.
ds_analysis<-function(draws) {
 fits<-lapply(draws,analyse_longitudinal_model);fixed<-if(length(fits)==1) fits[[1]]$fixed else {
  z<-getFromNamespace('combine_estimates','flexsynth')(lapply(fits,function(f) c(effect=unname(f$fixed['estimate']))),
   lapply(fits,function(f) c(effect=unname(f$fixed['se']^2))),n=96,k=mean(vapply(draws,function(d) length(unique(d$id)),integer(1))),proper=TRUE,rule='synthpop',population_inference=TRUE,conf.level=.95)
  c(estimate=z$estimate,se=z$std.error,lower=z$conf.low,upper=z$conf.high)
 }
 c(fixed,random_slope_variance=mean(vapply(fits,`[[`,numeric(1),'random_slope_variance')),
  score=max(vapply(fits,function(f) f$diagnostics$score_per_person,numeric(1))),
  boundary=any(vapply(fits,function(f) f$diagnostics$boundary,logical(1))),
  regular=all(vapply(fits,function(f) !f$diagnostics$boundary&&f$diagnostics$covariance_hessian_positive,logical(1))),
  failed_optimizer_attempts=sum(vapply(fits,function(f) sum(!f$diagnostics$attempts$converged),integer(1))))
}
ds_utility<-function(draws,model,test) {
 Reduce('+',lapply(draws,function(d) {
  x<-la_data(d,'irregular');dep<-temporal_dependence(x,c(0,.11,.3,.6,1.2,2.5,6));obs<-observation_process(x,6,grace=.15)$summary
  c(mean_observations=nrow(d)/length(unique(d$id)),early_end_fraction=unname(obs['early_end_fraction']),
    setNames(dep$semivariance,paste0('variogram_',1:6)),forecast=le_forecast(d,test,1.5)['rmse'])
 }))/length(draws)
}
