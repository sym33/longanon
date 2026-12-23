library(longanon)
err<-function(e) stopifnot(tryCatch({force(e);FALSE},error=function(e) TRUE))
# Exact boundary classification, missing denominators, multiplicity and Wilson.
v<-rbind(data.frame(cohort=1:100,metric='loss',value=rep(.1,100)),data.frame(cohort=1:100,metric='covered',value=rep(1,100)))
r<-data.frame(metric=c('loss','covered'),limit=c(.2,.85),direction=c('le','ge'),kind=c('mean','proportion'))
z<-assess_longitudinal_requirements(v,r);stopifnot(all(z$status=='met'),z$lower[2]>.96,z$upper[2]<=1)
r$limit[1]<-.05;stopifnot(assess_longitudinal_requirements(v,r)$status[1]=='failed')
v$value[1]<-NA;stopifnot(assess_longitudinal_requirements(v,r)$status[1]=='inconclusive',assess_longitudinal_requirements(v,r,max_missing=.02)$missing[1]==1)
err(assess_longitudinal_requirements(rbind(v,v[1,]),r));v$value[101]<-.5;err(assess_longitudinal_requirements(v,r))
if(requireNamespace('nlme',quietly=TRUE)) {
 set.seed(445);d<-expand.grid(time=seq(0,6,length.out=8),id=1:16);d$group<-d$id%%2
 b0<-rnorm(16);b1<-rnorm(16,0,.45);d$value<-b0[d$id]+(.2+.35*d$group+b1[d$id])*d$time+rnorm(nrow(d),0,.3)
 f<-analyse_longitudinal_model(d)
 old<-nlme::lme(value~time*factor(group),random=~time|id,data=d,method='REML')
 stopifnot(abs(f$fixed['estimate']-nlme::fixef(old)[4])<1e-6,
  abs(f$random_slope_variance-as.matrix(nlme::getVarCov(old))[2,2])<1e-4)
 # Independently build full block covariance, not the Woodbury evaluator.
 center<-f$diagnostics$time_center;scale<-f$diagnostics$time_scale
 transform<-matrix(c(1,0,center,scale),2)
 D<-transform%*%matrix(c(f$random_intercept_variance,f$intercept_slope_covariance,f$intercept_slope_covariance,f$random_slope_variance),2)%*%t(transform)
 parts<-split(d,d$id);V<-matrix(0,nrow(d),nrow(d));X<-matrix(0,nrow(d),4);y<-numeric(nrow(d));at<-0
 for(p in parts) {
  ix<-at+seq_len(nrow(p));z<-cbind(1,(p$time-center)/scale)
  V[ix,ix]<-z%*%D%*%t(z)+diag(f$residual_variance,nrow(p))
  X[ix,]<-cbind(z,z*p$group[1]);y[ix]<-p$value;at<-max(ix)
 }
 iV<-solve(V);xx<-crossprod(X,iV%*%X);xy<-crossprod(X,iV%*%y)
 dense<-(as.numeric(determinant(V,logarithm=TRUE)$modulus)+as.numeric(determinant(xx,logarithm=TRUE)$modulus)+drop(crossprod(y,iV%*%y))-sum(xy*solve(xx,xy)))/2
 stopifnot(abs(dense-f$diagnostics$covariance_objective)<1e-6,f$diagnostics$score_per_person<1e-3,
  nrow(f$diagnostics$attempts)==2)
 d$time<-12*d$time+7;g<-analyse_longitudinal_model(d)
 stopifnot(abs(12*g$fixed['estimate']-f$fixed['estimate'])<1e-6,
  abs(144*g$random_slope_variance-f$random_slope_variance)<1e-5)
 err(analyse_longitudinal_model(transform(d,group=0)))
}
