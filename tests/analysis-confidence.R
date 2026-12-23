library(longanon)
path<-Sys.getenv('LONGANON_OPENDP_PATH')
if(nzchar(path)) {
 z<-simulate_analysis_history('irregular',n=40,seed=99)
 r<-release_longitudinal_estimates(z$data,z$estimand,1,z$public_n,module_path=path,allow_contrib=TRUE)
 a<-longitudinal_confidence(r)
 stopifnot(a$upper-a$lower<=r$estimates$upper-r$estimates$lower+1e-12,
  identical(attr(a,'privacy'),r$privacy),is.finite(a$public_variance_bound),
  isTRUE(all.equal(a$estimate,r$estimates$estimate)))
}
# Independent exhaustive two-node predictable sampling design: bounded latent
# curves drawn from four equiprobable corners, p2 depends on observed first value.
values<-expand.grid(y1=c(0,1),y2=c(0,1));prob<-weight<-numeric()
for(i in seq_len(nrow(values))) for(r1 in 0:1) for(r2 in 0:1) {
 y<-as.numeric(values[i,]);p1<-.5;p2<-if(r1==1L&&y[1L]==1).8 else .2
 prob<-c(prob,.25*(if(r1) p1 else 1-p1)*(if(r2) p2 else 1-p2))
 weight<-c(weight,.5*r1*y[1L]/p1+.5*r2*y[2L]/p2)
}
mean<-sum(prob*weight);variance<-sum(prob*(weight-mean)^2)
stopifnot(abs(sum(prob)-1)<1e-12,abs(mean-.5)<1e-12,variance<=.25+(1/.2-1)*sum(c(.5,.5)^2))
