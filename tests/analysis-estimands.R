library(longanon)
ids<-c('a','b','c','d')
x<-longitudinal_history(data.frame(id=ids,group=c('0','0','1','1')),
 data.frame(id=ids,episode_id=ids,start=0,end=2),
 data.frame(observation_id=paste0('o',1:16),episode_id=rep(ids,each=4),variable='signal',
  time=rep(c(0,.25,1,1.25),4),value=rep(c(.2,.2,.8,.8),4),status='observed',observation_probability=.5),
 dictionary=data.frame(variable='signal',kind='numeric',unit='bounded'),time_unit='days')
t<-longitudinal_estimand('change',variable='signal',baseline=c(0,.5),window=c(1,1.5))
v<-longitudinal_contributions(x,t)[[1L]]
stopifnot(max(abs(v$values-.6))<1e-12,identical(v$bounds,c(-1,1)))
w<-longitudinal_estimand('design_mean',variable='signal',window=c(0,2),grid=c(0,.25,1,1.25),probability_floor=.5)
z<-longitudinal_contributions(x,w)[[1L]]
stopifnot(max(abs(z$values-1))<1e-12,identical(z$bounds,c(0,2)))
err<-try(longitudinal_contributions(x,longitudinal_estimand('design_mean',variable='signal',window=c(0,2),grid=c(0,.25,1,1.25),probability_floor=.6)),silent=TRUE)
stopifnot(inherits(err,'try-error'))
# Censored event absence is unknown; fully followed absence is known zero.
e<-longitudinal_history(data.frame(id=ids),data.frame(id=ids,episode_id=ids,start=0,end=c(2,.5,2,.5)),
 events=data.frame(event_id=c('e1','e2'),episode_id=c('a','d'),time=c(.7,.3),event='done'),time_unit='days')
s<-longitudinal_estimand('completion',event='done',deadline=1,ascertainment='complete_until_episode_end')
a<-longitudinal_contributions(e,s)[[1L]]$values
stopifnot(identical(unname(a[,'lower']),c(1,0,0,1)),identical(unname(a[,'upper']),c(1,1,0,1)))
# No implicit ascertainment, causal effect or weight model.
stopifnot(inherits(try(longitudinal_estimand('completion',event='done',deadline=1),silent=TRUE),'try-error'))
# Exhaustive exact-integer replacement sensitivity over a small domain.
encode<-getFromNamespace('la_integer_query','longanon')
q<-encode(c(-1,-.5,0,.5,1),c(-1,1),.25,5L,.5)
stopifnot(q$diameter==8,q$sum==20)
for(a in seq(-1,1,by=.25)) for(b in seq(-1,1,by=.25)) {
 qa<-encode(c(a,0),c(-1,1),.25,2L,.5);qb<-encode(c(b,0),c(-1,1),.25,2L,.5)
 stopifnot(abs(qa$sum-qb$sum)<=qa$diameter)
}
stopifnot(inherits(try(release_longitudinal_estimates(x,t,1,4L),silent=TRUE),'try-error'))
path<-Sys.getenv('LONGANON_OPENDP_PATH')
if(nzchar(path)) {
 r<-release_longitudinal_estimates(x,t,1,4L,module_path=path,allow_contrib=TRUE)
 stopifnot(inherits(r,'la_analysis_release'),r$privacy$checked_epsilon<=1,r$privacy$delta==0,
  nrow(r$components)==1L,all(r$estimates$lower<=r$estimates$upper),
  !any(c('original','audit','source','contributions','ids','sum')%in%names(r)))
 stopifnot(audit_longitudinal_estimates(r)$passed,dp_budget(list(r,r))$epsilon==2)
 forged<-r;forged$components$radius<-0
 stopifnot(inherits(try(audit_longitudinal_estimates(forged),silent=TRUE),'try-error'))
 r2<-release_longitudinal_estimates(e,s,1,4L,module_path=path,allow_contrib=TRUE)
 stopifnot(nrow(r2$components)==2L,is.na(r2$estimates$estimate),
  r2$estimates$interval_type=='population_partial_identification_confidence',r2$privacy$checked_epsilon<=1)
 ct<-longitudinal_estimand('change',variable='signal',baseline=c(0,.5),window=c(1,1.5),group='group',contrast=c('1','0'))
 direct<-release_longitudinal_estimates(x,ct,1,c('1'=2L,'0'=2L),module_path=path,allow_contrib=TRUE)
 separate<-release_longitudinal_estimates(x,ct,1,c('1'=2L,'0'=2L),module_path=path,allow_contrib=TRUE,aggregation='separate')
 stopifnot(nrow(direct$components)==1L,nrow(separate$components)==2L,
  direct$components$public_n==4L,audit_longitudinal_estimates(direct)$passed,
  identical(direct$parameters$aggregation,'direct_contrast'))
}
