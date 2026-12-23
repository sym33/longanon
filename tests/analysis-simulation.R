library(longanon)
set.seed(34);before<-.Random.seed
for(type in c('regular','irregular','events')) {
 z<-simulate_analysis_history(type,n=24,seed=35,return_truth=TRUE,censor='informative')
 stopifnot(identical(before,.Random.seed),nrow(z$data$subjects)==24L,
  isTRUE(all.equal(z$data,simulate_analysis_history(type,n=24,seed=35,censor='informative')$data)))
 v<-longitudinal_contributions(z$data,z$estimand)[[1L]]
 stopifnot(nrow(v$values)==24L,all(is.finite(v$values)),all(v$values>=v$bounds[1L]),all(v$values<=v$bounds[2L]))
 if(type=='events') stopifnot(mean(v$values[,'lower'])<=z$truth$full_cohort,z$truth$full_cohort<=mean(v$values[,'upper']))
 if(type=='irregular') stopifnot(all(z$data$measurements$observation_probability>=.2),!'truth'%in%names(z$data))
}
