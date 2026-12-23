library(longanon)
make<-function(name,features) longitudinal_method(name,c('regular','irregular'),function(data,profile) {
 stopifnot(inherits(data,'la_clinical_history'),!any(c('truth','latent','metadata')%in%names(data)))
 anonymize_measurements(data,profile$k,profile$confidence,method='farthest',features=features,
  tasks=list(longitudinal_task('mean','m',variable='signal1')),return_audit=TRUE)
},'measurement_set')
methods<-list(make('summary','summary'),make('temporal','temporal'),
 longitudinal_method('failure','regular',function(data,profile) stop('Deliberate method failure'),output='measurement_set'))
designs<-list(a=longitudinal_design('regular',points=12,empty_units=0),b=longitudinal_design('irregular',nodes=24,visit_rate=5,empty_units=0))
tasks<-list(regular=list(longitudinal_task('mean','m',variable='signal1')),irregular=list(longitudinal_task('mean','m',variable='signal1')))
set.seed(912);seed<-.Random.seed
a<-benchmark_longitudinal(designs,methods,tasks,repetitions=2,n=8,profiles=list(p=list(k=2,confidence=1)),seed=9)
b<-benchmark_longitudinal(rev(designs),rev(methods),tasks,repetitions=2,n=8,profiles=list(p=list(k=2,confidence=1)),seed=9)
stopifnot(identical(seed,.Random.seed),sum(a$runs$status=='method_error')==2,sum(a$runs$status=='not_applicable')==2,
 all(a$task_results$reference[a$task_results$method=='original']==a$task_results$estimate[a$task_results$method=='original']),
 all(a$summary$independent_cohorts==2),all(a$summary$qualified_tasks<=2),any(a$summary$method=='failure'))
cols<-setdiff(names(a$runs),'elapsed');aa<-a$runs[order(a$runs$run_id),cols];bb<-b$runs[order(b$runs$run_id),cols];rownames(aa)<-rownames(bb)<-NULL
stopifnot(identical(aa,bb))
aa<-a$task_results[order(a$task_results$run_id),];bb<-b$task_results[order(b$task_results$run_id),];rownames(aa)<-rownames(bb)<-NULL
stopifnot(identical(aa,bb),is.null(a$private_bundles))
cat('Shared cohorts, order-independent RNG/output, observed-only method input, retained failures and independent-cohort summaries passed.\n')
