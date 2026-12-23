library(longanon)
expected<-c(analysis_regular=3200L,analysis_irregular=3200L,analysis_events=800L)
for(nm in names(expected)) {
 env<-new.env();data(list=nm,package='longanon',envir=env);x<-env[[nm]]
 stopifnot(nrow(x$data$subjects)==expected[nm],!'truth'%in%names(x),x$metadata$licence=='GPL-3',
  x$metadata$model_version=='longanon-analysis-1.0')
 recipe<-x$metadata$parameters
 y<-do.call(simulate_analysis_history,c(recipe,list(return_truth=FALSE)))
 stopifnot(isTRUE(all.equal(x,y,tolerance=1e-12)))
}
stopifnot(nzchar(system.file('simulation','generate-analysis-examples.R',package='longanon')))
