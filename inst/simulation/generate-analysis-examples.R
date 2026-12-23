# Own bounded mathematical laws only; writes to a chosen destination.
make_analysis_examples <- function(output_dir) {
 if(!requireNamespace('longanon',quietly=TRUE)) stop('Install longanon first.')
 dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
 settings<-list(analysis_regular=list(type='regular',n=3200L,seed=202611221L,effect=.3),
  analysis_irregular=list(type='irregular',n=3200L,seed=202611222L,informative=3),
  analysis_events=list(type='events',n=800L,seed=202611223L,probability=.75,censor='none'))
 manifest<-list()
 for(name in names(settings)) {
  z<-do.call(longanon::simulate_analysis_history,c(settings[[name]],list(return_truth=FALSE,id_prefix=paste0(name,'_'))))
  assign(name,z);save(list=name,file=file.path(output_dir,paste0(name,'.rda')),version=2,compress='xz')
  manifest[[name]]<-data.frame(dataset=name,type=settings[[name]]$type,units=settings[[name]]$n,
   seed=settings[[name]]$seed,model_version=z$metadata$model_version,licence='GPL-3',
   source='Own bounded laws; no source records or copied schedules; no evaluator truth stored')
 }
 utils::write.csv(do.call(rbind,manifest),file.path(output_dir,'analysis-manifest.csv'),row.names=FALSE)
 invisible(manifest)
}
if(sys.nframe()==0L) {
 args<-commandArgs(trailingOnly=TRUE)
 destination<-if(length(args)) args[1L] else file.path(tempdir(),'longanon-analysis-examples')
 make_analysis_examples(destination)
 cat('Own-law analysis examples generated in',normalizePath(destination),'\n')
}
