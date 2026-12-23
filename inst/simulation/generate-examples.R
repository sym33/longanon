# Own artificial laws only. No network access, reference records or templates.
# Run as Rscript generate-examples.R /chosen/output/directory, or source and call
# make_longitudinal_examples(). The installed package directory is never changed.
make_longitudinal_examples <- function(output_dir) {
 if(!requireNamespace('longanon',quietly=TRUE)) stop('Install longanon first.')
 dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
 designs<-list(
  long_regular=longanon::longitudinal_design('regular',points=48,episodes=1,memory=.3,coupling=.7,
   regime_strength=.5,rare_motif=.15,noise=.15,empty_units=0),
  long_irregular=longanon::longitudinal_design('irregular',nodes=96,episodes=2,memory=.3,coupling=.5,
   informative_visits=1.2,dropout=.3,visit_rate=18,missing=.12,replicates=.15,batch=.3,empty_units=.06),
  long_events=longanon::longitudinal_design('events',episodes=2,rare_order=.15,batch=.3,dropout=.2,empty_units=.06))
 seeds<-c(long_regular=202611201L,long_irregular=202611202L,long_events=202611203L)
 manifest<-list()
 for(name in names(designs)) {
  z<-longanon::simulate_longitudinal(designs[[name]],n=32,seed=seeds[name],return_truth=FALSE,id_prefix=paste0(name,'_'))
  assign(name,z)
  save(list=name,file=file.path(output_dir,paste0(name,'.rda')),version=2,compress='xz')
  manifest[[name]]<-data.frame(dataset=name,seed=as.integer(seeds[name]),units=32,model_version=z$metadata$design$model_version,
   source='Own fully specified artificial law; no real observations or schedules',licence='GPL-3',truth='Regenerate separately with return_truth=TRUE')
 }
 utils::write.csv(do.call(rbind,manifest),file.path(output_dir,'simulation-manifest.csv'),row.names=FALSE)
 invisible(manifest)
}
if(sys.nframe()==0L) {
 args<-commandArgs(trailingOnly=TRUE)
 destination<-if(length(args)) args[1L] else file.path(tempdir(),'longanon-artificial-examples')
 make_longitudinal_examples(destination)
 cat('Artificial examples generated in',normalizePath(destination),'\n')
}
