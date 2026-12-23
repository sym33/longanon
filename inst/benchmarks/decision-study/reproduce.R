# Run from an unpacked longanon source-package root with dependencies installed.
# No downloads, remote jobs, CI, or automatic paper submission.
root<-'inst/benchmarks/decision-study'
if(!file.exists('DESCRIPTION')||!dir.exists(root)) stop('Run from unpacked longanon source root.')
dir.create('validation/decision-study',recursive=TRUE,showWarnings=FALSE)
dir.create('validation/longitudinal-evaluation',recursive=TRUE,showWarnings=FALSE)
copy_new<-function(from,to) {
 if(file.exists(to)) {if(!identical(unname(tools::md5sum(from)),unname(tools::md5sum(to)))) stop(paste('Refuse differing reproduction source:',to))} else stopifnot(file.copy(from,to))
}
for(p in list.files(root,full.names=TRUE)) if(!dir.exists(p)) copy_new(p,file.path('validation/decision-study',basename(p)))
for(name in c('helpers.R','event-helpers.R')) copy_new(file.path('inst/benchmarks/longitudinal-evaluation',name),file.path('validation/longitudinal-evaluation',name))
for(script in c('run-local.R','run-event-local.R','summarize.R')) {
 status<-system2(file.path(R.home('bin'),'Rscript'),file.path('validation/decision-study',script))
 if(status!=0L) stop(paste('Reproduction failed; preserve outputs:',script))
}
cat('New study complete. Python matplotlib is optional for figures/report.\n')
