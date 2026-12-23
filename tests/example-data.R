library(longanon)
e<-new.env(parent=baseenv())
for(name in c('long_regular','long_irregular','long_events')) {
 data(list=name,package='longanon',envir=e);z<-get(name,e)
 stopifnot(nrow(z$data$subjects)==32,is.null(z$truth),identical(z$metadata$source,'No real data or empirical schedule templates'),z$metadata$licence=='GPL-3')
 replay<-simulate_longitudinal(z$metadata$design,z$metadata$n,z$metadata$seed,id_prefix=z$metadata$id_prefix)
 stopifnot(isTRUE(all.equal(z,replay,tolerance=1e-12)),!is.null(system.file('simulation','generate-examples.R',package='longanon')))
}
cat('All three bundled artificial datasets regenerate from their own documented laws, without latent truth or third-party records.\n')
