library(longanon)
if(requireNamespace('sdcMicro',quietly=TRUE)) {
 z<-simulate_longitudinal_control('regular',n=16,seed=44);x<-la_data(z$data,'regular');p<-split(x$data,x$data$id)
 for(features in c('values','centered','slopes','smoothed_slopes')) {
  r<-anonymize_sdc_features(x,k=4,features=features,return_audit=TRUE)
  stopifnot(audit_signatures(r$release)$minimum_multiplicity>=4,!any(grepl('p000',r$release$data$id)))
  for(id in names(r$audit$origins)) {
   expected<-colMeans(do.call(rbind,lapply(p[r$audit$origins[[id]]],`[[`,'value')))
   emitted<-r$release$data$value[r$release$data$id==id]
   stopifnot(max(abs(expected-emitted))<1e-10)
  }
  original_mean<-colMeans(do.call(rbind,lapply(p,`[[`,'value')))
  release_mean<-colMeans(do.call(rbind,lapply(split(r$release$data,r$release$data$id),`[[`,'value')))
  stopifnot(max(abs(original_mean-release_mean))<1e-10)
 }
 # Equal derivative centroids cannot justify restoring original individual levels.
 d<-data.frame(id=rep(1:8,each=4),time=rep(0:3,8),value=as.vector(t(outer(1:8,0:3,'+'))))
 r<-anonymize_sdc_features(la_data(d),k=2,features='slopes')
 stopifnot(audit_signatures(r)$minimum_multiplicity>=2)
 stopifnot(inherits(try(anonymize_sdc_features(x,k=17),silent=TRUE),'try-error'))
}
