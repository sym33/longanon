library(longanon)
data(customer_histories)
q<-list(repeat90=temporal_query(rep('purchase',2),c(0,90)),
 late=temporal_query('purchase',c(180,270)),
 burst=temporal_query(rep('purchase',3),c(0,300),max_gap=14),
 recovery=temporal_query(c('cancellation','purchase'),c(0,300)))
scores<-getFromNamespace('la_temporal_point_scores','longanon')(customer_histories,q,100000L)
stopifnot(identical(unname(colMeans(scores)),c(.75,.75,.25,.5)))
fails<-function(expr)inherits(tryCatch({force(expr);NULL},error=identity),'error')
stopifnot(fails(release_temporal_counts(customer_histories,q,1,40)),
 fails(release_temporal_counts(customer_histories,q,1,39,allow_contrib=TRUE)))
module<-Sys.getenv('LONGANON_OPENDP_PATH')
if(nzchar(module)&&dir.exists(module)) {
 r<-release_temporal_counts(customer_histories,q,epsilon=1,public_n=40,
  module_path=module,allow_contrib=TRUE)
 stopifnot(audit_temporal_counts(r)$passed,r$privacy$checked_epsilon<=1,
  r$privacy$delta==0,all(r$estimates$lower>=0),all(r$estimates$upper<=1),
  identical(names(r$queries),names(q)),!any(c('source','truth','scores','sum')%in%names(r)))
 bad<-r;bad$estimates$original<-colMeans(scores)
 stopifnot(fails(audit_temporal_counts(bad)))
 bad<-r;bad$privacy$components$relation_checked[1]<-FALSE
 stopifnot(fails(audit_temporal_counts(bad)))
 bad<-r;bad$estimates$mechanism_radius[1]<-0
 stopifnot(fails(audit_temporal_counts(bad)))
 cat('EXECUTED actual OpenDP temporal count integration and public tamper controls.\n')
} else cat('SKIPPED actual temporal-count OpenDP: set LONGANON_OPENDP_PATH.\n')
