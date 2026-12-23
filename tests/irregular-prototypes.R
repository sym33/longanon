library(longanon)
set.seed(11)
d<-do.call(rbind,lapply(1:17,function(i) data.frame(id=paste0('private',i),time=sort(c(0,runif(i%%5+1),1)),value=rnorm(i%%5+3))))
x<-la_data(d,'irregular')
for(k in c(2L,4L,8L)) for(features in c('summary','temporal')) {
 z<-anonymize_irregular_prototypes(x,k,features,return_audit=TRUE)
 stopifnot(audit_signatures(z$release)$minimum_multiplicity>=k)
 stopifnot(length(unique(z$release$data$id))==17,length(z$audit$origins)==17)
 stopifnot(!any(grepl('private',z$release$data$id)))
 # Every emitted history is an intact input history, with its native clock.
 original<-split(d,d$id)
 for(p in split(z$release$data,z$release$data$id)) stopifnot(any(vapply(original,function(q) identical(p$time,q$time)&&identical(p$value,q$value),logical(1))))
 stopifnot(!'audit'%in%names(z$release),all(lengths(z$audit$origins)>=k))
}
stopifnot(inherits(try(anonymize_irregular_prototypes(x,time_breaks=c(.1,1)),silent=TRUE),'try-error'))
stopifnot(inherits(try(anonymize_irregular_prototypes(x,k=18),silent=TRUE),'try-error'))
stopifnot(inherits(try(anonymize_irregular_prototypes(x,return_audit=NA),silent=TRUE),'try-error'))
# Tied features, singleton histories and terminal remainders still have valid k.
y<-la_data(data.frame(id=1:9,time=0,value=0),'irregular')
stopifnot(audit_signatures(anonymize_irregular_prototypes(y,k=4))$minimum_multiplicity>=4)

# A safe long repeated event log must not mine unbounded frequent patterns.
e<-do.call(rbind,lapply(1:8,function(i) data.frame(id=as.character(i),time=seq_len(30),value=rep(c('A','B','C'),10))))
ec<-event_cohort(e,data.frame(id=as.character(1:8),sensitive='s'))
r<-anonymize_tlkc(ec,k=4,L=2,confidence=1,max_patterns=12)
stopifnot(r$verification$passed,nrow(r$events)==nrow(e))

stopifnot(nrow(core_methods("native"))==3L,any(grepl("Native irregular",core_methods("native")$method)),any(grepl("LDA",core_methods("coded")$method)),nrow(core_methods())==9L)

stopifnot(grepl("Experimental negative control",core_methods("native")$qualification[2]),grepl("generic MDAV",core_methods("native")$qualification[1]))
