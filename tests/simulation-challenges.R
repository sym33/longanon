library(longanon)
for(type in c('regular','irregular','events')) for(level in c(0L,5L)) {
 z<-simulate_longitudinal_challenge(type,n=8,level=level,seed=81,steps=128)
 stopifnot(identical(z,simulate_longitudinal_challenge(type,n=8,level=level,seed=81,steps=128)),is.null(z$truth),nrow(z$subjects)==8)
 stopifnot(all(z$data$time>=0&z$data$time<=1))
 if(type!='events') stopifnot(setequal(z$data$variable,c('y1','y2')),all(is.finite(z$data$value)))
}
z<-simulate_longitudinal_challenge('irregular',n=8,return_truth=TRUE,steps=128)
stopifnot(!is.null(z$truth),nrow(z$subjects)==8)
for(args in list(list(n=5),list(level=6),list(seed=-1),list(steps=1),list(return_truth=NA))) stopifnot(inherits(try(do.call(simulate_longitudinal_challenge,args),silent=TRUE),'try-error'))
