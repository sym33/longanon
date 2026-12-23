library(longanon)
for(type in c('regular','irregular','events')) {
 a<-simulate_longitudinal_control(type,n=16,seed=2)
 stopifnot(identical(a,simulate_longitudinal_control(type,n=16,seed=2)),is.null(a$truth),nrow(a$subjects)==16)
}
a<-simulate_longitudinal_control('regular',n=8,parameters=list(switch_rate=0),return_truth=TRUE)
b<-simulate_longitudinal_control('regular',n=8,parameters=list(switch_rate=4),return_truth=TRUE)
stopifnot(a$truth$process_point_variance==1,b$truth$process_point_variance==1)
i<-simulate_longitudinal_control('irregular',n=8,parameters=list(rho=.75),return_truth=TRUE)
stopifnot(abs(i$truth$visit_baseline_covariance-6.65*.75)<1e-12)
a<-simulate_longitudinal_control('events',n=16,seed=12,parameters=list(kappa=0),return_truth=TRUE)
b<-simulate_longitudinal_control('events',n=16,seed=12,parameters=list(kappa=.4),return_truth=TRUE)
stopifnot(identical(a$data$time,b$data$time),identical(a$truth$de_order,b$truth$de_order),all(table(a$subjects$group,a$subjects$sensitive)==4))
for(args in list(list(n=6),list(parameters=list(unknown=1)),list(parameters=list(rho=2),type='irregular'),list(return_truth=NA),list(parameters=list(T=8.5)))) stopifnot(inherits(try(do.call(simulate_longitudinal_control,args),silent=TRUE),'try-error'))
