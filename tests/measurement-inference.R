library(longanon)
set.seed(811)
x<-simulate_longitudinal(longitudinal_design('regular',points=8,empty_units=0),n=24,seed=811,id_prefix='member_')$data
t<-longitudinal_task('mean','unit_mean',variable='signal1')
z<-anonymize_measurements(x,k=4,confidence=1,method='farthest',tasks=t,return_audit=TRUE)
pub<-measurement_task_intervals(z$release)
original<-evaluate_longitudinal_tasks(x,x,t)$estimate
stopifnot(pub$lower<=original,pub$upper>=original)
# Independent enumeration: exact min/max must both be attained, c=2..4.
for(c in 2:4) {
 values<-expand.grid(rep(list(c(0,.5,1)),c))
 feasible<-apply(values,1,min)==0 & apply(values,1,max)==1
 means<-rowMeans(values[feasible,,drop=FALSE])
 stopifnot(abs(min(means)-1/c)<1e-12,abs(max(means)-(1-1/c))<1e-12)
}
test<-simulate_longitudinal(longitudinal_design('regular',points=8,empty_units=0),n=24,seed=812,id_prefix='nonmember_')$data
cal<-simulate_longitudinal(longitudinal_design('regular',points=8,empty_units=0),n=24,seed=813,id_prefix='calibration_')$data
attack<-audit_statistic_membership(x,test,cal,z$release)
stopifnot(sum(attack$scores$members==1)>=2,all(attack$scores$nonmembers==0),
 all(attack$scores$calibration==0),attack$tpr>attack$fpr,attack$eligible['members']==24)
stopifnot(inherits(try(audit_statistic_membership(x,x,cal,z),silent=TRUE),'try-error'))
