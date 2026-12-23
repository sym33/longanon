library(longanon)
err<-function(e) stopifnot(inherits(tryCatch({force(e);NULL},error=identity),'error'))
d<-longitudinal_design('regular',points=12,empty_units=0,noise=.1)
a<-simulate_longitudinal(d,12,seed=1)$data;b<-simulate_longitudinal(d,12,seed=2)$data;c<-simulate_longitudinal(d,12,seed=3)$data
z<-anonymize_measurements(a,3,confidence=1,method='farthest',strata='group',return_audit=TRUE)
p<-audit_native_membership(a,b,c,z$release,knowledge=2,spread='spread',strata='group')
stopifnot(p$status=='evaluated',all(p$eligible==12),all(p$scores[[1]]==1),p$rates['auc']>=.5,p$rates['tpr']>=0,p$rates['tpr']<=1)
err(audit_native_membership(a,a,c,z$release))
unknown<-audit_native_membership(a,b,c,z$release,knowledge=2,spread='spread')
stopifnot(all(unknown$scores[[1]]==1))
# A noisily generated nonmember cohort is not used to set its own threshold.
fixed<-audit_native_membership(a,b,c,z$release,knowledge=2,spread='spread',strata='group')
stopifnot(identical(p$rates,fixed$rates))
e<-longitudinal_design('events',empty_units=0,episodes=1,dropout=0)
a<-simulate_longitudinal(e,12,seed=7)$data;b<-simulate_longitudinal(e,12,seed=8)$data;c<-simulate_longitudinal(e,12,seed=9)$data
cohort<-longitudinal_events(a,setNames(a$subjects$sensitive,a$subjects$id),.1,ties='source_order')$cohort
z<-anonymize_temporal_events(cohort,c(0,2),2,confidence=1,preserve='target',suppression='local')
p<-audit_native_membership(a,b,c,z,knowledge=2,spread='spread')
stopifnot(p$status=='evaluated',p$within_event_contract,all(is.finite(p$rates)))
stopifnot(!audit_native_membership(a,b,c,z,knowledge=3)$within_event_contract)
cat('Independent member/test/calibration namespaces, observed-only set/ordered attacks, public strata and explicit knowledge scope passed.\n')
