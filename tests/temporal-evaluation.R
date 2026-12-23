library(longanon)
err<-function(e) stopifnot(tryCatch({force(e);FALSE},error=function(e) TRUE))
x<-la_data(data.frame(id="a",time=c(0,1,3),value=c(0,1,3)),"irregular")
v<-temporal_dependence(x,c(0,1,3))
stopifnot(identical(v$pairs,c(1L,2L)),abs(v$semivariance[1]-.5)<1e-12,
 abs(v$semivariance[2]-3.25)<1e-12)
err(temporal_dependence(x,c(0,1,3),max_pairs=2))
y<-x;y$data$value<-y$data$time^2
f<-trajectory_features(y);stopifnot(abs(f$quadratic-1)<1e-12,f$slope_change==3,f$slope_change_time==1)
z<-observation_process(x,horizon=4,grace=.5)
stopifnot(z$summary['early_end_fraction']==1,is.na(z$summary['count_value_correlation']))
e<-la_data(data.frame(id='p1',time=c(0,1,3),value=c('A','B','A')),'events')
d<-event_dynamics(e,c('p1','p2'),4,initial_state='A',target='B')
stopifnot(sum(d$residence$duration)==8,
 sum(d$residence$duration[d$residence$state=='A'])==6,
 d$endpoints$duration[2]==4,!d$endpoints$event[2])
stopifnot(d$transitions$rate[d$transitions$from=='A'&d$transitions$to=='B']==1/6)
err(event_dynamics(e,c('p1','p2'),4));err(event_dynamics(e,'p1',2,'A'))
# Boundary-tie calibration exactly meets nominal empirical FPR.
r<-calibrate_temporal_attack(c(2,2),c(0,0),rep(0,20))
stopifnot(r['tpr']==1,abs(r['fpr']-.05)<1e-12,r['auc']==1)
# Private provenance follows emitted permutations; default public outputs do not.
x<-la_data(data.frame(id=rep(paste0('m',1:8),each=4),time=rep(0:3,8),value=rep(1:8,each=4)+rep(0:3,8)))
a<-x;a$data$id<-paste0('a',a$data$id);a$data$value<-a$data$value+.4
set.seed(71);t<-anonymize_trajectories(x,2,'sts',return_audit=TRUE)
stopifnot(length(t$audit$origins)==8,all(lengths(t$audit$origins)>=2),
 setequal(unlist(t$audit$origins),unique(x$data$id)),!('origins' %in% names(t$release)))
l<-audit_temporal_linkage(x,a,t$release,t$audit$origins,spread='spread')
stopifnot(nrow(l)==8,all(l$origin_set_hit>=0&l$origin_set_hit<=1),
 all(l$uniform_person_hit<=l$origin_set_hit))
# Identity and repeated identical releases do not create fictitious composition gain.
release<-getFromNamespace('release','longanon')
raw<-release(x$data,'regular','fixture',list(scope='unprotected'),list())
o<-setNames(lapply(unique(x$data$id),identity),unique(x$data$id))
c<-audit_release_composition(x,a,list(raw,raw),list(o,o),knowledge=4)
stopifnot(all(c$candidates==1),all(c$true_retained),all(c$uniform_candidate_success==1))
# Hand-constructed cross-release intersection: first release reveals one of
# {m1,m2}, the second one of {m1,m3}; their intersection singles out m1.
one<-x;one$data<-one$data[one$data$id %in% c('m1','m2','m3'),]
r1<-release(one$data[one$data$id=='m1',],'regular','fixture',list(scope='fixture'),list())
r2<-r1
c<-audit_release_composition(one,a,list(r1,r2),list(list(m1=c('m1','m2')),list(m1=c('m1','m3'))),knowledge=4)
p<-c[c$id=='m1',];stopifnot(identical(p$candidates,c(2L,1L)),all(p$true_retained))
# Arbitrary withheld positions cannot leak via known positions.
z<-audit_temporal_inference(x,a,raw,known=c(1,4),target=c(2,3))
stopifnot(z$assisted_loss==0,z$baseline_loss>0,z$eligible_queries==8)
err(audit_temporal_inference(x,a,raw,known=c(1,2),target=2))
att<-list(queries=setNames(rep(c('s','t'),4),unique(x$data$id)),
 auxiliary=setNames(rep(c('t','s'),4),unique(a$data$id)),
 released=setNames(rep(c('s','t'),4),unique(x$data$id)))
z<-audit_temporal_inference(x,a,raw,known=c(1,4),attributes=att)
stopifnot(z$metric=='misclassification_rate',z$assisted_loss==0)
if(requireNamespace('sdcMicro',quietly=TRUE)) {
 s<-anonymize_sdc(x,2,return_audit=TRUE)
 stopifnot(setequal(unlist(s$audit$origins),unique(x$data$id)),
 all(lengths(s$audit$origins)>=2),audit_signatures(s$release)$minimum_multiplicity>=2)
}
if(requireNamespace('ranger',quietly=TRUE)) {
 features<-matrix(c(seq(-3,-1,length.out=40),seq(1,3,length.out=40)),ncol=1,dimnames=list(NULL,'distance'))
 fit<-fit_temporal_attack(features,rep(0:1,each=40),trees=50)
 unloadNamespace('ranger') # Saved models must also score in a fresh namespace.
 scores<-score_temporal_attack(fit,features)
 stopifnot(mean(scores[41:80])>mean(scores[1:40]))
 err(score_temporal_attack(fit,data.frame(other=1)))
}
cat('Actual-time pair oracle, nonlinear fixture, state exposure/censoring, private provenance, composition intersection, withheld-block/attribute inference, calibrated ties and learned attack passed.\n')
# Independent residence extrema for one exact and one ambiguous state interval.
h<-generalization_hierarchy(data.frame(child=c('A','B','*'),parent=c('*','*',NA)))
tm<-generalization_hierarchy(data.frame(child=c('early','late','*'),parent=c('*','*',NA)))
seqs<-longitudinal_sequences(data.frame(id='p',position=1L,state='B',year='early'),data.frame(id='p'),list(state=h,year=tm))
bounds<-data.frame(code=c('early','late'),lower=c(1,3),upper=c(2,4))
r<-generalized_residence_bounds(seqs,'state','year','B',bounds,4,'A')
stopifnot(r$lower==2,r$upper==3)
seqs$data$state<-'*';seqs$generalized<-TRUE
r<-generalized_residence_bounds(seqs,'state','year','B',bounds,4,'A')
stopifnot(r$lower==0,r$upper==3)
# Public feature construction has no labels/IDs among predictors; original-data
# forecasts are exactly equivalent to identity-release forecasts on fresh people.
ff<-temporal_attack_features(x,a,raw,knowledge=2,spread='spread')
stopifnot(nrow(ff)==8,ncol(ff)==4,all(ff$nearest==0))
ft<-forecast_transport(x,raw,a,horizons=1,origin=1,tolerance=.1)
stopifnot(abs(ft$metrics$original_rmse-ft$metrics$released_rmse)<1e-12,ft$metrics$eligible_people==8)
err(forecast_transport(x,raw,x,horizons=1,origin=1))
