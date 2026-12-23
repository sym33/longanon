library(longanon)
err<-function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
# A literal tiny source has target repetition, original target absence, and
# a unit that is empty from import. Public intervals have independently known
# possible first-target values [0,2), [2,4), [4,6).
d<-data.frame(id=c('a','a','a','b','b','c','c','d'),
 time=c(0,1,5,0,3,0,5,0),
 value=c('start','finish','finish','start','finish','start','finish','start'))
cohort<-event_cohort(d,data.frame(id=letters[1:5],sensitive=c('s','t','s','t','s')))
# Build a complete valid public artifact using the real producer, then set a
# declared coarse interval fixture. k=2 would forbid the three distinct target
# cells, so use the same broad producer cell for all targets in this fixture.
bundle<-anonymize_temporal_events(cohort,c(0,6),k=2,L=1,confidence=1,
 preserve='finish',suppression='local',return_audit=TRUE)
r<-bundle$release
z<-temporal_indicators(r,'finish',thresholds=c(0,1,6),probabilities=c(0,.5,1))
stopifnot(z$counts$roster_units==5,z$counts$units_with_recorded_target==3,
 z$counts$preserved_target_events==4,z$counts$recorded_target_fraction==3/5,
 z$mean$lower==0,z$mean$upper==6,
 identical(z$fractions$lower_full_roster,c(0,0,3/5)),
 identical(z$fractions$upper_full_roster,c(0,3/5,3/5)),
 identical(z$fractions$lower_conditional,c(0,0,1)),
 identical(z$fractions$upper_conditional,c(0,1,1)),
 !any(c('id','audit','source','subject_map','event_map')%in%names(z)))
# Exhaust independently all lattice realizations of three first target times
# within [0,6). Every cohort mean, quantile and strict-before fraction must
# satisfy the public bounds, including threshold equality.
for(a in 0:5) for(b in 0:5) for(c in 0:5) {
 v<-c(a,b,c)
 stopifnot(mean(v)>=z$mean$lower,mean(v)<z$mean$upper)
 for(j in 1:3) {
  p<-c(0,.5,1)[j];q<-as.numeric(quantile(v,p,type=1))
  stopifnot(q>=z$quantiles$lower[j],q<z$quantiles$upper[j])
  t<-c(0,1,6)[j];fraction<-sum(v<t)/5
  stopifnot(z$fractions$lower_full_roster[j]<=fraction,
            z$fractions$upper_full_roster[j]>=fraction)
 }
}
# Published derived summaries do not depend on private audit fields.
err(temporal_indicators(bundle,'finish'))
err(temporal_indicators(r,'start'))
err(temporal_indicators(r,'finish',thresholds=c(1,1)))
err(temporal_indicators(r,'finish',probabilities=1.1))
extended<-r;extended$audit<-bundle$audit
err(temporal_indicators(extended,'finish'))
wrong<-r;wrong$parameters$clock<-'first surviving event'
err(temporal_indicators(wrong,'finish'))
# Distinct target intervals make selecting a later target detectably wrong.
dd<-do.call(rbind,lapply(1:5,function(i) {
 t<-if(i<=2)c(10,11,15) else if(i<=4)c(10,15) else 10
 data.frame(id=letters[i],time=t,value=c('start',rep('finish',length(t)-1L)))
}))
cc<-event_cohort(dd,data.frame(id=letters[1:6],sensitive=rep(c('s','t'),3)))
rr<-anonymize_temporal_events(cc,c(0,2,4,6),k=2,L=1,confidence=1,
 preserve='finish',suppression='local')
zz<-temporal_indicators(rr,'finish',thresholds=c(2,4,6),probabilities=c(.5,.75))
stopifnot(zz$mean$lower==2,zz$mean$upper==4,
 zz$counts$units_with_recorded_target==4,zz$counts$preserved_target_events==6,
 identical(zz$fractions$lower_full_roster,c(2/6,2/6,4/6)),
 identical(zz$fractions$upper_full_roster,c(2/6,2/6,4/6)),
 identical(zz$quantiles$lower,c(0,4)),identical(zz$quantiles$upper,c(2,6)))
# The real producer requires an observed preserved label. An artifact losing
# all such targets cannot be interpreted as a legitimate zero-completion rate.
none<-r;none$events<-none$events[none$events$event!='finish',,drop=FALSE]
err(temporal_indicators(none,'finish',thresholds=c(0,6)))
cat('Public temporal indicators: original denominators, repetition, empty units, strict boundaries, exhaustive realized-cohort containment and private-payload rejection passed.\n')
