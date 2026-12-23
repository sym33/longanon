library(longanon)
source(system.file('case-studies','event-indicators','independent-checks.R',package='longanon'))
err<-function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e)TRUE))
d<-data.frame(id=c('a','a','a','b','b','c','c','d'),
 time=c(0,1,5,0,3,0,5,0),
 value=c('start','finish','finish','start','finish','start','finish','start'))
original<-event_cohort(d,data.frame(id=letters[1:5],sensitive=c('s','t','s','t','s')))
b<-anonymize_temporal_events(original,c(0,6),k=2,L=1,confidence=1,
 preserve='finish',suppression='local',return_audit=TRUE)
p<-temporal_indicators(b$release,'finish',thresholds=c(1,3,6),probabilities=c(.5,.9))
truth<-case_source_check(original,b,'finish',p,c(1,3,6),c(.5,.9))
stopifnot(truth$mean==3,truth$complete_source_check,
 case_census(b$release)$minimum_support==3)
# Repeat events are counted as one case in a query. The repeated finish pair
# has support one, so increasing the declared L exposes the unsafe contract.
pair<-b$release;pair$privacy$L<-2L
stopifnot(!case_census(pair)$passed,case_census(pair)$minimum_support==1)
# A structurally protected but shifted clock must fail source correspondence.
shift<-b;shift$release$events$time_lower<-shift$release$events$time_lower+6
shift$release$events$time_upper<-shift$release$events$time_upper+6
stopifnot(case_census(shift$release)$passed)
shift_public<-temporal_indicators(shift$release,'finish',thresholds=c(1,3,6),probabilities=c(.5,.9))
err(case_source_check(original,shift,'finish',shift_public,c(1,3,6),c(.5,.9)))
# Neither wrong sensitive labels nor a swapped private correspondence is
# accepted because a different numerical privacy check happens to pass.
wrong<-b;wrong$release$subjects$sensitive<-rep('wrong',nrow(wrong$release$subjects))
err(case_source_check(original,wrong,'finish',p,c(1,3,6),c(.5,.9)))
swapped<-b
swapped$audit$subject_map$released_id[1:2]<-rev(swapped$audit$subject_map$released_id[1:2])
err(case_source_check(original,swapped,'finish',p,c(1,3,6),c(.5,.9)))
cat('Complete application verifier falsification: whole-case counting, altered clocks, attributes and source correspondence all detected.\n')
