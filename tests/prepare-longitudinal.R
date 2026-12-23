library(longanon)
fails <- function(expr, text) {
 msg <- tryCatch({force(expr); NULL},error=conditionMessage)
 stopifnot(!is.null(msg),grepl(text,msg,fixed=TRUE))
}
strip_report <- function(x) {attr(x,'preparation') <- NULL; x}
# Arbitrary column names, unsorted rows and unused identifiers: no unintended
# columns enter the canonical data, and all recorded points survive.
d <- data.frame(person=rep(paste0('private_',1:6),each=3),
 day=rep(0:2,6),score=1:18,note='private_note')
d <- d[rev(seq_len(nrow(d))),]
map <- c(id='person',time='day',value='score')
x <- prepare_longitudinal(d,'regular',map,time_unit='days',protection_unit='person')
expected <- la_data(d,'regular','person','day','score')
stopifnot(identical(strip_report(x),expected),
 identical(attr(x,'preparation')$unmapped_columns$data,'note'))
stopifnot(!grepl('private_',paste(capture.output(print(x)),collapse='')))
set.seed(11);a <- anonymize(x,k=3)
set.seed(11);b <- anonymize(expected,k=3)
stopifnot(identical(a$data,b$data),identical(a$privacy,b$privacy),
 identical(a$parameters$time_unit,'days'),identical(a$parameters$protection_unit,'person'),
 !grepl('private_',paste(capture.output(str(a)),collapse='')),
 is.null(attr(a,'preparation')))
set.seed(11);bundle <- anonymize(x,k=3,return_audit=TRUE)
stopifnot(identical(bundle$release,a),audit_anonymized(bundle$release)$passed)
fails(prepare_longitudinal(d,'regular',map,time_unit='days'), 'protection_unit')
fails(prepare_longitudinal(d,'regular',map,protection_unit='person'), 'time_unit')
fails(prepare_longitudinal(d,'regular',c(id='missing',time='day',value='score'),
 time_unit='days',protection_unit='person'),'source columns not found: missing')
fails(prepare_longitudinal(d,'regular',c(id='person',time='day',value='day'),
 time_unit='days',protection_unit='person'),'distinct roles')
roster <- data.frame(id=c(unique(d$person),'empty'))
fails(prepare_longitudinal(d,'regular',map,subjects=roster,
 time_unit='days',protection_unit='person'),'no empty units')
bad <- d;bad$day <- as.Date('2025-01-01')+bad$day
fails(prepare_longitudinal(bad,'regular',map,time_unit='days',protection_unit='person'),'finite numeric')
# Native irregular import: two episodes of one person, replicated times,
# categorical labels, explicit missing/not-measured, and two empty roster units.
s <- data.frame(person=c('a','b','c'),group=c('low','high','low'))
ep <- data.frame(person=c('a','a','b'),stay=c('a1','a2','b1'),lo=c(0,10,0),hi=c(5,15,5))
di <- data.frame(channel=c('score','state'),storage=c('numeric','categorical'),units=c('points',''))
m <- data.frame(stay=c('a1','a1','a1','a2','a2'),channel=c('score','score','state','score','score'),
 clock=c(1,1,2,11,12),number=c(2,3,NA,NA,NA),
 state=c('observed','observed','observed','missing','not_measured'),
 category=c(NA,NA,'stable',NA,NA),record=paste0('obs',1:5))
im <- c(episode_id='stay',variable='channel',time='clock',value='number',status='state',label='category',observation_id='record')
sm <- c(id='person',sensitive='group')
em <- c(id='person',episode_id='stay',start='lo',end='hi')
dm <- c(variable='channel',kind='storage',unit='units')
make <- function(z=m, ...) prepare_longitudinal(z,'irregular',im,subjects=s,
 subject_columns=sm,episodes=ep,episode_columns=em,dictionary=di,dictionary_columns=dm,
 time_unit='hours',protection_unit='person',time_reference='person',...)
h <- make()
empty_histories <- prepare_longitudinal(m[FALSE,],'irregular',im[names(im)!='observation_id'],
 subjects=s,subject_columns=sm,episodes=ep,episode_columns=em,dictionary=di,
 dictionary_columns=dm,time_unit='hours',protection_unit='person',time_reference='person')
stopifnot(nrow(empty_histories$subjects)==3,nrow(empty_histories$measurements)==0)
stopifnot(nrow(h$subjects)==3,nrow(h$episodes)==3,nrow(h$measurements)==5,
 identical(h$measurements$observation_id,m$record),
 identical(h$measurements$time,m$clock),identical(h$measurements$value,m$number),
 identical(h$measurements$status,m$state),identical(h$measurements$label,m$category),
 all(h$measurements$episode_id==m$stay))
bad <- m;bad$state[4] <- 'observed';fails(make(bad),'Observed cells need')
bad <- m;bad$clock[1] <- 99;fails(make(bad),'outside its declared episode')
bad <- m;bad$stay[1] <- 'unknown';fails(make(bad),'outside its declared episode')
bad <- m;bad$number[4] <- 0;fails(make(bad),'Unobserved/inapplicable')
# Complete source example used for a public release, including the empty unit.
source(system.file('examples','own-data.R',package='longanon'),local=TRUE)
stopifnot(audit_anonymized(irregular_release)$passed,
 nrow(irregular_release$subjects)==nrow(people),
 is.null(attr(irregular_release,'preparation')),is.null(attr(event_release,'preparation')),
 all(is.finite(analyse_anon(irregular_release)$answers$width)))
# Event ties require documentary order; shuffled source rows preserve that
# order and exact timestamps. Roster includes originally empty histories.
events <- data.frame(who=c('a','a','b'),at=c(2,2,4),activity=c('x','y','x'),pos=c(1L,2L,1L))
em <- c(id='who',time='at',value='activity',source_order='pos')
make_event <- function(z=events, map=em)prepare_longitudinal(z,'events',map,subjects=s,
 subject_columns=sm,time_unit='days',protection_unit='person')
e <- make_event(events[c(2,3,1),])
stopifnot(nrow(e$subjects)==3,nrow(e$events)==3,
 identical(e$origin_times,c(2,2,4)),identical(e$events$event,c('x','y','x')),
 identical(e$events$position,c(1L,2L,1L)))
fails(make_event(map=em[1:3]),'tied event times need')
bad <- events;bad$pos[2] <- 1L;fails(make_event(bad),'Repeated source_order')
bad <- events;bad$pos[2] <- NA;fails(make_event(bad),'complete positive integer')
bad <- events;bad$at[2] <- 1;fails(make_event(bad),'not chronological')
bad <- events;bad$who[1] <- 'outsider';fails(make_event(bad),'outside subjects')
empty <- make_event(events[FALSE,]);stopifnot(nrow(empty$subjects)==3,nrow(empty$events)==0)
# Without ties/order the native constructor is reproduced, including binning.
events$at[2] <- 3
e <- make_event(map=em[1:3])
native <- event_cohort(data.frame(id=events$who,time=events$at,value=events$activity),
 data.frame(id=s$person,sensitive=s$group))
native$time_unit <- 'days';native$protection_unit <- 'person'
stopifnot(identical(strip_report(e),native))
f <- tempfile(fileext='.rds');saveRDS(h,f)
stopifnot(identical(readRDS(f),h));unlink(f)
