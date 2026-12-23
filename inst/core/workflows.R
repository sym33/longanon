# Shared, reproducible PRIVATE evaluation helpers for the three-method core.
# Source from project root after library(longanon). No automatic benchmarks.
core_hierarchies <- function() {
 state<-generalization_hierarchy(data.frame(child=c('L','M','H','not_H','*'),parent=c('not_H','not_H','*','*',NA)))
 year<-generalization_hierarchy(data.frame(child=c(as.character(0:15),paste0('Y',0:3),'*'),
   parent=c(paste0('Y',rep(0:3,each=4)),rep('*',4),NA)))
 list(state=state,year=year)
}
core_sequence <- function(events,subjects) {
 events<-events[order(events$id,events$time),,drop=FALSE]
 if(any(events$time<0|events$time>=16)) stop('Declared public time domain is [0,16) years.')
 data<-data.frame(id=events$id,position=as.integer(ave(seq_len(nrow(events)),events$id,FUN=seq_along)),
   state=events$value,year=as.character(floor(events$time)))
 longitudinal_sequences(data,subjects['id'],core_hierarchies())
}
core_event_release <- function(events,subjects,method,k=4L) {
 if(method=='lda') return(anonymize_lda(core_sequence(events,subjects),k,max_alignments=200000L))
 input<-event_cohort(events,subjects,time_width=1)
 r<-anonymize_tlkc(input,k,L=2,confidence=.8,theta=.1,max_patterns=100000L,
   knowledge=if(method=='tlkc_relative') 'relative' else 'sequence')
 # Sequence-only TLKC retains binned absolute follow-up times; relative mode
 # uses the original first-event anchor. All input cohorts here begin at zero.
 rows<-data.frame(id=r$events$id,time=r$events$time_lower,value=r$events$event)
 out<-core_sequence(rows,r$subjects)
 out$verification<-r$verification;out$privacy<-r$privacy;out
}
core_progression <- function(x) {
 ordinary<-progression_bounds(x,'state','L','H')
 timed<-progression_bounds(x,'state','L','H',time='year',max_gap=2,
   time_bounds=data.frame(code=as.character(0:15),lower=0:15,upper=1:16))
 c(progression_definite=ordinary['definite'],progression_possible=ordinary['possible'],
   progression_ambiguity=ordinary['ambiguity'],two_year_definite=timed['definite'],
   two_year_possible=timed['possible'],subjects=ordinary['subjects'],events=ordinary['events'],
   empty=ordinary['empty_histories']) |> stats::setNames(c('progression_definite','progression_possible',
     'progression_ambiguity','two_year_definite','two_year_possible','subjects','events','empty'))
}
core_raw_progression <- function(events,subjects,max_gap=Inf) {
 mean(vapply(subjects$id,function(id) {
   d<-events[events$id==id,,drop=FALSE];d<-d[order(d$time),];yes<-FALSE
   if(nrow(d)>1) for(j in 2:nrow(d)) for(i in seq_len(j-1L))
     yes<-yes||(d$value[i]=='L'&&d$value[j]=='H'&&d$time[j]-d$time[i]<=max_gap)
   yes
 },logical(1)))
}
core_register_flex_guard <- function() {
  if('cart_singleton_guard' %in% flexsynth::list_methods()) return(invisible(NULL))
  original<-getFromNamespace('get_method','flexsynth')('cart')
  prepare<-getFromNamespace('prep_predictors','flexsynth')
  flexsynth::register_method('cart_singleton_guard',
    fit=function(y,x,control) {
      x<-prepare(x)
      if(isTRUE(control$proper)) {
        index<-sample.int(length(y),length(y),replace=TRUE)
        y<-y[index];x<-x[index,,drop=FALSE];control$proper<-FALSE
      }
      if(length(unique(y))==1L) return(list(constant=TRUE,value=y[1]))
      list(constant=FALSE,backend=original$fit(y,x,control))
    },
    draw=function(model,x,n,control) {
      if(model$constant) rep(model$value,n) else original$draw(model$backend,x,n,control)
    },needs_predictors=TRUE)
}
core_flex_events <- function(events,subjects,m=5L) {
  core_register_flex_guard()
 d<-events[order(events$id,events$time),,drop=FALSE]
 child<-data.frame(id=d$id,visit=as.integer(ave(seq_len(nrow(d)),d$id,FUN=seq_along)),time=d$time,
   state=factor(d$value,levels=c('L','M','H')))
 parent<-data.frame(id=subjects$id,sensitive=factor(subjects$sensitive))
 fit<-flexsynth::synth_linked(list(patients=parent,events=child),
   structures=list(patients=~id,events=~id/visit),keys=list(patients='id',events=c('id','visit')),
   m=m,method='cart_singleton_guard',tuning=flexsynth::synth_control(proper=TRUE))
 lapply(fit$syn,function(s) {
   e<-data.frame(id=s$events$id,time=s$events$time,value=as.character(s$events$state))
   roster<-data.frame(id=s$patients$id)
   # General synthesized times are analysed on their actual order; neither
   # truncation nor a fallback is used if the declared public domain is violated.
   core_sequence(e,roster)
 })
}
core_numeric_release <- function(x,method,k=4L) {
 if(method=='sts') return(anonymize_trajectories(x,k,'sts')$data)
 if(method=='sdc_mdav') return(anonymize_sdc(x,k,'mdav')$data)
 d<-x$data;d$visit<-as.integer(ave(seq_len(nrow(d)),d$id,FUN=seq_along))
 parts<-split(d,d$id);grid<-parts[[1L]]$time
 if(!all(vapply(parts,function(p) identical(p$time,grid),logical(1)))) stop('Numeric core synthesis requires the same public measurement schedule.')
 # Measurement time is a public deterministic design index, not a variable to
 # synthesize. No original patient values are appended after generation.
 fit<-synthesize_flexsynth(d[c('id','visit','value')],m=5L,tuning=flexsynth::synth_control(proper=TRUE))
 lapply(fit$syn,function(s) {
   if(anyNA(s$visit)||any(s$visit<1|s$visit>length(grid)|s$visit!=floor(s$visit))) stop('Synthetic structural visit outside public schedule.')
   data.frame(id=s$id,time=grid[s$visit],value=s$value)
 })
}
