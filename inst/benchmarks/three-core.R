# Run from project root: Rscript inst/benchmarks/three-core.R FRESH_DIR REPS [public|simulation|all]
.libPaths(c('tools/vendor/development-0.7.0-final','tools/vendor/development-0.7.0-library','tools/vendor/library',.libPaths()))
library(longanon)
source('inst/core/workflows.R');source('inst/core/public-data.R')
a<-commandArgs(trailingOnly=TRUE);destination<-if(length(a)) a[1] else 'validation/three-core/results'
reps<-if(length(a)>1) as.integer(a[2]) else 64L;mode<-if(length(a)>2) a[3] else 'all'
stopifnot(mode %in% c('all','public','simulation'),reps>=2)
if(dir.exists(destination)&&length(list.files(destination,all.files=TRUE,no..=TRUE))) stop('Refusing evidence overwrite.')
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
logs<-list();public<-list();event_rows<-list()
record<-function(dataset,method,code) {
 warnings<-character();start<-proc.time()[3]
 out<-tryCatch(withCallingHandlers(force(code),warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
 failed<-inherits(out,'error')
 logs[[length(logs)+1L]]<<-data.frame(dataset=dataset,method=method,status=if(failed) 'error' else if(length(warnings)) 'warning' else 'ok',
  message=if(failed) conditionMessage(out) else paste(unique(warnings),collapse='; '),elapsed=unname(proc.time()[3]-start))
 if(failed) NULL else out
}
if(mode %in% c('all','public')) {
 set.seed(20261130)
 cases<-core_public_data()
 for(name in names(cases)) write.csv(cases[[name]]$raw,file.path(destination,paste0(name,'-public-raw.csv')),row.names=FALSE)
 for(name in c('Orthodont','Indometh')) for(method in c('original','sts','sdc_mdav','flex_standard')) {
  x<-cases[[name]]$numeric
  out<-record(name,method,{
   data<-if(method=='original') x$data else core_numeric_release(x,method,cases[[name]]$k)
   if(is.data.frame(data)) trajectory_summary(data) else Reduce('+',lapply(data,trajectory_summary))/length(data)
  })
  if(!is.null(out)) public[[length(public)+1L]]<-data.frame(dataset=name,method=method,metric=names(out),value=unname(out))
 }
 p<-cases$pbcseq
 for(method in c('original','lda','tlkc_sequence','tlkc_relative','flex_standard')) {
  out<-record('pbcseq',method,{
   x<-if(method=='original') core_sequence(p$events,p$subjects) else if(method=='flex_standard')
     core_flex_events(p$events,p$subjects) else core_event_release(p$events,p$subjects,method,p$k)
   if(method=='flex_standard') Reduce('+',lapply(x,core_progression))/length(x) else core_progression(x)
  })
  if(!is.null(out)) public[[length(public)+1L]]<-data.frame(dataset='pbcseq',method=method,metric=names(out),value=unname(out))
  message('Public pbcseq: ',method)
 }
 public[[length(public)+1L]]<-data.frame(dataset='pbcseq',method='raw_reference',
  metric=c('exact_ordered_progression','exact_two_year_progression','excluded_rows','subjects'),
  value=c(core_raw_progression(p$events,p$subjects),core_raw_progression(p$events,p$subjects,2),p$excluded_measurements,nrow(p$subjects)))
 write.csv(do.call(rbind,public),file.path(destination,'public-metrics.csv'),row.names=FALSE)
 write.csv(do.call(rbind,logs),file.path(destination,'public-runs.csv'),row.names=FALSE)
}
if(mode %in% c('all','simulation')) {
 n<-96L;grid<-seq(0,1,length.out=6);tau<-.4;sigma<-.2
 truth<-tau^2+sigma^2/sum((grid-mean(grid))^2)
 generator<-function(i) {
  intercept<-rnorm(n,0,1.2);slope<-rnorm(n,.2,tau)
  data.frame(id=rep(paste0('p',seq_len(n)),each=6),time=rep(grid,n),
    value=rep(intercept,each=6)+rep(slope,each=6)*rep(grid,n)+rnorm(n*6,0,sigma))
 }
 variance_analysis<-function(d) {
  z<-trajectory_summary(d);v<-unname(z['slope_variance']);df<-unname(z['subjects'])-1
  c(estimate=v,se=v*sqrt(2/df),lower=df*v/qchisq(.975,df),upper=df*v/qchisq(.025,df),p_value=NA_real_)
 }
 methods<-list(sts=function(d) core_numeric_release(la_data(d,'regular'),'sts'),
  sdc_mdav=function(d) core_numeric_release(la_data(d,'regular'),'sdc_mdav'),
  flex_standard=function(d) {
   draws<-core_numeric_release(la_data(d,'regular'),'flex_standard')
   estimates<-vapply(draws,function(s) variance_analysis(s)['estimate'],numeric(1))
   c(estimate=mean(estimates),se=NA_real_,lower=NA_real_,upper=NA_real_,p_value=NA_real_)
  })
 numeric<-compare_statistical_analyses(generator,methods,variance_analysis,truth,repetitions=reps,seed=20261201L)
 saveRDS(numeric,file.path(destination,'numeric-variance.rds'))
 for(part in c('summary','runs','estimates')) write.csv(numeric[[part]],file.path(destination,paste0('numeric-',part,'.csv')),row.names=FALSE)
 message('Numeric variance study completed')
 # Independent event scenarios, each with ceiling(reps/2) cohorts. All original
 # histories include both endpoints unless the entire patient is event-free.
 event_reps<-max(2L,as.integer(ceiling(reps/2)))
 rate1<-.35;rate2<-.4;horizon<-5;empty_probability<-.1
 population_truth<-(1-empty_probability)*(1-(rate2*exp(-rate1*horizon)-rate1*exp(-rate2*horizon))/(rate2-rate1))
 for(scenario in c('dense','sparse')) for(i in seq_len(event_reps)) {
  set.seed(20261202L+10000L*as.integer(scenario=='sparse')+i)
  subjects<-data.frame(id=paste0('p',seq_len(n)),sensitive=sample(c('a','b'),n,replace=TRUE))
  rows<-lapply(subjects$id,function(id) {
   if(runif(1)<empty_probability) return(data.frame(id=character(),time=numeric(),value=character()))
   first<-rexp(1,rate1);second<-first+rexp(1,rate2)
   intensity<-if(scenario=='dense') 1.5 else .5
   t<-c(0,sort(runif(rpois(1,intensity*horizon),0,horizon)),horizon)
   data.frame(id=id,time=t,value=ifelse(t<first,'L',ifelse(t<second,'M','H')))
  })
  events<-do.call(rbind,rows)
  reference<-core_raw_progression(events,subjects);timed_reference<-core_raw_progression(events,subjects,2)
  for(method in c('original','lda','tlkc_sequence','tlkc_relative','flex_standard')) {
   # Dedicated method substream seed; generation never depends on method work.
   set.seed(20270000L+10000L*as.integer(scenario=='sparse')+i*100L+match(method,c('original','lda','tlkc_sequence','tlkc_relative','flex_standard')))
   out<-record(paste(scenario,i,sep='-'),method,{
    x<-if(method=='original') core_sequence(events,subjects) else if(method=='flex_standard') core_flex_events(events,subjects) else core_event_release(events,subjects,method)
    if(method=='flex_standard') Reduce('+',lapply(x,core_progression))/length(x) else core_progression(x)
   })
   event_rows[[length(event_rows)+1L]]<-data.frame(scenario=scenario,cohort=i,method=method,
    reference=reference,two_year_reference=timed_reference,population_truth=population_truth,
    progression_definite=if(is.null(out)) NA_real_ else unname(out['progression_definite']),
    progression_possible=if(is.null(out)) NA_real_ else unname(out['progression_possible']),
    ambiguity=if(is.null(out)) NA_real_ else unname(out['progression_ambiguity']),
    two_year_definite=if(is.null(out)) NA_real_ else unname(out['two_year_definite']),
    two_year_possible=if(is.null(out)) NA_real_ else unname(out['two_year_possible']),
    retained_events=if(is.null(out)) NA_real_ else unname(out['events'])/nrow(events),
    subjects=if(is.null(out)) NA_real_ else unname(out['subjects']))
  }
  write.csv(do.call(rbind,event_rows),file.path(destination,'event-estimates.csv'),row.names=FALSE)
  write.csv(do.call(rbind,logs),file.path(destination,'event-runs.csv'),row.names=FALSE)
  message('Event ',scenario,' ',i,'/',event_reps)
 }
}
capture.output(sessionInfo(),file=file.path(destination,'session-info.txt'))
writeLines(c(paste('Requested numeric cohorts:',reps),'Public examples are descriptive, not population-truth simulations.',
 'Event bounds describe retained histories; they do not certify recovery of deleted original events.',
 'No equal-risk ranking of LDA full-history and TLKC partial-knowledge models; standard synthesis is unprotected.'),file.path(destination,'scope.txt'))
