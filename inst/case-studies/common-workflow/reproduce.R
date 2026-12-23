# Run with installed longanon: Rscript reproduce.R --output NEW_DIRECTORY
library(longanon)
args<-commandArgs(TRUE)
if(length(args)!=2L||args[1L]!='--output')stop('Use --output NEW_DIRECTORY.')
output<-args[2L];if(file.exists(output))stop('Choose a new output directory.')
dir.create(output,recursive=TRUE)
tasks<-list(longitudinal_task('mean','mean',variable='signal1'),
 longitudinal_task('slope','slope',variable='signal1'),
 longitudinal_task('change','change',variable='signal1',baseline=c(0,.5),window=c(.5,1.01)))
regular_queries<-list(
 longitudinal_task('change','change_mean',variable='value',baseline=c(0,.5),window=c(.5,1.01)),
 longitudinal_task('change','change_sd',variable='value',baseline=c(0,.5),window=c(.5,1.01),options=list(summary='sd')),
 longitudinal_task('change','change_positive',variable='value',baseline=c(0,.5),window=c(.5,1.01),options=list(summary='fraction_above',threshold=0)),
 longitudinal_task('slope','slope_mean',variable='value'))
designs<-list(
 regular=longitudinal_design('regular',points=24,missing=0,replicates=0,empty_units=0),
 irregular=longitudinal_design('irregular',nodes=32,visit_rate=10,informative_visits=.8,
  dropout=.15,missing=.08,replicates=.1,batch=.3,empty_units=.05))
runs<-answers<-list()
for(domain in names(designs))for(cohort in 1:6) {
 seed<-if(domain=='regular')830000L+cohort else 840000L+cohort
 source<-simulate_longitudinal(designs[[domain]],n=96,seed=seed)$data
 if(domain=='regular') {
  m<-source$measurements
  m<-m[m$variable=='signal1'&m$status=='observed',]
  owner<-source$episodes$id[match(m$episode_id,source$episodes$episode_id)]
  input<-la_data(data.frame(id=owner,time=m$time,value=m$value),'regular')
  raw<-split(input$data,input$data$id)
  changes<-vapply(raw,function(d)mean(d$value[d$time>=.5])-mean(d$value[d$time<.5]),numeric(1))
  slopes<-vapply(raw,function(d) {
   dt<-d$time-mean(d$time);sum(dt*(d$value-mean(d$value)))/sum(dt^2)
  },numeric(1))
  reference<-c(change_mean=mean(changes),change_sd=sd(changes),
   change_positive=mean(changes>0),slope_mean=mean(slopes))
  queries<-regular_queries
  configurations<-expand.grid(method=c('euclidean','sts'),k=c(4L,8L),stringsAsFactors=FALSE)
 } else {
  input<-source
  control<-evaluate_longitudinal_tasks(source,tasks=tasks)
  reference<-setNames(control$reference,control$task)
  queries<-tasks
  configurations<-expand.grid(features=c('summary','temporal'),k=c(4L,8L),stringsAsFactors=FALSE)
 }
 for(i in seq_len(nrow(configurations))) {
  configuration<-configurations[i,]
  name<-if(domain=='regular')configuration$method else configuration$features
  id<-paste(domain,cohort,name,configuration$k,sep='/')
  row<-data.frame(run=id,domain=domain,cohort=cohort,source_seed=seed,
   configuration=name,k=configuration$k,status='not_executed',message='')
  result<-tryCatch({
   set.seed(850000L+100L*match(domain,names(designs))+10L*cohort+i)
   if(domain=='regular') {
    product<-anonymize(input,type=domain,method=name,k=configuration$k)
   } else {
    product<-anonymize(input,type=domain,method='farthest',k=configuration$k,
     confidence=1,tasks=tasks,control=list(features=name,feature_window=c(0,1)))
   }
   z<-analyse_anon(product,queries)
   stopifnot(z$protection$units==96,z$protection$achieved_support>=configuration$k)
   a<-z$answers;a$reference<-unname(reference[a$query])
   a$absolute_error<-abs(a$estimate-a$reference)
   a$source_enclosed<-ifelse(is.finite(a$lower)&is.finite(a$upper),
    a$lower<=a$reference+1e-12&a$upper>=a$reference-1e-12,NA)
   if(domain=='irregular')stopifnot(all(a$source_enclosed))
   if(domain=='regular') {
    # An independent calculation from the released rows checks the adapter.
    b<-split(product$data,product$data$id)
    v<-vapply(b,function(d)mean(d$value[d$time>=.5])-mean(d$value[d$time<.5]),numeric(1))
    expected<-c(mean(v),sd(v),mean(v>0))
    stopifnot(max(abs(a$estimate[1:3]-expected))<1e-12)
   }
   list(profile=z$protection,answers=a)
  },error=function(e)e)
  if(inherits(result,'error')) {row$status<-'error';row$message<-conditionMessage(result)} else {
   row$status<-'verified'
   row<-cbind(row,result$profile)
   a<-result$answers
   a$run<-id;a$domain<-domain;a$cohort<-cohort;a$configuration<-name;a$k<-configuration$k
   answers[[length(answers)+1L]]<-a
  }
  runs[[length(runs)+1L]]<-row
 }
}
# Union columns retains failed configurations with missing observed coordinates.
columns<-unique(unlist(lapply(runs,names)))
runs<-do.call(rbind,lapply(runs,function(x) {
 for(n in setdiff(columns,names(x)))x[[n]]<-NA
 x[columns]
}))
answers<-do.call(rbind,answers)
write.csv(runs,file.path(output,'runs.csv'),row.names=FALSE)
write.csv(answers,file.path(output,'answers.csv'),row.names=FALSE)
summary<-do.call(rbind,lapply(split(answers,list(answers$domain,answers$configuration,
 answers$k,answers$query),drop=TRUE),function(x) {
 valid_width<-is.finite(x$width);valid_error<-is.finite(x$absolute_error)
 data.frame(domain=x$domain[1],configuration=x$configuration[1],k=x$k[1],query=x$query[1],
  cohorts=nrow(x),mean_width=if(any(valid_width))mean(x$width[valid_width]) else NA_real_,
  mean_absolute_error=if(any(valid_error))mean(x$absolute_error[valid_error]) else NA_real_,
  source_enclosed=if(any(valid_width))all(x$source_enclosed[valid_width]) else NA,
  eligible_units_min=min(x$eligible_units),eligible_units_max=max(x$eligible_units))
}))
write.csv(summary,file.path(output,'summary.csv'),row.names=FALSE)
saveRDS(list(designs=designs,tasks=tasks,regular_queries=regular_queries,seeds=c(830001:830006,840001:840006),
 n=96,repetitions=6,package=as.character(packageVersion('longanon'))),file.path(output,'design.rds'))
writeLines(capture.output(sessionInfo()),file.path(output,'session-info.txt'))
print(table(runs$domain,runs$status));print(summary,row.names=FALSE)
if(any(runs$status!='verified'))stop('Retained unsuccessful configurations in runs.csv.')
