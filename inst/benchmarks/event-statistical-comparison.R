.libPaths(c("tools/vendor/library",.libPaths()))
library(longanon)
args<-commandArgs(trailingOnly=TRUE)
destination<-if(length(args)) args[1] else "validation/event-statistical-comparison/results"
repetitions<-if(length(args)>1) as.integer(args[2]) else 64L
if(dir.exists(destination)&&length(list.files(destination,all.files=TRUE,no..=TRUE))) stop("Refusing evidence overwrite.")
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
stopifnot(requireNamespace("flexsynth",quietly=TRUE),requireNamespace("sdcMicro",quietly=TRUE))
n<-96L;window<-4;k<-4L;m<-5L
h_event<-generalization_hierarchy(data.frame(child=c("X","Y","*"),parent=c("*","*",NA)))
h_time<-generalization_hierarchy(data.frame(child=c(as.character(0:3),"early","late","*"),
  parent=c("early","early","late","late","*","*",NA)))
generator<-function(effect) function(i) {
  counts<-lapply(seq_len(n),function(j) {
    group<-as.integer(j>n/2);count<-rpois(1,.6*exp(effect*group)*window)
    tt<-sort(runif(count,0,window));labels<-sample(c("X","Y"),count,replace=TRUE)
    list(subject=data.frame(id=paste0("p",j),group=group,count=count,exposure=window),
      events=data.frame(id=rep(paste0("p",j),count),position=seq_len(count),time=tt,event=labels,
        sensitive=sample(c("high","ordinary"),count,replace=TRUE,prob=c(.15,.85))))
  })
  # The generic study generator must return a data.frame. Attach only private
  # generated event rows to the independent cohort object.
  out<-do.call(rbind,lapply(counts,`[[`,"subject"));attr(out,"events")<-do.call(rbind,lapply(counts,`[[`,"events"));out
}
counts_from<-function(ids,event_ids,group,exposure=window) data.frame(id=paste0("g",group,"_",ids),
  count=tabulate(match(event_ids,ids),nbins=length(ids)),exposure=exposure,group=group)
transform_counts<-function(d,method) {
  events<-attr(d,"events")
  result<-lapply(0:1,function(g) {
    people<-d$id[d$group==g];e<-events[events$id %in% people,,drop=FALSE]
    if(startsWith(method,"sdc_")) {
      a<-d[d$group==g,"count",drop=FALSE]
      fit<-sdcMicro::microaggregation(a,aggr=k,method=sub("sdc_","",method))
      return(data.frame(id=paste0("g",g,"_r",seq_len(nrow(a))),count=as.matrix(fit$mx)[,1],exposure=window,group=g))
    }
    if(method=="tlkc") {
      # Patient-level marker for this case-perspective method is independently
      # assigned, balanced and unrelated to the public treatment group.
      roster<-data.frame(id=people,sensitive=rep(c("a","b"),length.out=length(people)))
      cohort<-event_cohort(data.frame(id=e$id,time=e$time,value=e$event),roster,1)
      r<-anonymize_tlkc(cohort,k=k,L=2,confidence=.8,theta=.1,max_patterns=10000)
      return(counts_from(r$subjects$id,r$events$id,g))
    }
    seqdata<-data.frame(id=e$id,position=e$position,event=e$event,time_bin=as.character(floor(e$time)),sensitive=e$sensitive)
    cohort<-longitudinal_sequences(seqdata,data.frame(id=people),list(event=h_event,time_bin=h_time),"sensitive")
    if(method %in% c("lda","agglomerative")) r<-anonymize_sequence_clusters(cohort,k=k,method=method,
      high_sensitive=if(method=="agglomerative") "high" else NULL,confidence=.8,max_alignments=50000) else
      r<-anonymize_hybrid_sequences(cohort,k=k,L=2,targets="high",mode=method,max_patterns=10000,max_nodes=1000)
    counts_from(r$subjects$id,r$data$id,g)
  })
  do.call(rbind,result)
}
flex_counts<-function(d,dp=FALSE) {
  e<-attr(d,"events")
  external<-lapply(0:1,function(g) {
    people<-d$id[d$group==g];events<-e[e$id %in% people,c("id","position","time","event")]
    names(events)[names(events)=="position"]<-"visit";events$event<-factor(events$event,levels=c("X","Y"))
    parents<-data.frame(id=people,exposure=window)
    privacy<-if(dp) flexsynth::dp_control(epsilon=2,delta=1e-6,unit="person",max_rows_per_person=8,
      domain="public",bounds=list(time=c(0,4),exposure=c(3.9,4.1)),mechanism="gaussian",bins=8,longitudinal=TRUE) else NULL
    flexsynth::synth_linked(list(patients=parents,events=events),
      structures=list(patients=~id,events=~id/visit),keys=list(patients="id",events=c("id","visit")),
      m=m,privacy=privacy,tuning=flexsynth::synth_control(proper=TRUE))
  })
  draws<-lapply(seq_len(m),function(j) do.call(rbind,lapply(0:1,function(g) {
    tables<-external[[g+1]]$syn[[j]]
    counts_from(tables$patients$id,tables$events$id,g)
  })))
  fits<-lapply(draws,analyse_event_rates)
  estimate<-mean(vapply(fits,function(f) f["estimate"],numeric(1)))
  if(dp) return(c(estimate=estimate,se=NA_real_,lower=NA_real_,upper=NA_real_,p_value=NA_real_))
  synthetic_n<-mean(vapply(draws,nrow,integer(1)))
  variance<-mean(vapply(fits,function(f) f["se"]^2,numeric(1)))*(synthetic_n/n)*(1+(n/synthetic_n+1)/m)
  se<-sqrt(variance);width<-qnorm(.975)*se
  c(estimate=estimate,se=se,lower=estimate-width,upper=estimate+width,p_value=2*pnorm(-abs(estimate/se)))
}
methods<-list(sdc_mdav_counts=function(d) transform_counts(d,"sdc_mdav"),
  tlkc_seq=function(d) transform_counts(d,"tlkc"),
  lda_alignment=function(d) transform_counts(d,"lda"),
  agglomerative_alignment=function(d) transform_counts(d,"agglomerative"),
  halt_variant=function(d) transform_counts(d,"halt"),fcla_variant=function(d) transform_counts(d,"fcla"),
  flex_linked_standard=function(d) flex_counts(d,FALSE),flex_linked_dp=function(d) flex_counts(d,TRUE))
summary<-list();pairs<-list()
for(effect in c(0,log(1.5))) {
  name<-if(effect==0) "null" else "alternative"
  result<-compare_statistical_analyses(generator(effect),methods,analyse_event_rates,truth=effect,
    repetitions=repetitions,seed=20261127L+as.integer(effect!=0))
  saveRDS(result,file.path(destination,paste0(name,".rds")))
  write.csv(result$runs,file.path(destination,paste0(name,"-runs.csv")),row.names=FALSE)
  write.csv(result$estimates,file.path(destination,paste0(name,"-estimates.csv")),row.names=FALSE)
  for(ref in c("original","sdc_mdav_counts","flex_linked_standard","flex_linked_dp")) {
    reference<-result$estimates[result$estimates$method==ref,]
    for(nm in setdiff(names(methods),ref)) {
      paired<-merge(result$estimates[result$estimates$method==nm,],reference,by="cohort",suffixes=c("","_reference"))
      delta<-(paired$estimate-effect)^2-(paired$estimate_reference-effect)^2
      valid<-is.finite(delta);nn<-sum(valid);avg<-if(nn) mean(delta[valid]) else NA_real_
      se<-if(nn>1) sd(delta[valid])/sqrt(nn) else NA_real_
      pairs[[length(pairs)+1L]]<-data.frame(scenario=name,method=nm,reference=ref,paired=nn,
        attempted=repetitions,mse_difference=avg,mcse=se,
        lower=if(nn>1) avg-qt(.975,nn-1)*se else NA_real_,upper=if(nn>1) avg+qt(.975,nn-1)*se else NA_real_)
    }
  }
  summary[[name]]<-cbind(scenario=name,result$summary);message("Completed event ",name)
}
write.csv(do.call(rbind,summary),file.path(destination,"summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,pairs),file.path(destination,"paired-mse.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(destination,"session-info.txt"))
