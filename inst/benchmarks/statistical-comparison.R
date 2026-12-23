# Run from project root; arguments: fresh result directory, independent cohorts.
# All data and published seeds in this script are SYNTHETIC simulation inputs.
.libPaths(c("tools/vendor/library",.libPaths()))
library(longanon)
args<-commandArgs(trailingOnly=TRUE)
destination<-if(length(args)) args[1] else "validation/statistical-comparison/results"
repetitions<-if(length(args)>1) as.integer(args[2]) else 64L
if(dir.exists(destination)&&length(list.files(destination,all.files=TRUE,no..=TRUE)))
  stop("Refusing to overwrite previous evidence.")
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
required<-c("nlme","sdcMicro","flexsynth")
stopifnot(all(vapply(required,requireNamespace,logical(1),quietly=TRUE)))
grid<-seq(0,1,length.out=6); n<-96L; k<-4L; m<-5L

generate_cohort<-function(type,effect) function(i) {
  data<-lapply(seq_len(n),function(j) {
    group<-as.integer(j>n/2); count<-if(type=="regular") 6L else sample(5:8,1)
    tt<-if(type=="regular") grid else c(0,sort(runif(count-2)),1)
    # Symmetric bounded random effects preserve the stated conditional mean and
    # lie inside predeclared DP ranges. LMM inference remains an evaluated model.
    a<-runif(1,-.6,.6); b<-runif(1,-.4,.4)
    value<-.5+a+(.2+b+effect*group)*tt+runif(count,-.25,.25)
    data.frame(id=paste0("p",j),visit=seq_along(tt),time=tt,value=value,group=group)
  })
  do.call(rbind,data)
}

transform_arm<-function(d,method) {
  arms<-lapply(0:1,function(g) {
    arm<-d[d$group==g,]
    x<-la_data(arm,"irregular")
    # All methods on numeric patient vectors use the same explicit raster.
    if(method %in% c("native_euclidean","native_sts","native_vmdav","sdc_mdav","sdc_rmd","sdc_pppca")) {
      x<-interpolate_curves(x,grid,max_gap=1)
      r<-if(startsWith(method,"sdc_")) anonymize_sdc(x,k,sub("sdc_","",method)) else
        if(method=="native_vmdav") anonymize_vmdav(x,k) else anonymize_trajectories(x,k,if(method=="native_sts") "sts" else "euclidean")
    } else if(method=="date_shift") r<-shift_timelines(x,width=.15) else
      r<-shift_timelines(x,width=.15,window=c(0,1))
    out<-r$data;out$id<-paste0("g",g,"_",out$id);out$group<-g;out
  })
  do.call(rbind,arms)
}

flex_arm<-function(d,dp=FALSE) {
  # group is public in this comparison. Disjoint public strata are modelled
  # separately; the add/remove DP budget is epsilon=2 per affected person.
  cohorts<-lapply(0:1,function(g) {
    arm<-d[d$group==g,c("id","visit","time","value")]
    privacy<-if(dp) flexsynth::dp_control(epsilon=2,delta=1e-6,unit="person",
      max_rows_per_person=8,mechanism="gaussian",domain="public",
      bounds=list(time=c(0,1),value=c(-2,3)),bins=8) else NULL
    synthesize_flexsynth(arm,m=m,privacy=privacy,
      tuning=flexsynth::synth_control(proper=TRUE,count_model="marginal"))
  })
  sets<-lapply(seq_len(m),function(j) do.call(rbind,lapply(seq_along(cohorts),function(g) {
    z<-cohorts[[g]]$syn[[j]];z$id<-paste0("g",g-1L,"_",z$id);z$group<-g-1L;z
  })))
  fits<-lapply(sets,analyse_trajectory_effect,model=analysis_model)
  estimate<-mean(vapply(fits,function(z) z["estimate"],numeric(1)))
  if(dp) return(c(estimate=estimate,se=NA_real_,lower=NA_real_,upper=NA_real_,p_value=NA_real_))
  # Published proper simple-synthesis rule, evaluated using PERSON counts.
  # No external result is forged to persuade a row-based helper to use patients.
  synthetic_n<-mean(vapply(sets,function(z) length(unique(z$id)),integer(1)))
  vbar<-mean(vapply(fits,function(z) z["se"]^2,numeric(1)))
  variance<-vbar*(synthetic_n/n)*(1+(n/synthetic_n+1)/m)
  se<-sqrt(variance); width<-qnorm(.975)*se
  c(estimate=estimate,se=se,lower=estimate-width,
    upper=estimate+width,p_value=2*pnorm(-abs(estimate/se)))
}

methods<-list(native_mdav=function(d) transform_arm(d,"native_euclidean"),
  native_sts=function(d) transform_arm(d,"native_sts"),
  native_vmdav=function(d) transform_arm(d,"native_vmdav"),
  sdc_mdav=function(d) transform_arm(d,"sdc_mdav"),
  sdc_rmd=function(d) transform_arm(d,"sdc_rmd"),
  sdc_pppca=function(d) transform_arm(d,"sdc_pppca"),
  date_shift=function(d) transform_arm(d,"date_shift"),
  sant=function(d) transform_arm(d,"sant"),
  flex_standard=function(d) flex_arm(d,FALSE),flex_dp=function(d) flex_arm(d,TRUE))
summaries<-list();pairs<-list()
for(analysis_model in c("mixed","cluster_lm")) for(type in c("regular","irregular")) for(effect in c(0,.4)) {
  base_label<-paste(type,if(effect==0) "null" else "alternative",sep="-")
  label<-paste(analysis_model,base_label,sep="-")
  result<-compare_statistical_analyses(generate_cohort(type,effect),methods,
    function(d) analyse_trajectory_effect(d,model=analysis_model),truth=effect,
    repetitions=repetitions,seed=20261118L+match(base_label,c("regular-null","regular-alternative","irregular-null","irregular-alternative")))
  saveRDS(result,file.path(destination,paste0(label,".rds")))
  write.csv(result$estimates,file.path(destination,paste0(label,"-estimates.csv")),row.names=FALSE)
  write.csv(result$runs,file.path(destination,paste0(label,"-runs.csv")),row.names=FALSE)
  summaries[[label]]<-cbind(scenario=label,result$summary)
  for(reference_method in c("original","sdc_mdav","sdc_rmd","sdc_pppca","flex_standard","flex_dp")) {
    reference<-result$estimates[result$estimates$method==reference_method,]
    for(nm in setdiff(names(methods),reference_method)) {
      d<-merge(result$estimates[result$estimates$method==nm,],reference,by="cohort",suffixes=c("","_reference"))
      delta<-(d$estimate-effect)^2-(d$estimate_reference-effect)^2
      valid<-is.finite(delta); nn<-sum(valid); avg<-if(nn) mean(delta[valid]) else NA_real_
      se<-if(nn>1) sd(delta[valid])/sqrt(nn) else NA_real_
      pairs[[length(pairs)+1L]]<-data.frame(scenario=label,method=nm,reference=reference_method,paired=nn,
        attempted=repetitions,mse_difference=avg,mcse=se,
        lower=if(nn>1) avg-qt(.975,nn-1)*se else NA_real_,upper=if(nn>1) avg+qt(.975,nn-1)*se else NA_real_)
    }
  }
  message("Completed ",label)
}
write.csv(do.call(rbind,summaries),file.path(destination,"summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,pairs),file.path(destination,"paired-mse.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(destination,"session-info.txt"))
writeLines(c(paste("Independent cohorts per scenario:",repetitions),"n=96, k=4, synthetic draws=5; same cohort streams reused across the two analyses, not extra independent cohorts",
  "Primary: treatment-by-time fixed effect from random-intercept/slope REML mixed model; secondary same contrast via patient-cluster CR1 linear model.",
  "Truth: 0 or 0.4. Bounded symmetric random effects/noise; complete observed support.",
  "sdc/native numeric routes share explicit six-point linear interpolation; treatment strata are public.",
  "Standard synthesis: published proper synthpop pooling formula evaluated on independent patient counts; assumption checked empirically, not asserted.",
  "DP synthesis: external person add/remove epsilon=2 delta=1e-6 public domain, cap=8; intervals/tests unsupported, explicitly missing.",
  "Naive intervals on transformed microdata are evaluated for miscalibration, not endorsed.",
  "Privacy models differ; this is no equal-risk dominance ranking; no clinical data used."),file.path(destination,"settings.txt"))
