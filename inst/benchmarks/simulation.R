# Reproducible, private simulation benchmark. Synthetic inputs only.
# Run: Rscript inst/benchmarks/simulation.R validation
library(longanon)
args <- commandArgs(trailingOnly=TRUE)
output <- if(length(args)) args[1] else tempdir()
dir.create(output,showWarnings=FALSE,recursive=TRUE)
writeLines("running",file.path(output,"status.txt"))
set.seed(81021)
results <- list(); estimates <- list(); attacks <- list(); runs <- list()
collect <- function(x,methods,scenario,repetition,analyses=list()) {
  for(nm in names(methods)) {
    begin <- proc.time()[["elapsed"]]
    r <- tryCatch(methods[[nm]](x),error=identity)
    elapsed <- proc.time()[["elapsed"]]-begin
    if(inherits(r,"error")) {
      runs[[length(runs)+1L]] <<- data.frame(scenario,repetition,method=nm,
        n=length(unique(x$data$id)),release_subjects=NA_integer_,retention=NA_real_,
        minimum_multiplicity=NA_integer_,elapsed,status="error",message=conditionMessage(r))
      next
    }
    e <- evaluate_release(x,r,analyses)
    results[[length(results)+1L]] <<- cbind(scenario,repetition,method=nm,e$metrics)
    if(nrow(e$analyses)) estimates[[length(estimates)+1L]] <<-
      cbind(scenario,repetition,method=nm,e$analyses)
    n <- length(unique(x$data$id)); nr <- length(unique(r$data$id))
    aggregate <- identical(r$method,"dp_projected_mean")
    minimum <- if(aggregate) NA_integer_ else audit_signatures(r)$minimum_multiplicity
    runs[[length(runs)+1L]] <<- data.frame(scenario,repetition,method=nm,
       n,release_subjects=nr,retention=if(aggregate) NA_real_ else nr/n,
       minimum_multiplicity=minimum,elapsed,status="ok",message="")
    if(!aggregate) {
      a <- audit_subsequence(x,r,knowledge=2,
                            time_tolerance=if(x$type=="regular") 0 else .5,
                            value_tolerance=if(x$type=="events") 0 else 1)
      attacks[[length(attacks)+1L]] <<- data.frame(scenario,repetition,method=nm,
        mean_candidates=mean(a$candidates),
        zero_candidates=mean(a$candidates==0),unique_candidates=mean(a$candidates==1))
    }
  }
}
for(rep in 1:12) {
  n <- 60; tt <- 24
  # Heterogeneous AR(1) trajectories with common signal and patient effects.
  m <- t(replicate(n,as.numeric(arima.sim(list(ar=.7),n=tt,sd=.3))))
  m <- m+matrix(rep(sin((1:tt)/3),each=n),nrow=n)+rnorm(n,sd=.4)
  d <- data.frame(id=rep(1:n,each=tt),time=rep(1:tt,n),value=as.vector(t(m)))
  x <- la_data(d,"regular")
  collect(x,list(k3=function(z) anonymize_curves(z,3),
                 k6=function(z) anonymize_curves(z,6),
                 DP=function(z) dp_mean_curve(z,.8,1e-6,8,6,n,seq_len(tt))),
          "regular_AR1",rep,list(mean=function(d) mean(d$value),
             between_subject_SD=function(d) sd(tapply(d$value,d$id,mean)),
             AR1_forecast_RMSE=function(d) forecast_rmse(d,8)))
  # Regularly clustered visit schedules with jitter but shared sequence length.
  d <- data.frame(id=rep(1:n,each=4),time=rep(c(.2,3.2,7.2,12.2),n)+runif(n*4,-.1,.1),
                  value=rep(c(1,2,3,4),n)+runif(n*4,-.2,.2))
  x <- la_data(d,"irregular")
  collect(x,list(fine=function(z) anonymize_sequences(z,3,.1,.2),
                 coarse=function(z) anonymize_sequences(z,3,1,2)),
          "irregular_shared_visits",rep,
          list(slope=function(d) unname(coef(lm(value~time,d))[2])))
  # Variable record lengths and unsynchronised visits: deliberately challenging.
  d <- do.call(rbind,lapply(1:n,function(i) {
    len <- sample(3:7,1)
    t <- sort(runif(len,0,20))
    data.frame(id=i,time=t,value=sin(t/3)+rnorm(len,sd=.2))
  }))
  x <- la_data(d,"irregular")
  collect(x,list(exact=function(z) anonymize_sequences(z,3,.001,1)),
          "irregular_sparse",rep)
  # Functional irregular data with public observation domain [0,20].
  d <- do.call(rbind,lapply(1:n,function(i) {
    t <- c(0,sort(runif(sample(2:6,1),0,20)),20)
    data.frame(id=i,time=t,value=sin(t/3)+rnorm(length(t),sd=.2))
  }))
  x <- la_data(d,"irregular")
  collect(x,list(interpolate_k3=function(z)
      anonymize_irregular_curves(z,grid=seq(0,20,2),k=3,max_gap=Inf)),
      "irregular_functional",rep,
      list(slope=function(d) mean(vapply(split(d,d$id),function(q)
        unname(coef(lm(value~time,q))[2]),numeric(1)))))
  # Common clinical pathway mixed with rare divergent events.
  labels <- c("admit","therapy","followup","discharge")
  d <- data.frame(id=rep(1:n,each=4),time=rep(c(.2,2.2,5.2,9.2),n)+runif(n*4,-.1,.1),
                  value=rep(labels,n))
  rare <- sample(seq_len(nrow(d)),12)
  d$value[rare] <- paste0("rare",seq_along(rare))
  x <- la_data(d,"events")
  collect(x,list(time_generalised=function(z) anonymize_sequences(z,3,1)),
          "events_rare_paths",rep,
          list(discharge_fraction=function(d) mean(d$value=="discharge")))
  states <- event_states(x,grid=c(1,3,6,10),initial_state="none")
  collect(states,list(RR_eps2=function(z) rr_event_states(z,2,
    categories=c(labels,paste0("rare",1:12),"none"),grid=c(1,3,6,10),public_n=n)),
    "event_states",rep)
}
write.csv(do.call(rbind,results),file.path(output,"metrics.csv"),row.names=FALSE)
write.csv(do.call(rbind,estimates),file.path(output,"analyses.csv"),row.names=FALSE)
write.csv(do.call(rbind,runs),file.path(output,"runs.csv"),row.names=FALSE)
write.csv(do.call(rbind,attacks),file.path(output,"attacks.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output,"sessionInfo.txt"))
writeLines(c(paste("completed",Sys.time()),paste("package",as.character(packageVersion("longanon")))),
           file.path(output,"status.txt"))
archive <- paste0("longanon_",packageVersion("longanon"),".tar.gz")
if(file.exists(archive))
  writeLines(paste(tools::md5sum(archive)),file.path(output,"source-archive-md5.txt"))
cat("Wrote synthetic benchmark evidence to",output,"\n")
