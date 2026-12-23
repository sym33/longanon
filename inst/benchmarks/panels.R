# Joint-channel validation and an explicitly UNPROTECTED pairing counterexample.
library(longanon)
args <- commandArgs(trailingOnly=TRUE)
output <- if(length(args)) args[1] else tempdir()
dir.create(output,recursive=TRUE,showWarnings=FALSE)
writeLines("running",file.path(output,"panels-status.txt"))
set.seed(71106)
n <- 40; tt <- 24
produce <- function(i) {
  driver <- t(replicate(n,as.numeric(stats::arima.sim(list(ar=.6),n=tt+1))))
  response <- .8*driver[,seq_len(tt)]+matrix(stats::rnorm(n*tt,sd=.35),nrow=n)
  la_panel(data.frame(id=rep(seq_len(n),each=tt),time=rep(seq_len(tt),n),
    driver=as.vector(t(driver[,seq.int(2L,tt+1L)])),response=as.vector(t(response))),
    c("driver","response"))
}
unprotected_pairing_control <- function(x) {
  # This is NOT an anonymiser: it deliberately retains raw channel ensembles
  # and changes their pairing. Never publish it as protected private data.
  r <- anonymize_panel(x,3)
  r$data <- x$data
  response <- matrix(r$data$response,nrow=n,byrow=TRUE)
  r$data$response <- as.vector(t(response[c(seq.int(2L,n),1L),,drop=FALSE]))
  r$data$id <- rep(paste0("control",seq_len(n)),each=tt)
  r$method <- "UNPROTECTED_pairing_control"
  r$privacy <- list(scope="UNPROTECTED diagnostic counterexample, no anonymity claim")
  r$parameters <- list()
  r
}
transfer <- function(d) {
  parts <- split(d,d$id)
  if(length(parts)<2L) stop("Patient-level coupling cannot be assessed from one aggregate profile.")
  mean(vapply(parts,function(z) {
    x <- utils::head(z$driver,-1L); y <- utils::tail(z$response,-1L)
    sum((x-mean(x))*(y-mean(y)))/sum((x-mean(x))^2)
  },numeric(1)))
}
study <- study_methods(produce,list(joint_k3=function(x) anonymize_panel(x,3),
  UNPROTECTED_pairing_control=unprotected_pairing_control),
  list(patient_transfer=transfer),truth=c(patient_transfer=.8),repetitions=100)
write.csv(study$summary,file.path(output,"panels-summary.csv"),row.names=FALSE)
write.csv(study$estimates,file.path(output,"panels-estimates.csv"),row.names=FALSE)
write.csv(study$runs,file.path(output,"panels-runs.csv"),row.names=FALSE)
x <- produce(101)
b <- benchmark_methods(x,list(joint_k3=function(z) anonymize_panel(z,3),
  DP_joint_mean=function(z) dp_mean_panel(z,.8,1e-6,10,3,n,seq_len(tt)),
  UNPROTECTED_pairing_control=unprotected_pairing_control),
  lags=-2:2,analyses=list(driver_mean=function(d) mean(d$driver),patient_transfer=transfer))
write.csv(b$runs,file.path(output,"panels-benchmark-runs.csv"),row.names=FALSE)
write.csv(b$metrics,file.path(output,"panels-channel-metrics.csv"),row.names=FALSE)
write.csv(b$cross_correlations,file.path(output,"panels-cross-correlations.csv"),row.names=FALSE)
write.csv(b$mean_curve_correlations,file.path(output,"panels-mean-curve-correlations.csv"),row.names=FALSE)
write.csv(b$analyses,file.path(output,"panels-analyses.csv"),row.names=FALSE)
writeLines(c("Positive lag h compares driver(t) with response(t+h) within a patient.",
 "Population response(t+1) = .8 * driver(t) + independent Gaussian noise.",
 "The pairing control preserves every marginal channel trajectory but changes which patients are paired.",
 "The control is deliberately unprotected and is not a candidate release mechanism.",
 "Patient-level coupling is not estimated from the DP aggregate; that callback fails explicitly.",
 "Panel microaggregation repeats whole joint profiles. One DP budget applies to the jointly clipped coefficient vector."),
 file.path(output,"panels-scope.txt"))
writeLines(capture.output(sessionInfo()),file.path(output,"panels-sessionInfo.txt"))
writeLines("completed",file.path(output,"panels-status.txt"))
print(study$summary)
