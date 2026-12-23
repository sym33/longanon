# Independent censoring simulation with known population survival and RMST.
library(longanon)
args <- commandArgs(trailingOnly=TRUE)
output <- if(length(args)) args[1] else tempdir()
dir.create(output,recursive=TRUE,showWarnings=FALSE)
if(!requireNamespace("survival",quietly=TRUE)) stop("Install survival for endpoint validation.")
writeLines("running",file.path(output,"endpoints-status.txt"))
set.seed(93062)
n <- 60; rate <- .2; tau <- 4
produce <- function(i) {
  failure <- rexp(n,rate)
  censor <- pmin(rexp(n,.05),6)
  endpoint_history(data.frame(id=seq_len(n),time=pmin(failure,censor),status=failure<=censor))
}
study <- study_methods(produce,
  list(k3=function(x) anonymize_event_times(x,3),
       k10=function(x) anonymize_event_times(x,10)),
  list(rmst=function(d) km_rmst(d,tau),
       survival=function(d) km_curve(d,tau)$survival),
  truth=c(rmst=-expm1(-rate*tau)/rate,survival=exp(-rate*tau)),
  repetitions=150,releases=1)
write.csv(study$summary,file.path(output,"endpoints-summary.csv"),row.names=FALSE)
write.csv(study$estimates,file.path(output,"endpoints-estimates.csv"),row.names=FALSE)
write.csv(study$runs,file.path(output,"endpoints-runs.csv"),row.names=FALSE)
# Public first-event example retaining each subject's recorded event/censor flag.
d <- survival::bladder
first <- d[d$enum==1,c("id","stop","event")]
x <- endpoint_history(first,id="id",time="stop",status="event")
r <- anonymize_event_times(x,3)
public <- evaluate_release(x,r,list(rmst_20=function(d) km_rmst(d,20),
  survival_20=function(d) km_curve(d,20)$survival))
write.csv(public$analyses,file.path(output,"endpoints-public-analyses.csv"),row.names=FALSE)
exact <- evaluate_endpoints(x,r,tau=20)
write.csv(exact$metrics,file.path(output,"endpoints-public-metrics.csv"),row.names=FALSE)
write.csv(exact$curves,file.path(output,"endpoints-public-exact-curves.csv"),row.names=FALSE)
grid <- 0:20
write.csv(data.frame(time=grid,original=km_curve(x,grid)$survival,
                    released=km_curve(r,grid)$survival),
          file.path(output,"endpoints-public-curves.csv"),row.names=FALSE)
writeLines(c("First recorded outcome per subject from survival::bladder (enum == 1).",
 "Status zero includes nonrecurrence outcomes/death. Treated as right-censored for this working KM example.",
 "Independent/noninformative censoring is an assumption, not established by this dataset or preserved by the anonymiser.",
 "This is not a competing-risk cumulative incidence analysis, a treatment comparison, or clinical guidance.",
 "Simulation truth assumes exponential failure rate .2, independent exponential censoring .05, administrative censoring at 6.",
 "RMST horizon 4 is fixed. Only point estimators are studied here; no coverage claim is made for KM/RMST."),
 file.path(output,"endpoints-scope.txt"))
writeLines(capture.output(sessionInfo()),file.path(output,"endpoints-sessionInfo.txt"))
writeLines("completed",file.path(output,"endpoints-status.txt"))
print(study$summary)
print(public$analyses)
