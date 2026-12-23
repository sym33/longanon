# A finite counterexample and executable evaluator demonstration, not a trial
# proving population risk or overall superiority. Uses no external dependency.
library(longanon)
args<-commandArgs(trailingOnly=TRUE)
dest<-if(length(args)) args[1] else "validation/ten-methods/results"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
set.seed(20261118)
bits<-t(vapply(0:15,function(i) as.integer(intToBits(i))[1:4],integer(4)))
m<-bits[,rep(1:4,16)]
x<-la_data(data.frame(id=rep(paste0("p",1:16),each=64),time=rep(0:63,16),value=as.vector(t(m))))
# Row-level MDAV at each visit. Values tie in groups of eight, so within-visit
# aggregation has exactly zero loss. Keep the same pseudonym across visits.
d<-do.call(rbind,lapply(split(x$data,x$data$time),function(at) {
 point<-la_data(data.frame(id=rep(at$id,each=2),time=rep(0:1,nrow(at)),value=rep(at$value,each=2)))
 # A two-point constant encoding makes native Euclidean MDAV identical to
 # scalar MDAV. Its means are the unchanged binary values; ordering is private.
 fit<-anonymize_trajectories(point,k=2,distance="euclidean")
 stopifnot(all(sort(fit$data$value)==sort(point$data$value)))
 at
}))
release<-getFromNamespace("release","longanon")
rowwise<-release(d,"regular","rowwise_scalar_mdav_fixture",list(scope="per-visit k only"),list(k=2))
vector<-anonymize_trajectories(x,2,"euclidean")
sts<-anonymize_trajectories(x,2,"sts")
methods<-list(rowwise=rowwise,patient_vector_mdav=vector,temporal_sts=sts)
result<-do.call(rbind,lapply(names(methods),function(name) {
 r<-methods[[name]];v<-evaluate_longitudinal(x,r)
 within<-vapply(split(r$data$value,r$data$time),function(v) min(table(v)),integer(1))
 data.frame(method=name,subjects=16,visits=64,minimum_per_visit_multiplicity=min(within),
  minimum_full_history_multiplicity=audit_signatures(r)$minimum_multiplicity,
  mean_curve_rmse=v$metrics$released[v$metrics$metric=="mean_curve_rmse"],
  mean_slope_difference=v$metrics$difference[v$metrics$metric=="mean_subject_slope"])
}))
stopifnot(result$minimum_full_history_multiplicity[1]==1,
 result$minimum_per_visit_multiplicity[1]==8,
 all(result$minimum_full_history_multiplicity[-1]>=2),all(result$mean_curve_rmse==0))
write.csv(result,file.path(dest,"row-versus-history.csv"),row.names=FALSE)
writeLines(c("Finite 16-person, 64-visit counterexample, not population membership evidence.",
 "Rowwise scalar MDAV leaves binary observations unchanged: visit multiplicity 8, whole-history multiplicity 1.",
 "Patient-vector MDAV and STS both enforce full emitted trajectory multiplicity >=2.",
 "Mean curves agree exactly: mean-curve RMSE alone misses the protection difference.",
 "This demonstrates the need for a patient-level contract, NOT the necessity of STS over vector MDAV."),file.path(dest,"scope.txt"))
writeLines(capture.output(sessionInfo()),file.path(dest,"session-info.txt"))
print(result)
