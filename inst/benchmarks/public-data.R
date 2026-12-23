# Real published teaching datasets, loaded from installed recommended packages.
# No rows are redistributed by this script. All audits remain private in real use.
library(longanon)
args <- commandArgs(trailingOnly=TRUE)
output <- if(length(args)) args[1] else tempdir()
dir.create(output,recursive=TRUE,showWarnings=FALSE)
if(!requireNamespace("nlme",quietly=TRUE)||!requireNamespace("survival",quietly=TRUE))
  stop("Install the suggested nlme and survival packages for this benchmark.")
writeLines("running",file.path(output,"public-data-status.txt"))
metrics <- list(); analyses <- list(); scope <- character()
collect <- function(x,r,name,callbacks=list()) {
  e <- evaluate_release(x,r,callbacks)
  metrics[[length(metrics)+1L]] <<- cbind(dataset=name,e$metrics)
  if(nrow(e$analyses)) analyses[[length(analyses)+1L]] <<- cbind(dataset=name,e$analyses)
}
# Balanced clinical measurements, ages in years, distance in millimetres.
d <- as.data.frame(nlme::Orthodont)
x <- la_data(d,"regular",id="Subject",time="age",value="distance")
mixed_slope <- function(d) {
  fit <- nlme::lme(value~time,random=~1|id,data=d)
  unname(nlme::fixef(fit)["time"])
}
collect(x,anonymize_curves(x,3),"Orthodont",list(
  subject_slope=function(d) unname(subject_slope_estimate(d)["estimate"]),
  random_intercept_model_slope=mixed_slope))
scope <- c(scope,"Orthodont: published dental-growth dataset; sex deliberately omitted from this univariate slope example.")
# Unequal observation histories, with explicit cohort restriction before resampling.
d <- as.data.frame(datasets::ChickWeight)
parts <- split(d,d$Chick)
eligible <- names(parts)[vapply(parts,function(z) min(z$Time)<=0 && max(z$Time)>=20,logical(1))]
d <- d[as.character(d$Chick) %in% eligible,]
x <- la_data(d,"irregular",id="Chick",time="Time",value="weight")
collect(x,anonymize_irregular_curves(x,grid=seq(0,20,2),k=3,max_gap=4),"ChickWeight",
  list(mean_slope=function(d) unname(subject_slope_estimate(d)["estimate"])))
scope <- c(scope,paste("ChickWeight: explicitly restricted to",length(eligible),"of",length(parts),
  "chicks covering days 0..20; diet omitted; linear slope is descriptive, not a diet effect."))
# Preserve zero-recurrence cohort members by explicitly recording enrollment at 0.
# Retain observed recurrences only. Censoring is not encoded; do not use for
# survival probabilities, person-time rates, or treatment-effect conclusions.
d <- survival::bladder
roster <- unique(d$id)
events <- d[d$event==1,c("id","stop")]
long <- rbind(data.frame(id=roster,time=0,value="enrollment"),
              data.frame(id=events$id,time=events$stop,value="recurrence"))
x <- la_data(long,"events")
collect(x,anonymize_sequences(x,k=3,time_width=1),"bladder_suppression",
        list(recorded_recurrences_per_subject=function(d)
          sum(d$value=="recurrence")/length(unique(d$id))))
collect(x,anonymize_event_times(x,k=3),"bladder_time_microaggregation",
        list(recorded_recurrences_per_subject=function(d)
          sum(d$value=="recurrence")/length(unique(d$id))))
scope <- c(scope,"bladder: 85 subjects; at most first four recurrences; enrollment at 0 retains subjects with no recurrence.",
  "bladder: censoring and treatment are omitted; this is an event-log utility example, not a survival analysis.")
write.csv(do.call(rbind,metrics),file.path(output,"public-data-metrics.csv"),row.names=FALSE)
write.csv(do.call(rbind,analyses),file.path(output,"public-data-analyses.csv"),row.names=FALSE)
writeLines(scope,file.path(output,"public-data-scope.txt"))
writeLines(capture.output(sessionInfo()),file.path(output,"public-data-sessionInfo.txt"))
writeLines("completed",file.path(output,"public-data-status.txt"))
print(do.call(rbind,analyses))
