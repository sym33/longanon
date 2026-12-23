# Run in a fresh R session:
# Rscript --vanilla public-reader.R public.rds result.rds [questions.rds]
# Only the public product and optional PUBLIC question definitions are read.
args <- commandArgs(TRUE)
if(!length(args)%in%c(2L,3L))stop('Use public-reader.R PUBLIC_RDS RESULT_RDS [PUBLIC_QUESTIONS_RDS].')
library(longanon)
public <- readRDS(args[1])
questions <- if(length(args)==3L)readRDS(args[3])else NULL
audit <- audit_anonymized(public)
stopifnot(audit$passed)
profile <- analyse_anon(public,questions)
independent <- NULL
if(inherits(public,'la_measurement_release')) {
 # A separate base-R implementation of the attained-extrema/count calculation.
 # This code does not call measurement_task_intervals() or any source evaluator.
 independent <- do.call(rbind,lapply(public$parameters$tasks,function(task) {
  b <- public$task_bounds[public$task_bounds$task==task$name,,drop=FALSE]
  bound <- function(rows) {
   rows <- rows[rows$eligible>0,,drop=FALSE]
   if(!nrow(rows))return(c(lower=NA_real_,upper=NA_real_,eligible=0))
   n <- rows$eligible
   lower <- ifelse(n==1,rows$lower,((n-1)*rows$lower+rows$upper)/n)
   upper <- ifelse(n==1,rows$upper,(rows$lower+(n-1)*rows$upper)/n)
   c(lower=sum(n*lower)/sum(n),upper=sum(n*upper)/sum(n),eligible=sum(n))
  }
  if(is.null(task$contrast))z<-bound(b)else {
   left<-bound(b[b$stratum==task$contrast[1],,drop=FALSE])
   right<-bound(b[b$stratum==task$contrast[2],,drop=FALSE])
   z<-c(lower=unname(left[1]-right[2]),upper=unname(left[2]-right[1]),eligible=unname(left[3]+right[3]))
  }
  data.frame(query=task$name,lower=unname(z[1]),upper=unname(z[2]),eligible_units=unname(z[3]))
 }))
 a <- profile$answers[match(independent$query,profile$answers$query),]
 stopifnot(isTRUE(all.equal(a$lower,independent$lower,tolerance=1e-12)),
           isTRUE(all.equal(a$upper,independent$upper,tolerance=1e-12)),
           identical(as.numeric(a$eligible_units),as.numeric(independent$eligible_units)))
}
saveRDS(list(profile=profile,audit=audit,independent=independent,
 inputs=args[c(1,if(length(args)==3L)3L)],package_version=as.character(packageVersion('longanon'))),args[2])
print(profile)
