library(longanon)
expect_error <- function(expr) stopifnot(tryCatch({force(expr);FALSE},error=function(e) TRUE))
x <- endpoint_history(data.frame(id=1:3,time=c(1,2,3),status=c(1,0,1)))
t <- endpoint_table(x)
stopifnot(identical(t$event,c(TRUE,FALSE,TRUE)),all(t$duration==1:3))
expect_error(endpoint_history(data.frame(id=c(1,1),time=1:2,status=c(0,1))))
expect_error(endpoint_history(data.frame(id=1,time=0,status=1)))
expect_error(endpoint_history(data.frame(id=1,time=1,status="1")))
expect_error(endpoint_history(data.frame(id=1,time=1,status=2)))
expect_error(endpoint_history(data.frame(id=1,time=1,status=NA)))
expect_error(endpoint_history(data.frame(id=1,time=1+1i,status=1)))
expect_error(endpoint_history(data.frame(id=1,time=1,status=1),origin=2))
y <- endpoint_history(data.frame(id=1:3,time=c(11,12,13),status=c(1,0,1)),origin=10)
stopifnot(identical(x$data,y$data))
invalid <- x; invalid$data$value[2] <- "other"
expect_error(endpoint_table(invalid))
invalid <- x; invalid$data <- invalid$data[-1,]
expect_error(endpoint_table(invalid))
if(requireNamespace("survival",quietly=TRUE)) {
  curve <- km_curve(x,0:3)
  stopifnot(max(abs(curve$survival-c(1,2/3,2/3,0)))<1e-12,
            abs(km_rmst(x,3)-7/3)<1e-12)
  # Independent comparison with survival's explicit-horizon integral.
  fit <- survival::survfit(survival::Surv(duration,event)~1,data=t,timefix=FALSE)
  ref <- summary(fit,rmean=3)$table[["rmean"]]
  stopifnot(abs(km_rmst(x,3)-ref)<1e-12)
  all_event <- endpoint_history(data.frame(id=1:3,time=1:3,status=1))
  stopifnot(abs(km_rmst(all_event,4)-2)<1e-12,km_curve(all_event,4)$survival==0)
  all_censor <- endpoint_history(data.frame(id=1:3,time=1:3,status=0))
  stopifnot(km_rmst(all_censor,3)==3)
  expect_error(km_rmst(all_censor,4)); expect_error(km_curve(all_censor,4))
  expect_error(km_curve(x,c(0,2,1))); expect_error(km_curve(x,-1))
  expect_error(km_rmst(x,0))
  tied <- endpoint_history(data.frame(id=1:3,time=c(1,1,2),status=c(1,0,1)))
  stopifnot(abs(km_rmst(tied,2)-5/3)<1e-12)
  many <- endpoint_history(data.frame(id=1:12,time=seq(1,12),status=rep(c(0,1),6)))
  r <- anonymize_event_times(many,3)
  stopifnot(audit_signatures(r)$minimum_multiplicity>=3,
            nrow(endpoint_table(r))==12,
            sum(endpoint_table(r)$event)==sum(endpoint_table(many)$event))
  e <- evaluate_release(many,r,list(rmst=function(d) km_rmst(d,5)))
  stopifnot(e$analyses$status=="ok")
  # Near ties are not silently rounded/merged by survival's default timefix.
  close <- endpoint_history(data.frame(id=1:3,time=c(1,1+1e-10,2),status=c(1,1,1)))
  stopifnot(abs(km_curve(close,1+5e-11)$survival-2/3)<1e-12)
}
cat("Endpoint encoding, censoring, support and exact KM integration checks passed.\n")
if(requireNamespace("survival",quietly=TRUE)) {
  uncensored <- endpoint_history(data.frame(id=1:6,time=1:6,status=1))
  grouped <- anonymize_event_times(uncensored,3)
  e <- evaluate_endpoints(uncensored,grouped,6)
  stopifnot(abs(e$metrics$difference[e$metrics$metric=="rmst"])<1e-12,
    abs(e$metrics$released[e$metrics$metric=="curve_max_absolute_gap"]-1/6)<1e-12,
    abs(e$metrics$released[e$metrics$metric=="curve_integrated_absolute_gap"]-2/3)<1e-12)
  # Identity comparison detects neither point-summary nor intermediate-curve loss.
  reference <- grouped; reference$data <- uncensored$data
  identical_audit <- evaluate_endpoints(uncensored,reference,6)
  stopifnot(all(abs(identical_audit$metrics$difference)<1e-12))
  expect_error(evaluate_endpoints(uncensored,grouped,0))
}
