#' Represent one right-censored endpoint per subject as an event history
#'
#' Creates an entry at elapsed time zero and one terminal label, event or censor.
#' Times must exceed a common origin. Missing, zero-duration, recurrent-event,
#' delayed-entry and competing-risk outcomes require another representation;
#' they are not silently coerced. Status must be logical or numeric 0/1.
#' @param data Data frame with one row per subject.
#' @param id,time,status Single column names for ID, endpoint time and event flag.
#' @param origin Common finite numeric time origin; times are converted to elapsed
#'   time. Document the unit. This transformation alone provides no privacy.
#' @return Events la_data with labels entry, event and censor. IDs remain private.
#' @export
#' @examples
#' endpoint_history(data.frame(id=1:3,time=c(1,2,3),status=c(1,0,1)))
endpoint_history <- function(data,id="id",time="time",status="status",origin=0) {
  cols <- list(id,time,status)
  if(!all(vapply(cols,function(z) is.character(z)&&length(z)==1L&&!is.na(z)&&nzchar(z),logical(1))))
    stop("Column names must be single nonempty strings.")
  cols <- unlist(cols,use.names=FALSE)
  if(!is.data.frame(data)||!nrow(data)||anyDuplicated(names(data))||
     anyDuplicated(cols)||!all(cols %in% names(data))) stop("Provide distinct endpoint columns.")
  if(!is.numeric(origin)||is.complex(origin)||length(origin)!=1L||!is.finite(origin))
    stop("origin must be finite numeric.")
  ids <- data[[id]]; times <- data[[time]]; flags <- data[[status]]
  if(!is.atomic(ids)||anyNA(ids)||anyDuplicated(as.character(ids)))
    stop("Each endpoint subject must have exactly one row and a nonmissing ID.")
  if(!is.numeric(times)||is.complex(times)||any(!is.finite(times)))
    stop("Endpoint times must be finite real numbers.")
  elapsed <- times-origin
  if(any(!is.finite(elapsed))||any(elapsed<=0)) stop("Endpoint times must strictly exceed origin.")
  if((!is.logical(flags)&&!is.numeric(flags))||is.complex(flags)||anyNA(flags)||
     any(!flags %in% c(0,1))) stop("status must be logical or numeric 0/1.")
  la_data(rbind(data.frame(id=as.character(ids),time=0,value="entry"),
    data.frame(id=as.character(ids),time=elapsed,value=ifelse(flags==1,"event","censor"))),"events")
}

#' Extract and validate a single right-censored endpoint history
#' @param data Canonical long data, events la_data, or events la_release from an
#'   endpoint_history representation. Each subject must have exactly entry at 0
#'   and one strictly positive event or censor time. No other labels are accepted.
#' @return A PRIVATE data frame with id, duration and logical event status.
#' @export
#' @examples
#' x <- endpoint_history(data.frame(id=1:3,time=c(1,2,3),status=c(1,0,1)))
#' endpoint_table(x)
endpoint_table <- function(data) {
  x <- if(inherits(data,"la_release")) {
    r <- validate_release(data); la_data(r$data,r$type)
  } else if(inherits(data,"la_data")) assert_data(data) else la_data(data,"events")
  x <- assert_data(x,"events")
  parts <- split(x$data,x$data$id)
  out <- lapply(parts,function(d) {
    if(nrow(d)!=2L || d$time[1L]!=0 || d$value[1L]!="entry" ||
       d$time[2L]<=0 || !d$value[2L] %in% c("event","censor"))
      stop("Require entry at 0 and exactly one positive event/censor endpoint per subject.")
    data.frame(id=d$id[1L],duration=d$time[2L],event=d$value[2L]=="event")
  })
  result <- do.call(rbind,out); rownames(result) <- NULL
  result
}

fit_endpoint <- function(data) {
  if(!requireNamespace("survival",quietly=TRUE)) stop("Install suggested package survival for KM analysis.")
  d <- endpoint_table(data)
  fit <- survival::survfit(survival::Surv(duration,event)~1,data=d,
                           se.fit=FALSE,conf.type="none",timefix=FALSE)
  list(data=d,fit=fit)
}
check_support <- function(fit,t) {
  if(max(t)>max(fit$data$duration) && utils::tail(fit$fit$surv,1L)>0)
    stop("Requested time exceeds observed support with positive remaining survival.")
}

#' Estimate a right-continuous Kaplan-Meier curve on an explicit time grid
#'
#' Assumes independent subjects and noninformative right censoring. Uses the
#' survival package without time rounding or confidence intervals. Supports only
#' a single event and a common origin, not competing risks or delayed entry.
#' After the last observation, positive survival is not extrapolated. A curve
#' already at zero stays zero. Anonymisation may invalidate censoring assumptions.
#' @param data Endpoint history accepted by endpoint_table.
#' @param grid Explicit increasing finite nonnegative evaluation times.
#' @return PRIVATE data frame with time and survival probability. No uncertainty
#'   or general validity claim is implied by a point-curve comparison.
#' @export
#' @examples
#' x <- endpoint_history(data.frame(id=1:3,time=c(1,2,3),status=c(1,0,1)))
#' if(requireNamespace("survival",quietly=TRUE)) km_curve(x,0:3)
km_curve <- function(data,grid) {
  check_grid(grid)
  if(any(grid<0)) stop("KM evaluation times must be nonnegative elapsed times.")
  fit <- fit_endpoint(data); check_support(fit,grid)
  index <- findInterval(grid,fit$fit$time)
  data.frame(time=grid,survival=c(1,fit$fit$surv)[index+1L])
}

#' Estimate restricted mean event-free time to a fixed horizon
#'
#' Integrates the Kaplan-Meier step function exactly from zero to tau, using
#' event/censor breakpoints rather than numerical interpolation on a coarse grid.
#' tau must be fixed when comparing datasets. Assumes independent subjects and
#' noninformative right censoring; these assumptions can fail after anonymisation.
#' No confidence interval is supplied. Not a competing-risk cumulative incidence
#' estimate and not a causal treatment-effect estimate.
#' @param data Endpoint history accepted by endpoint_table.
#' @param tau Fixed positive finite horizon in the documented elapsed-time unit.
#' @return One PRIVATE finite numeric RMST estimate, suitable as an analysis callback.
#' @export
#' @examples
#' x <- endpoint_history(data.frame(id=1:3,time=c(1,2,3),status=c(1,0,1)))
#' if(requireNamespace("survival",quietly=TRUE)) km_rmst(x,tau=3)
km_rmst <- function(data,tau) {
  scalar(tau,"tau")
  fit <- fit_endpoint(data); check_support(fit,tau)
  cuts <- c(0,fit$fit$time[fit$fit$time<tau],tau)
  left <- utils::head(cuts,-1L)
  survival <- c(1,fit$fit$surv)[findInterval(left,fit$fit$time)+1L]
  value <- sum(diff(cuts)*survival)
  if(!is.finite(value)) stop("RMST calculation overflow; rescale time units.")
  value
}

#' Compare complete Kaplan-Meier step curves and endpoint summaries
#'
#' Uses the union of original/released event and censoring times to integrate
#' absolute curve differences exactly to a common tau. Thus a coarse plotting
#' grid cannot hide intervening changes. Also reports RMST, survival at tau,
#' event fraction and cohort size. This PRIVATE descriptive audit does not
#' establish valid inference after anonymisation or preserve a privacy budget.
#' @param original Events la_data from endpoint_history.
#' @param released Events la_release preserving that endpoint representation.
#' @param tau Fixed positive common elapsed-time horizon.
#' @return A private list with metrics, exact joint-grid curves and assumptions.
#'   Differences are released minus original; distance metrics have baseline zero.
#' @export
#' @examples
#' if(requireNamespace("survival",quietly=TRUE)) {
#'   x <- endpoint_history(data.frame(id=1:12,time=1:12,status=rep(c(0,1),6)))
#'   evaluate_endpoints(x,anonymize_event_times(x,3),tau=5)$metrics
#' }
evaluate_endpoints <- function(original,released,tau) {
  original <- assert_data(original,"events")
  released <- validate_release(released)
  if(released$type!="events") stop("Require an events release of the endpoint representation.")
  scalar(tau,"tau")
  a <- fit_endpoint(original); b <- fit_endpoint(released)
  check_support(a,tau); check_support(b,tau)
  knots <- sort(unique(c(0,a$fit$time[a$fit$time<tau],b$fit$time[b$fit$time<tau],tau)))
  av <- c(1,a$fit$surv)[findInterval(knots,a$fit$time)+1L]
  bv <- c(1,b$fit$surv)[findInterval(knots,b$fit$time)+1L]
  widths <- diff(knots)
  original_values <- c(nrow(a$data),mean(a$data$event),
    sum(widths*utils::head(av,-1L)),utils::tail(av,1L),0,0)
  released_values <- c(nrow(b$data),mean(b$data$event),
    sum(widths*utils::head(bv,-1L)),utils::tail(bv,1L),
    max(abs(av-bv)),sum(widths*utils::head(abs(av-bv),-1L)))
  metrics <- data.frame(metric=c("subjects","event_fraction","rmst","survival_at_tau",
     "curve_max_absolute_gap","curve_integrated_absolute_gap"),
     original=original_values,released=released_values,
     difference=released_values-original_values,status="ok")
  list(metrics=metrics,curves=data.frame(time=knots,original=av,released=bv),tau=tau,
    scope="PRIVATE descriptive endpoint audit; no confidence interval or anonymity certificate.",
    assumptions="Single endpoint, common origin, independent subjects and noninformative right censoring; anonymisation may violate assumptions.")
}
