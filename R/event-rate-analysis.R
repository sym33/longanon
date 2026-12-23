#' Compare recurrent event rates using the complete cohort denominator
#'
#' Poisson log-rate ratio with known exposure, including zero-event patients.
#' This model assumes independent Poisson counts and is not a frailty or
#' informative-censoring correction. Noninteger transformed counts are allowed
#' for a descriptive sufficient-statistic comparison, not claimed to be events.
#' Inference after a release must still be evaluated, especially under DP noise.
#' @param data One row per patient with id, count, exposure and group (0/1).
#' @param level Interval level.
#' @return Named estimate,se,lower,upper,p_value for the log rate ratio.
#' @export
analyse_event_rates <- function(data,level=.95) {
  scalar(level,"level");if(level>=1) stop("level must be < 1.")
  required<-c("id","count","exposure","group")
  if(!is.data.frame(data)||!all(required %in% names(data))||!nrow(data)||anyNA(data[required])||
    anyDuplicated(data$id)||!is.numeric(data$count)||!is.numeric(data$exposure)||
    any(!is.finite(c(data$count,data$exposure)))||any(data$count<0)||any(data$exposure<=0)||
    !all(as.character(data$group) %in% c("0","1"))) stop("Require a complete one-patient-per-row count/exposure/group table.")
  counts<-vapply(0:1,function(g) sum(data$count[as.character(data$group)==as.character(g)]),numeric(1))
  exposure<-vapply(0:1,function(g) sum(data$exposure[as.character(data$group)==as.character(g)]),numeric(1))
  if(any(counts<=0)||any(exposure<=0)) stop("Both groups need positive total count and exposure for this log-rate analysis.")
  estimate<-log(counts[2]/exposure[2])-log(counts[1]/exposure[1]);se<-sqrt(sum(1/counts))
  width<-stats::qnorm((1+level)/2)*se
  c(estimate=estimate,se=se,lower=estimate-width,upper=estimate+width,p_value=2*stats::pnorm(-abs(estimate/se)))
}
