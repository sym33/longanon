#' Define a private event/sensitive-attribute problem for comparable studies
#'
#' Makes the public time-bin representation and private sensitive roster explicit
#' before comparing mechanisms. The original history remains private in this
#' object. The canonical analysis frame has id, time (bin midpoint), value,
#' position, observed, interval bounds and sensitive category. Empty output
#' histories receive one structural row with observed=FALSE and NA event/time,
#' so cohort denominators cannot silently drop event-free subjects. These rows
#' are NOT imputed events; estimators must filter observed when counting events.
#' @param x Original events la_data.
#' @param sensitive Complete named subject-level categorical vector.
#' @param time_width Explicit public interval width.
#' @return PRIVATE la_event_problem, supported by benchmark_methods/study_methods.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=2),time=rep(c(1,3),6),value=rep(c("A","B"),6)),"events")
#' event_problem(x,setNames(rep(c("s1","s2"),3),1:6),time_width=1)
event_problem <- function(x,sensitive,time_width) {
  x <- assert_data(x,"events")
  source <- pattern_source(x,sensitive,time_width)
  structure(list(history=x,subjects=source$subjects,events=source$events,
    data=pattern_analysis_frame(source),time_width=time_width,type="event_patterns",
    scope="PRIVATE original event/sensitive problem, not a protected release."),class="la_event_problem")
}
pattern_analysis_frame <- function(x) {
  s <- x$subjects; e <- x$events
  d <- data.frame(id=e$id,time=e$time_lower+(e$time_upper-e$time_lower)/2,
    value=e$event,position=e$position,observed=rep(TRUE,nrow(e)),time_lower=e$time_lower,time_upper=e$time_upper,
    sensitive=s$sensitive[match(e$id,s$id)],stringsAsFactors=FALSE)
  absent <- s[!s$id %in% e$id,,drop=FALSE]
  if(nrow(absent)) d <- rbind(d,data.frame(id=absent$id,time=NA_real_,value=NA_character_,
    position=NA_integer_,observed=FALSE,time_lower=NA_real_,time_upper=NA_real_,sensitive=absent$sensitive))
  d <- d[order(match(d$id,s$id),d$position,na.last=TRUE),,drop=FALSE]
  rownames(d) <- NULL
  d
}
#' Audit event retention and bounded disclosure on a common original reference
#' @param original Private event_problem.
#' @param released la_pattern_release.
#' @param analyses Named scalar callbacks of canonical analysis frames.
#' @param max_patterns Exact verification budget.
#' @return PRIVATE metric, privacy-verification and analysis tables. The reference
#'   is the original cohort sensitive distribution, not a newly selected release
#'   distribution; selection leakage cannot be hidden by redefining the prior.
#' @export
evaluate_event_patterns <- function(original,released,analyses=list(),max_patterns=100000L) {
  original <- assert_longitudinal(original)
  if(!inherits(original,"la_event_problem")) stop("Expected private event_problem.")
  released <- validate_pattern_release(released)
  validate_analyses(analyses)
  reference <- prop.table(table(original$subjects$sensitive))
  audit <- audit_event_patterns(released,max_patterns=max_patterns,reference=reference)
  a <- original$data; b <- pattern_analysis_frame(released)
  na <- nrow(original$subjects); nb <- nrow(released$subjects)
  ma <- nrow(original$events); mb <- nrow(released$events)
  metrics <- data.frame(metric=c("subjects","events","mean_events_per_subject","subjects_without_events"),
    original=c(na,ma,ma/na,sum(!original$subjects$id %in% original$events$id)),
    released=c(nb,mb,mb/nb,sum(!released$subjects$id %in% released$events$id)))
  metrics$difference <- metrics$released-metrics$original; metrics$status <- "ok"
  list(metrics=metrics,analyses=analyse_pair(analyses,a,b),privacy=audit,
       scope="PRIVATE retention/analysis/disclosure audit; bounded positive knowledge and fixed original reference only.")
}
#' @export
#' @rdname event_problem
#' @param ... Unused.
print.la_event_problem <- function(x,...) {
  cat("PRIVATE event problem:",nrow(x$subjects),"subjects,",nrow(x$events),"events\n")
  cat("Contains original histories and sensitive labels; never publish.\n")
  invisible(x)
}
