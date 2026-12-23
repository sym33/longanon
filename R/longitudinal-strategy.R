#' Inspect the qualified ten-entry specialist and research catalogue
#'
#' Ten selected constructions with distinct operational principles, not ten
#' interchangeable anonymity guarantees. STS, LDA and TLKC form the coded-history
#' core. The native-numeric study uses an explicitly qualified irregular
#' prototype extension instead of treating coded LDA as continuous.
#' Other entries include general methods on patient representations, mathematical
#' DP mechanisms and explicitly qualified numerical or one-shot implementations.
#' The older twenty-entry research catalogue remains available separately.
#' These historical roles do not select the standard user workflow; use
#' core_methods() or anonymize_options() for supported common routes and evidence.
#' @return Ten-row data frame of APIs, principles, domains and limitations.
#' @export
longitudinal_methods <- function() {
  path <- system.file("methods", "portfolio-10.csv", package="longanon")
  if (!nzchar(path)) stop("Installed ten-method manifest is missing.")
  utils::read.csv(path, stringsAsFactors=FALSE, check.names=FALSE)
}

#' Inspect longitudinal risk and utility evaluation dimensions
#' @return Seven-row registry; domains and interpretation limits are explicit.
#' @export
longitudinal_metrics <- function() {
  data.frame(kind=c(rep("risk",3),rep("utility",4)),
    dimension=c("partial_history_linkage","membership","attribute_inference",
      "temporal_dependence","individual_change","observation_process","scientific_inference"),
    api=c("audit_subsequence", "audit_longitudinal_membership",
      "audit_longitudinal_attribute", "evaluate_longitudinal",
      "evaluate_longitudinal", "evaluate_longitudinal",
      "compare_statistical_analyses"),
    domain=c("Numeric/event histories with explicit tolerances; candidate ambiguity only",
      "Numeric/event histories; independent auxiliary and test patients",
      "Next observation after a known prefix; numeric/event individual histories",
      "Autocorrelation on regular grids; adjacent transitions for events",
      "Actual-time numeric slopes, variance, roughness and AUC",
      "Visit count, gaps, entry/exit and observed span; not latent missingness",
      "User-declared longitudinal estimand, truth and interval-producing analysis"),
    limitation=c("Identification needs separately justified provenance/ground truth",
      "One fixed temporal-distance attack; not a privacy certificate",
      "Release-assisted nearest-prefix predictor versus auxiliary-only baseline",
      "Descriptive; no invented lag ACF for subject-specific uneven grids",
      "Observed windows; no interpolation or valid naive transformed-data CI claim",
      "Empty histories need complete rosters; absence of visits is not MAR evidence",
      "Independent outer cohorts; dependent copies do not increase sample size"),
    stringsAsFactors=FALSE)
}

#' Evaluate four explicit longitudinal utility dimensions
#'
#' Wraps evaluate_release and adds actual-time trajectory summaries. Scientific
#' inference uses user-supplied analyses; repeated-cohort coverage is available
#' through compare_statistical_analyses, not inferred from a single release.
#' Generalized LDA and TLKC outputs retain their native set/interval contracts;
#' use progression_bounds/audit_tlkc rather than casting them to point records.
#' @param original Original la_data.
#' @param released Compatible la_release or complete-roster timeline release.
#' @param analyses Named analysis functions as in evaluate_release.
#' @return Private evaluation with metrics labelled by dimension and module status.
#' @export
evaluate_longitudinal <- function(original,released,analyses=list()) {
  original<-assert_data(original)
  released<-la_individual_audit_release(released)
  evaluation_original<-original
  if(original$type=="regular" && released$type=="irregular") evaluation_original$type<-"irregular"
  z <- evaluate_release(evaluation_original,released,analyses)
  m <- z$metrics
  m$dimension <- "observation_process"
  m$dimension[grepl("lag1|spectrum|transition|event_frequency|event_time",m$metric)] <- "temporal_dependence"
  m$dimension[grepl("measurement|subject_slope|subject_area|mean_curve",m$metric)] <- "individual_change"
  if(original$type!="events" && !is_aggregate_release(released) && nrow(released$data)) {
    a <- trajectory_summary(original); b <- trajectory_summary(released)
    extra <- data.frame(metric=paste0("trajectory:",names(a)),original=as.numeric(a),
      released=as.numeric(b),difference=as.numeric(b-a),
      status=ifelse(is.finite(b-a),"ok","undefined"),dimension="individual_change")
    extra$dimension[grepl("span|observations",extra$metric)] <- "observation_process"
    m <- rbind(m,extra)
  }
  roster<-attr(released,"complete_roster")
  if(!is.null(roster)) {
    for(metric in c("subjects","mean_sequence_length")) {
      at<-which(m$metric==metric)
      m$released[at]<-if(metric=="subjects") length(roster) else nrow(released$data)/length(roster)
      m$difference[at]<-m$released[at]-m$original[at];m$status[at]<-"complete_roster"
    }
  }
  z$metrics <- m
  z$modules <- data.frame(dimension=c("temporal_dependence","individual_change",
      "observation_process","scientific_inference"),
    status=c(if(evaluation_original$type=="irregular") "no_common_grid_acf; actual_gaps_available" else "descriptive",
      if(original$type=="events") "use_ordered_progression_for_states" else if(is_aggregate_release(released)) "individual_metrics_not_comparable" else "descriptive",
      "observed_records_only; no_latent_missingness_or_empty_roster_inference",
      if(length(analyses)) "user_analyses; coverage_requires_outer_cohorts" else "not_requested"),
    stringsAsFactors=FALSE)
  if(!is.null(roster)) z$modules$status[3]<-"complete_emitted_roster; start/end/gaps conditional on nonempty histories"
  z
}
