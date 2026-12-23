#' Audit candidate ambiguity under a temporal subsequence attack
#'
#' An attacker is given the first L observations of each original subject and
#' seeks an order-preserving match in each released record. Numeric value and
#' absolute time tolerances are explicit; event labels must match exactly after
#' an optional public map. A greedy earliest-match scan correctly decides
#' subsequence existence. Results count compatible released subjects, not true
#' reidentifications. This attack does not establish a general privacy guarantee.
#' Aggregate releases are excluded. Runtime is quadratic in cohort sizes.
#' The output contains original IDs and MUST remain private.
#' @param original Original la_data.
#' @param released Compatible individual-record la_release.
#' @param knowledge Positive integer prefix length; shorter records use all rows.
#' @param time_tolerance Nonnegative absolute time tolerance.
#' @param value_tolerance Nonnegative numeric tolerance, ignored for events.
#' @param event_map Optional public event mapping applied to original labels only.
#' @return A private data frame with candidate counts and reciprocal ambiguity
#'   (NA for no candidates); this is not a calibrated reidentification probability.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=rep(c("A","B","C"),6))
#' x <- la_data(d,"events")
#' audit_subsequence(x,anonymize_sequences(x,2,1),knowledge=2,time_tolerance=.5)
audit_subsequence <- function(original,released,knowledge=2L,
                              time_tolerance=0,value_tolerance=0,event_map=NULL) {
  original <- assert_data(original)
  released <- validate_release(released)
  scalar(knowledge,"knowledge",1,TRUE,FALSE)
  scalar(time_tolerance,"time_tolerance",0,strict=FALSE)
  scalar(value_tolerance,"value_tolerance",0,strict=FALSE)
  if(!inherits(released,"la_release")||released$type!=original$type||
     is_aggregate_release(released))
    stop("Require compatible individual-record release.")
  d <- original$data
  if(original$type=="events" && !is.null(event_map)) {
    if(!is.character(event_map)||is.null(names(event_map))||anyNA(event_map)||
       anyDuplicated(names(event_map))||any(!nzchar(event_map))||
       !all(d$value %in% names(event_map))) stop("Invalid public event_map.")
    d$value <- unname(event_map[d$value])
  }
  targets <- split(released$data,released$data$id)
  rows <- lapply(split(d,d$id),function(z) {
    q <- utils::head(z,knowledge)
    match_one <- function(t) {
      pos <- 0L
      for(j in seq_len(nrow(q))) {
        compatible <- abs(t$time-q$time[j])<=time_tolerance
        compatible <- compatible & if(original$type=="events")
          t$value==q$value[j] else abs(t$value-q$value[j])<=value_tolerance
        choices <- which(compatible & seq_len(nrow(t))>pos)
        if(!length(choices)) return(FALSE)
        pos <- choices[1L]
      }
      TRUE
    }
    count <- sum(vapply(targets,match_one,logical(1)))
    data.frame(original_id=z$id[1L],known_observations=nrow(q),candidates=count,
               reciprocal_ambiguity=if(count) 1/count else NA_real_)
  })
  result <- do.call(rbind,rows); rownames(result) <- NULL
  attr(result,"scope") <- "PRIVATE: prefix subsequence ambiguity only, not identification probability."
  result
}
