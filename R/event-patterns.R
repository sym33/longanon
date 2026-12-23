pattern_source <- function(x,sensitive,time_width) {
  x <- assert_data(x,"events"); scalar(time_width,"time_width")
  ids <- unique(x$data$id)
  if(!is.atomic(sensitive)||!is.null(dim(sensitive))||anyNA(sensitive)||
     is.null(names(sensitive))||anyNA(names(sensitive))||anyDuplicated(names(sensitive))||
     !setequal(names(sensitive),ids)) stop("sensitive must be a complete named categorical vector, one value per subject.")
  sa <- as.character(sensitive[ids]); if(any(!nzchar(sa))) stop("Sensitive labels must be nonempty.")
  bin <- floor(x$data$time/time_width)
  lo <- bin*time_width; hi <- lo+time_width
  if(any(!is.finite(c(lo,hi)))||any(hi<=lo)) stop("Time-bin boundaries overflow/collapse; rescale time.")
  subjects <- data.frame(id=unname(ids),sensitive=unname(sa),stringsAsFactors=FALSE)
  rownames(subjects) <- NULL
  events <- data.frame(id=x$data$id,position=stats::ave(seq_len(nrow(x$data)),x$data$id,FUN=seq_along),
    event=x$data$value,time_lower=lo,time_upper=hi,stringsAsFactors=FALSE)
  list(subjects=subjects,events=events)
}
pattern_sequences <- function(subjects,events) {
  keys <- vapply(seq_len(nrow(events)),function(i) paste(as.integer(serialize(
    list(events$event[i],events$time_lower[i],events$time_upper[i]),NULL,version=2)),collapse=","),character(1))
  symbols <- unique(keys); tokens <- match(keys,symbols)
  sequences <- lapply(subjects$id,function(id) tokens[events$id==id][order(events$position[events$id==id])])
  names(sequences) <- subjects$id
  list(sequences=sequences,tokens=tokens)
}
check_pattern_contract <- function(k,L,beta,max_patterns) {
  scalar(k,"k",2,TRUE,FALSE); scalar(L,"L",1,TRUE,FALSE)
  scalar(beta,"beta",0,strict=FALSE); scalar(max_patterns,"max_patterns",1,TRUE,FALSE)
}
# Prefix projection keeps the earliest possible endpoint of each prefix per
# subject. All later extensions remain available from that endpoint, so this
# suffices for noncontiguous-subsequence existence and unique-subject support.
mine_pattern_privacy <- function(sequences,sensitive,k,L,beta,max_patterns,first_only=FALSE,reference=NULL) {
  if(is.null(reference)) {
    levels <- sort(unique(sensitive))
    prior <- tabulate(match(sensitive,levels),length(levels))/length(sensitive)
  } else {
    if(!is.numeric(reference)||is.complex(reference)||any(!is.finite(reference))||any(reference<=0)||
       is.null(names(reference))||anyNA(names(reference))||anyDuplicated(names(reference))||
       any(!nzchar(names(reference)))||abs(sum(reference)-1)>1e-10||!all(sensitive %in% names(reference)))
      stop("reference must be positive named probabilities covering all sensitive categories and summing to one.")
    levels <- names(reference); prior <- as.numeric(reference)
  }
  threshold <- prior*(1+pmin(beta,-log(prior)))
  checked <- 0L; violations <- list(); first <- NULL
  visit <- function(ids,ends,prefix) {
    candidates <- sort(unique(unlist(lapply(seq_along(ids),function(j) {
      s <- sequences[[ids[j]]]
      if(ends[j]>=length(s)) integer() else s[seq.int(ends[j]+1L,length(s))]
    }),use.names=FALSE)))
    for(symbol in candidates) {
      child_ids <- integer(); child_ends <- integer()
      for(j in seq_along(ids)) {
        s <- sequences[[ids[j]]]
        if(ends[j]>=length(s)) next
        positions <- which(s==symbol & seq_along(s)>ends[j])
        if(length(positions)) { child_ids <- c(child_ids,ids[j]); child_ends <- c(child_ends,positions[1L]) }
      }
      checked <<- checked+1L
      if(checked>max_patterns) stop("Pattern budget exceeded: verification incomplete; no protection claim or release is produced.")
      p <- c(prefix,symbol); support <- length(child_ids)
      posterior <- tabulate(match(sensitive[child_ids],levels),length(levels))/support
      bad_k <- support<k; bad_attribute <- any(posterior>threshold)
      if(bad_k||bad_attribute) {
        issue <- list(pattern=p,subjects=child_ids,support=support,posterior=posterior,
                      identity_violation=bad_k,attribute_violation=bad_attribute)
        violations[[length(violations)+1L]] <<- issue
        if(first_only) { first <<- issue; return(invisible(NULL)) }
      }
      if(length(p)<L) {
        visit(child_ids,child_ends,p)
        if(first_only && !is.null(first)) return(invisible(NULL))
      }
    }
    invisible(NULL)
  }
  baseline <- tabulate(match(sensitive,levels),length(levels))/length(sensitive)
  if(any(baseline>threshold)) {
    issue <- list(pattern=integer(),subjects=seq_along(sequences),support=length(sequences),
      posterior=baseline,identity_violation=FALSE,attribute_violation=TRUE)
    violations[[length(violations)+1L]] <- issue
    if(first_only) first <- issue
  }
  if(is.null(first)) visit(seq_along(sequences),rep(0L,length(sequences)),integer())
  list(passed=!length(violations),complete=is.null(first),checked_patterns=checked,
       violations=violations,prior=stats::setNames(prior,levels),threshold=stats::setNames(threshold,levels))
}
validate_pattern_release <- function(x) {
  if(!inherits(x,"la_pattern_release")||!is.list(x)||!is.data.frame(x$subjects)||
     !identical(names(x$subjects),c("id","sensitive"))||!is.data.frame(x$events)||
     !identical(names(x$events),c("id","position","event","time_lower","time_upper")))
    stop("Malformed pattern release.")
  s <- x$subjects; e <- x$events
  if(!nrow(s)||anyNA(s)||!is.character(s$id)||!is.character(s$sensitive)||
     any(!nzchar(s$id))||any(!nzchar(s$sensitive))||anyDuplicated(s$id)) stop("Invalid released subject roster.")
  if(anyNA(e)||!is.character(e$id)||!is.character(e$event)||any(!nzchar(e$event))||
     !all(e$id %in% s$id)||!is.numeric(e$position)||is.complex(e$position)||
     any(!is.finite(e$position))||any(e$position<1|e$position!=floor(e$position))||
     anyDuplicated(e[c("id","position")])||
     !is.numeric(e$time_lower)||is.complex(e$time_lower)||!is.numeric(e$time_upper)||
     is.complex(e$time_upper)||any(!is.finite(c(e$time_lower,e$time_upper)))||
     any(e$time_upper<=e$time_lower)) stop("Invalid released event representation.")
  x$events <- e[order(match(e$id,s$id),e$position),,drop=FALSE]
  x
}

#' Verify arbitrary bounded event subsequences and attribute posteriors
#'
#' Counts each subject once for each positive, ordered, not necessarily contiguous
#' pattern of length up to L. Repeated event tokens and multiple events in one
#' time bin are retained. Tokens combine event label and released time interval.
#' Support must be >= k and each sensitive-category posterior q must satisfy
#' (q-p)/p <= min(beta,-log(p)), relative to the entire released cohort prevalence p.
#' Absence, path length, exact original times and external covariates are NOT
#' covered. The cohort and its sensitive marginal distribution are disclosed.
#' Enumeration is exact within the declared finite pattern budget; exceeding it
#' errors rather than silently truncating verification. Numeric posterior thresholds
#' use ordinary floating-point arithmetic, not a security-certified verifier.
#' @param x A la_pattern_release, or original events la_data for a PRIVATE audit.
#' @param sensitive Named categorical vector required for original input only.
#' @param k,L,beta Model parameters; default to release parameters for a release.
#' @param time_width Public bin width for original input; required there.
#' @param max_patterns Positive finite verification budget.
#' @param reference Optional public named sensitive-category prevalence. By default
#'   the complete input cohort prevalence is used and retained in the release.
#'   The cohort-level prior itself is also checked, so deleting all QIs cannot
#'   hide an already disclosive cohort-selection shift.
#' @return PRIVATE audit containing complete flag, checked count, violating
#'   patterns, compatible subject indices and attribute posteriors. A true passed
#'   flag applies only to the explicit positive-knowledge model.
#' @export
#' @references Amiri, Sanchez and Domingo-Ferrer (2025),
#'   doi:10.1016/j.ins.2025.121949. This verifier is not an FCLA implementation.
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=2),time=rep(c(1,3),6),value=rep(c("A","B"),6)),"events")
#' audit_event_patterns(x,sensitive=setNames(rep(c("s1","s2"),3),1:6),k=2,L=2,beta=1,time_width=1)
audit_event_patterns <- function(x,sensitive=NULL,k=NULL,L=NULL,beta=NULL,time_width=NULL,max_patterns=100000L,reference=NULL) {
  if(inherits(x,"la_event_problem")) {
    if(!is.null(sensitive)||!is.null(time_width)) stop("Use the event_problem's declared sensitive data and time width.")
    sensitive <- stats::setNames(x$subjects$sensitive,x$subjects$id)
    time_width <- x$time_width
    x <- x$history
  }
  if(inherits(x,"la_pattern_release")) {
    x <- validate_pattern_release(x)
    if(is.null(k)) k <- x$privacy$k
    if(is.null(L)) L <- x$privacy$L
    if(is.null(beta)) beta <- x$privacy$beta
    if(is.null(reference)) reference <- x$privacy$reference_prevalence
    source <- list(subjects=x$subjects,events=x$events)
  } else source <- pattern_source(x,sensitive,time_width)
  check_pattern_contract(k,L,beta,max_patterns)
  if(nrow(source$subjects)<k) stop("Cohort size must be at least k.")
  seq <- pattern_sequences(source$subjects,source$events)
  out <- mine_pattern_privacy(seq$sequences,source$subjects$sensitive,k,L,beta,max_patterns,reference=reference)
  out$scope <- "PRIVATE exhaustive positive-subsequence audit only; absence/length/external knowledge excluded; sensitive cohort marginal disclosed."
  out
}

#' Suppress event tokens until bounded identity/attribute constraints hold
#'
#' Iteratively finds an offending positive subsequence and deletes all occurrences
#' of its least-cost token from supporting subjects. Deletion cannot introduce
#' a new positive noncontiguous subsequence, but can change supports/posteriors;
#' therefore the complete output is rechecked. Every step removes at least one
#' event. All subjects and sensitive labels remain in a separate roster, even if
#' their event history becomes empty. This preserves the cohort SA prevalence.
#'
#' The method enforces its declared finite-output bounds by suppression. It is
#' inspired by longitudinal bounded-knowledge models, not an implementation of
#' FCLA's clustering/generalisation algorithm and not differential privacy.
#' @param x Original events la_data.
#' @param sensitive Complete named subject-level categorical sensitive vector.
#' @param k,L,beta Positive-subsequence model parameters as in audit_event_patterns.
#' @param time_width Explicit positive public width for released time intervals.
#' @param max_patterns Exact verification budget per iteration.
#' @param max_steps Positive iteration limit; NULL allows at most original event count.
#' @param reference Optional public reference prevalence as in audit_event_patterns.
#' @return la_pattern_release with a new subject roster, retained ordered events,
#'   declared bounds and a complete final verification summary. No source IDs,
#'   suppressed-event dictionary or private deletion-history diagnostics are stored.
#'   Empty histories and even complete event suppression are possible. Subject
#'   ordering is randomly permuted before assigning release-local keys; do not
#'   disclose RNG state or use public deterministic seeds for real releases.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=2),time=rep(c(1,3),6),value=rep(c("A","B"),6)),"events")
#' anonymize_event_patterns(x,setNames(rep(c("s1","s2"),3),1:6),k=2,L=2,beta=1,time_width=1)
anonymize_event_patterns <- function(x,sensitive=NULL,k=5L,L=2L,beta=1,time_width=NULL,
                                     max_patterns=100000L,max_steps=NULL,reference=NULL) {
  if(inherits(x,"la_event_problem")) {
    if(!is.null(sensitive)||!is.null(time_width)) stop("Use the event_problem's declared sensitive data and time width.")
    sensitive <- stats::setNames(x$subjects$sensitive,x$subjects$id)
    time_width <- x$time_width
    x <- x$history
  }
  source <- pattern_source(x,sensitive,time_width)
  check_pattern_contract(k,L,beta,max_patterns)
  if(nrow(source$subjects)<k) stop("Cohort size must be at least k.")
  if(is.null(max_steps)) max_steps <- nrow(source$events)
  scalar(max_steps,"max_steps",1,TRUE,FALSE)
  seq <- pattern_sequences(source$subjects,source$events)
  sequences <- seq$sequences; keep <- rep(TRUE,nrow(source$events)); steps <- 0L
  repeat {
    audit <- mine_pattern_privacy(sequences,source$subjects$sensitive,k,L,beta,max_patterns,TRUE,reference=reference)
    if(audit$passed) break
    if(steps>=max_steps) stop("Step budget exhausted before verification; no release produced.")
    issue <- audit$violations[[1L]]
    if(!length(issue$pattern)) stop("Cohort sensitive prevalence already violates the reference bound; deleting events cannot repair it.")
    candidates <- unique(issue$pattern)
    costs <- vapply(candidates,function(token) sum(vapply(issue$subjects,
      function(i) sum(sequences[[i]]==token),integer(1))),integer(1))
    token <- candidates[which.min(costs)]
    affected <- source$subjects$id[issue$subjects]
    remove <- keep & source$events$id %in% affected & seq$tokens==token
    if(!any(remove)) stop("Internal suppression failed to make progress.")
    keep[remove] <- FALSE
    for(i in issue$subjects) sequences[[i]] <- sequences[[i]][sequences[[i]]!=token]
    steps <- steps+1L
  }
  newids <- paste0("r",seq_len(nrow(source$subjects)))
  permutation <- sample.int(nrow(source$subjects))
  subjects <- source$subjects[permutation,,drop=FALSE]
  original_ids <- subjects$id
  subjects$id <- newids; rownames(subjects) <- NULL
  events <- source$events[keep,,drop=FALSE]
  events$id <- newids[match(events$id,original_ids)]
  if(nrow(events)) events$position <- as.integer(stats::ave(seq_len(nrow(events)),events$id,FUN=seq_along))
  events <- events[order(match(events$id,subjects$id),events$position),,drop=FALSE]
  rownames(events) <- NULL
  out <- structure(list(subjects=subjects,events=events,
    privacy=list(model="positive_bounded_subsequence_with_reference_relative_attribute_bound",k=k,L=L,beta=beta,
      reference_prevalence=audit$prior,
      scope="Positive ordered event/time-bin knowledge only; cohort sensitive marginal public; no absence/length/external-knowledge or DP protection"),
    parameters=list(time_width=time_width),type="event_patterns"),class="la_pattern_release")
  final <- audit_event_patterns(out,max_patterns=max_patterns)
  if(!final$complete||!final$passed) stop("Final verification failed; no release produced.")
  out$verification <- list(passed=TRUE,complete=TRUE,checked_patterns=final$checked_patterns)
  out
}
#' @export
#' @rdname anonymize_event_patterns
#' @param ... Unused.
print.la_pattern_release <- function(x,...) {
  cat("longanon bounded-pattern release:",nrow(x$subjects),"subjects,",nrow(x$events),"events\n")
  cat("Scope:",x$privacy$scope,"\nVerified within declared model:",isTRUE(x$verification$passed),"\n")
  invisible(x)
}
