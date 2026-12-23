#' Construct an event cohort with an explicit complete patient roster
#'
#' Includes people who had no events at import, not only histories emptied by
#' suppression. Sensitive labels are patient-level and must be complete. This
#' representation supports the sequence-knowledge TLKC implementation; it is not
#' the multidimensional, event-sensitive representation required by FCLA/HALT.
#' @param data Canonical id,time,value event data, possibly zero rows.
#' @param subjects Data frame with unique character id and sensitive columns.
#' @param time_width Public width of emitted time bins.
#' @return PRIVATE la_event_cohort. Never publish the source object.
#' @export
event_cohort <- function(data,subjects,time_width=1) {
  scalar(time_width,"time_width")
  if(!is.data.frame(subjects)||!all(c("id","sensitive") %in% names(subjects))||!nrow(subjects))
    stop("Provide the complete subject roster with id and sensitive.")
  s<-data.frame(id=as.character(subjects$id),sensitive=as.character(subjects$sensitive))
  if(anyNA(s)||any(!nzchar(s$id))||any(!nzchar(s$sensitive))||anyDuplicated(s$id)) stop("Invalid complete roster.")
  if(!is.data.frame(data)||!all(c("id","time","value") %in% names(data))) stop("Provide id/time/value events.")
  if(nrow(data)) {
    d<-la_data(data,"events")$data
    if(!all(d$id %in% s$id)) stop("Events include people outside the declared cohort.")
  } else d<-data.frame(id=character(),time=numeric(),value=character())
  bins<-floor(d$time/time_width);lo<-bins*time_width;hi<-lo+time_width
  if(any(!is.finite(c(lo,hi)))||any(hi<=lo)) stop("Invalid time-bin arithmetic.")
  e<-data.frame(id=d$id,position=as.integer(stats::ave(seq_len(nrow(d)),d$id,FUN=seq_along)),
    event=d$value,time_lower=lo,time_upper=hi)
  structure(list(subjects=s,events=e,origin_times=d$time,time_width=time_width,
    scope="PRIVATE complete event cohort; includes originally event-free people"),class="la_event_cohort")
}
tlkc_source <- function(x) {
  if(!inherits(x,c("la_event_cohort","la_tlkc_release"))) stop("Require event_cohort or TLKC release.")
  y<-x;class(y)<-"la_pattern_release";validate_pattern_release(y)
}
sequence_contains <- function(a,b) {
  # Does a contain b as a noncontiguous ordered subsequence?
  if(!length(b)) return(TRUE)
  j<-1L
  for(v in a) if(v==b[j]) { j<-j+1L;if(j>length(b)) return(TRUE) }
  FALSE
}
enumerate_sequence_support <- function(sequences,max_patterns,max_length=Inf,min_support=1) {
  scalar(max_patterns,"max_patterns",1,TRUE,FALSE);patterns<-list(); supports<-list()
  visit<-function(ids,ends,prefix) {
    if(length(prefix)>=max_length) return(invisible(NULL))
    candidates<-sort(unique(unlist(lapply(seq_along(ids),function(j) {
      s<-sequences[[ids[j]]];if(ends[j]>=length(s)) integer() else s[seq.int(ends[j]+1L,length(s))]
    }),use.names=FALSE)))
    for(token in candidates) {
      child_ids<-child_ends<-integer()
      for(j in seq_along(ids)) {
        s<-sequences[[ids[j]]];where<-which(s==token & seq_along(s)>ends[j])
        if(length(where)) {child_ids<-c(child_ids,ids[j]);child_ends<-c(child_ends,where[1])}
      }
      if(length(child_ids)<min_support) next
      if(length(patterns)>=max_patterns) stop("Pattern budget exhausted; no partially verified release is returned.")
      p<-c(prefix,token);patterns[[length(patterns)+1L]]<<-p;supports[[length(supports)+1L]]<<-child_ids
      visit(child_ids,child_ends,p)
    }
  }
  visit(seq_along(sequences),rep(0L,length(sequences)),integer())
  list(patterns=patterns,supports=supports)
}
tlkc_scan <- function(source,k,L,confidence,max_patterns,knowledge="sequence") {
  scalar(k,"k",2,TRUE,FALSE);scalar(L,"L",1,TRUE,FALSE);scalar(confidence,"confidence")
  if(confidence>1||nrow(source$subjects)<k) stop("Require confidence <= 1 and cohort size >= k.")
  keys<-if(knowledge=="relative") vapply(seq_len(nrow(source$events)),function(i)
    paste(as.integer(serialize(list(source$events$event[i],source$events$time_lower[i]),NULL,version=2)),collapse=","),character(1)) else source$events$event
  symbols<-sort(unique(keys));tokens<-match(keys,symbols)
  seqs<-lapply(source$subjects$id,function(id) tokens[source$events$id==id])
  full<-enumerate_sequence_support(seqs,max_patterns,max_length=L)
  sa<-source$subjects$sensitive;levels<-sort(unique(sa))
  bad<-vapply(seq_along(full$patterns),function(i) {
    if(length(full$patterns[[i]])>L) return(FALSE)
    ids<-full$supports[[i]];q<-tabulate(match(sa[ids],levels),length(levels))/length(ids)
    length(ids)<k || any(q>confidence)
  },logical(1))
  list(full=full,bad=bad,sequences=seqs,symbols=symbols,tokens=tokens)
}

#' Audit bounded positive sequence knowledge with absolute attribute confidence
#'
#' Sequence-only background knowledge of up to L event labels; it does not
#' include exact time, absence, length, external covariates or repeated releases.
#' This differs from the relative attribute bound of audit_event_patterns.
#' Complete enumeration errors when its budget is exhausted. Private output.
#' @param x Event cohort or TLKC release.
#' @param k,L,confidence Bounds; NULL uses release metadata.
#' @param max_patterns Full sequence enumeration budget.
#' @return PRIVATE audit with complete/passed and pattern counts.
#' @export
audit_tlkc <- function(x,k=NULL,L=NULL,confidence=NULL,max_patterns=100000L) {
  source<-tlkc_source(x)
  if(is.null(k)) k<-x$privacy$k
  if(is.null(L)) L<-x$privacy$L
  if(is.null(confidence)) confidence<-x$privacy$confidence
  mode<-if(is.null(x$privacy$knowledge_mode)) "sequence" else x$privacy$knowledge_mode
  scan<-tlkc_scan(source,k,L,confidence,max_patterns,mode)
  list(complete=TRUE,passed=!any(scan$bad),checked_patterns=sum(lengths(scan$full$patterns)<=L),
    violating_patterns=sum(scan$bad),scope=paste("PRIVATE positive",mode,"subsequence audit; no absence/length/external knowledge"))
}

tlkc_suppression <- function(scan,theta,cohort_size,max_patterns) {
  p<-scan$full$patterns;support<-scan$full$supports
  minimal<-integer()
  for(i in which(scan$bad)[order(lengths(p)[scan$bad])])
    if(!any(vapply(minimal,function(j) sequence_contains(p[[i]],p[[j]]),logical(1)))) minimal<-c(minimal,i)
  # No violating pattern means no token needs removal; utility mining cannot
  # alter that result and can be exponential for long repeated histories.
  if(!length(minimal)) return(integer())
  frequent_patterns<-enumerate_sequence_support(scan$sequences,max_patterns,min_support=ceiling(theta*cohort_size))$patterns
  maximal<-integer()
  for(i in order(-lengths(frequent_patterns)))
    if(!any(vapply(maximal,function(j) sequence_contains(frequent_patterns[[j]],frequent_patterns[[i]]),logical(1)))) maximal<-c(maximal,i)
  removed<-integer()
  while(length(minimal)) {
    candidates<-sort(unique(unlist(p[minimal],use.names=FALSE)))
    score<-vapply(candidates,function(token) {
      pg<-sum(vapply(p[minimal],function(s) token %in% s,logical(1)))
      ul<-sum(vapply(frequent_patterns[maximal],function(s) token %in% s,logical(1)))
      pg/(ul+1)
    },numeric(1))
    token<-candidates[which.max(score)];removed<-c(removed,token)
    minimal<-minimal[!vapply(p[minimal],function(s) token %in% s,logical(1))]
    maximal<-maximal[!vapply(frequent_patterns[maximal],function(s) token %in% s,logical(1))]
  }
  removed
}

#' Apply the sequence-knowledge TLKC suppression algorithm
#'
#' Implements Algorithm 1 of Rafiei, Wagner and van der Aalst: enumerate minimal
#' violating traces (MVT), maximal frequent traces (MFT), and greedily suppress
#' the token maximising PG/(UL+1). Length-bounded violation and support-pruned
#' frequent mining replace the paper's mining
#' optimisation; budgets fail closed. The sequence and relative-time knowledge
#' modes are supported; set/multiset modes are not. Empty histories retain the
#' complete original roster. The final sequence contract is exhaustively checked.
#' @param x PRIVATE event_cohort.
#' @param k Minimum positive pattern support.
#' @param L Maximum knowledge length.
#' @param confidence Maximum sensitive-category posterior, in (0,1].
#' @param theta Minimum frequent-trace fraction, in (0,1].
#' @param max_patterns Enumeration budget for each mining stage and final audit.
#' @param knowledge sequence for labels only; relative for label and binned time
#'   since the original first event. Relative mode releases no absolute dates.
#' @return la_tlkc_release. Absolute times are NOT protected in sequence mode;
#'   relative mode protects declared binned label/time-pair subsequences only. Sensitive cohort marginal is disclosed; no DP guarantee.
#' @references Rafiei, Wagner and van der Aalst, TLKC-Privacy Model for Process
#'   Mining. https://www.vdaalst.com/publications/p1153.pdf
#' @export
anonymize_tlkc <- function(x,k=5L,L=2L,confidence=.8,theta=.1,max_patterns=100000L,knowledge=c("sequence","relative")) {
  if(!inherits(x,"la_event_cohort")) stop("Require original event_cohort.")
  knowledge<-match.arg(knowledge)
  source<-tlkc_source(x)
  if(knowledge=="relative" && nrow(source$events)) {
    if(is.null(x$origin_times)||length(x$origin_times)!=nrow(source$events)) stop("Reimport raw events for relative-time TLKC.")
    relative<-tlkc_original_relative_times(x,source)
    source$events$time_lower<-floor(relative/x$time_width)*x$time_width
    source$events$time_upper<-source$events$time_lower+x$time_width
  }
  scalar(theta,"theta");if(theta>1) stop("theta must be <= 1.")
  scan<-tlkc_scan(source,k,L,confidence,max_patterns,knowledge)
  removed<-tlkc_suppression(scan,theta,nrow(source$subjects),max_patterns)
  keep<-!scan$tokens %in% removed
  e<-source$events[keep,,drop=FALSE];s<-source$subjects
  permutation<-sample.int(nrow(s));s<-s[permutation,,drop=FALSE];old<-s$id;s$id<-paste0("r",seq_len(nrow(s)))
  e$id<-s$id[match(e$id,old)];e<-e[order(match(e$id,s$id),e$position),,drop=FALSE]
  if(nrow(e)) e$position<-as.integer(stats::ave(seq_len(nrow(e)),e$id,FUN=seq_along))
  rownames(s)<-rownames(e)<-NULL
  out<-structure(list(subjects=s,events=e,method="tlkc_seq",
    privacy=list(k=k,L=L,confidence=confidence,knowledge_mode=knowledge,knowledge=paste(knowledge,"positive subsequences only; no absence/length/external knowledge or DP")),
    parameters=list(theta=theta,time_width=x$time_width)),class="la_tlkc_release")
  out$verification<-audit_tlkc(out,max_patterns=max_patterns)
  if(!out$verification$passed) stop("Final TLKC verification failed; no release returned.")
  out
}

# Validation canonicalises events by roster/position; align their raw clocks too.
tlkc_original_relative_times <- function(x,source) {
 t<-x$origin_times
 if(!is.numeric(t)||is.complex(t)||length(t)!=nrow(x$events)||any(!is.finite(t))) stop('Require complete finite raw source clocks.')
 at<-order(match(x$events$id,x$subjects$id),x$events$position)
 t<-t[at]
 t-stats::ave(t,source$events$id,FUN=min)
}
