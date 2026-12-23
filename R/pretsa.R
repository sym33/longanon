#' Run the pinned original PRETSA algorithm family locally
#'
#' Explicit Python author-code adapter, not an R reimplementation. MIT source,
#' license and provenance ship with the package. This is a research adapter:
#' source-code errors and unsupported t parameters fail rather than switching
#' algorithms. Numerical t-closeness is NOT independently certified here. The
#' published resource/annotation contract is not silently promoted to patient DP.
#' @param data Event data with id, position, event, duration columns. Durations
#'   are annotations; no exact original timestamps are attached to the output.
#' @param k Minimum prefix support.
#' @param t Author-code t parameter; default .2 for PRETSA and 2 for search variants.
#' @param method pretsa, bf_pretsa or pretsa_star.
#' @param python Local Python executable with numpy, pandas, scipy and anytree.
#' @param python_path Optional local dependency directory prepended to Python path.
#' @param timeout Maximum subprocess duration in seconds.
#' @return Research annotation release with independent prefix-support check,
#'   randomized release-local IDs and explicit unverified attribute contract.
#' @export
anonymize_pretsa <- function(data,k=5L,t=NULL,method=c("pretsa","bf_pretsa","pretsa_star"),
                             python=Sys.which("python3"),python_path=NULL,timeout=30) {
  method<-match.arg(method);scalar(k,"k",2,TRUE,FALSE);scalar(timeout,"timeout")
  if(is.null(t)) t<-if(method=="pretsa") .2 else 2
  scalar(t,"t");if(method=="pretsa" && t>1) stop("Original PRETSA requires t <= 1.")
  if(method!="pretsa" && t<1) stop("Search variants use stochastic t-closeness with t >= 1.")
  required<-c("id","position","event","duration")
  if(!is.data.frame(data)||!nrow(data)||!all(required %in% names(data))||anyNA(data[required]))
    stop("Require complete id/position/event/duration rows.")
  if(!is.numeric(data$position)||any(!is.finite(data$position))||any(data$position<1)||
    any(data$position!=floor(data$position))||anyDuplicated(data[c("id","position")])||
    !is.numeric(data$duration)||any(!is.finite(data$duration))||any(data$duration<0)) stop("Invalid event positions/durations.")
  ids<-as.character(data$id);events<-as.character(data$event)
  if(any(!nzchar(ids))||any(!nzchar(events))||length(unique(ids))<k) stop("Invalid identifiers or cohort size.")
  if(length(python)!=1L||!nzchar(python)||!file.exists(python)) stop("Provide an available local Python executable.")
  if(!is.null(python_path) && (length(python_path)!=1L||!dir.exists(python_path))) stop("Invalid local Python dependency directory.")
  roster<-unique(ids);labels<-sort(unique(events));encoded_ids<-sprintf("p%08d",seq_along(roster))
  encoded_events<-sprintf("a%08d",seq_along(labels))
  d<-data.frame(case=encoded_ids[match(ids,roster)],activity=encoded_events[match(events,labels)],
    duration=data$duration,position=data$position)
  d<-d[order(d$case,d$position),];d<-d[c("case","activity","duration")]
  names(d)<-c("Case ID","Activity","Duration")
  folder<-tempfile("pretsa-private-");dir.create(folder);on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  input<-file.path(folder,"input.csv");output<-file.path(folder,"output.csv");log<-file.path(folder,"backend.log")
  utils::write.csv(d,input,row.names=FALSE)
  entry<-system.file("python","pretsa","run_adapter.py",package="longanon")
  if(!nzchar(entry)) stop("PRETSA adapter is missing from installed package.")
  random_seed<-sample.int(.Machine$integer.max,1L)
  dependency_path <- if (!is.null(python_path)) normalizePath(python_path, winslash="/")
  args <- c(entry, input, output, method, k, t, random_seed, dependency_path)
  # Keep bytecode out of the installed package directory.
  status <- system2(python, c("-B", shQuote(args)), stdout=log, stderr=log, timeout=timeout)
  if(status!=0||!file.exists(output)) {
    # Backend logs remain private; expose the failure but not source rows/keys.
    stop(paste("Original PRETSA backend failed; no release returned. Exit:",status))
  }
  out<-utils::read.csv(output,check.names=FALSE,colClasses=c("Case ID"="character","Activity"="character"))
  if(!all(c("Case ID","Activity","Duration","Event_Nr") %in% names(out))||
    anyNA(out[c("Case ID","Activity","Duration","Event_Nr")])||
    any(!out[["Case ID"]] %in% encoded_ids)||any(!out$Activity %in% encoded_events)||
    any(!is.finite(out$Duration))||any(out$Duration<0)) stop("Author backend returned invalid annotations; no release returned.")
  # Independent prefix support oracle; it does not claim full-trace multiplicity.
  counts<-list()
  for(id in unique(out[["Case ID"]])) {
    part<-out[out[["Case ID"]]==id,];part<-part[order(part$Event_Nr),]
    for(j in seq_len(nrow(part))) {
      key<-paste(part$Activity[seq_len(j)],collapse="/")
      counts[[key]]<-c(counts[[key]],id)
    }
  }
  support<-vapply(counts,function(v) length(unique(v)),integer(1))
  if(length(support)&&any(support<k)) stop("Independent prefix-support verification failed.")
  newids<-paste0("r",sample.int(length(roster)))
  result<-data.frame(id=newids[match(out[["Case ID"]],encoded_ids)],position=out$Event_Nr,
    event=labels[match(out$Activity,encoded_events)],duration=out$Duration)
  result<-result[order(result$id,result$position),,drop=FALSE];rownames(result)<-NULL
  list(events=result,subjects=data.frame(id=sort(newids)),method=paste0("author_",method),
    privacy=list(k=k,t=t,scope="Author PRETSA annotation model; independent prefix support only, no patient-DP assertion",
      attribute_verification="Author code only; not independently certified"),
    verification=list(prefix_support_passed=TRUE,minimum_prefix_support=if(length(support)) min(support) else NA_integer_),
    parameters=list(backend="pinned MIT author Python code",source=system.file("python","pretsa","PROVENANCE.json",package="longanon")))
}
