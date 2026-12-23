#' Encode event histories as last-observed states on a public grid
#'
#' Each public grid point receives the last event at or before that time, or
#' initial_state if none exists. This represents a state process rather than an
#' event log: intermediate events can disappear. Choose it only where the last
#' label has an appropriate scientific interpretation. This private deterministic
#' transformation alone provides no privacy. IDs are retained internally.
#' @param x Events la_data.
#' @param grid Public finite strictly increasing numeric grid, at least one point.
#' @param initial_state Public label for time before the first event.
#' @return Events la_data with one state per subject per grid point.
#' @export
#' @examples
#' x <- la_data(data.frame(id=c(1,1),time=c(1,4),value=c("ill","well")),"events")
#' event_states(x,grid=0:5,initial_state="unknown")
event_states <- function(x,grid,initial_state="none") {
  x <- assert_data(x,"events")
  check_grid(grid)
  if(!is.character(initial_state)||length(initial_state)!=1L||is.na(initial_state)||
     !nzchar(initial_state)) stop("Provide a public initial_state label.")
  out <- lapply(split(x$data,x$data$id),function(d) {
    at <- findInterval(grid,d$time)
    states <- c(initial_state,d$value)[at+1L]
    data.frame(id=d$id[1L],time=grid,value=states)
  })
  la_data(do.call(rbind,out),"events")
}
check_grid <- function(grid) {
  if(!is.numeric(grid)||is.complex(grid)||!length(grid)||any(!is.finite(grid))||
     is.unsorted(grid,strictly=TRUE)) stop("Provide a public strictly increasing finite grid.")
  invisible(grid)
}

#' Randomise complete categorical state trajectories with local DP
#'
#' Applies k-ary randomised response independently at each public grid point,
#' spending epsilon/T per point. For r public categories, truthful output has
#' probability exp(epsilon/T)/(exp(epsilon/T)+r-1); every other category has
#' probability 1/(exp(epsilon/T)+r-1). Sequential composition gives epsilon-LDP
#' for each entire state trajectory, with fixed public grid and cohort size.
#' Membership and public cohort size are not protected. Independence of original
#' states is not required. Temporal utility can be poor at long horizons.
#' Input must already be a public-grid state representation, for example from
#' event_states. No private diagnostics are included. R's RNG and arithmetic are
#' research infrastructure, with the same deployment limitations as dp_mean_curve.
#' @param x Events la_data with exactly the public grid for each subject.
#' @param epsilon Positive whole-trajectory privacy parameter.
#' @param categories Public distinct character universe, at least two labels.
#' @param grid Public time grid.
#' @param public_n Fixed public number of subjects.
#' @return An events la_release of randomised state trajectories.
#' @references Wang et al. (2017), Locally Differentially Private Protocols for
#'   Frequency Estimation, USENIX Security.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:4,each=2),time=rep(1:2,4),
#'                         value=rep(c("ill","well"),4)),"events")
#' rr_event_states(x,1,c("ill","well"),grid=1:2,public_n=4)
rr_event_states <- function(x,epsilon,categories,grid,public_n) {
  x <- assert_data(x,"events")
  check_grid(grid); scalar(epsilon,"epsilon")
  scalar(public_n,"public_n",1,TRUE,FALSE)
  if(!is.character(categories)||length(categories)<2L||anyNA(categories)||
     any(!nzchar(categories))||anyDuplicated(categories)||
     !all(x$data$value %in% categories)) stop("Provide a public category universe covering all states.")
  parts <- split(x$data,x$data$id)
  if(length(parts)!=public_n || !all(vapply(parts,function(d)
      length(d$time)==length(grid)&&all(d$time==grid),logical(1))))
    stop("Each subject must have the fixed public grid and cohort size must match.")
  e <- epsilon/length(grid)
  if(!is.finite(e)||e<=0||e>20) stop("Require 0 < epsilon/grid length <= 20 for numerical stability.")
  # Mixture of truthful response and uniform response, algebraically equal to k-RR.
  signal <- -expm1(-e)/(1+(length(categories)-1)*exp(-e))
  d <- x$data
  replace <- stats::runif(nrow(d))>=signal
  d$value[replace] <- categories[sample.int(length(categories),sum(replace),replace=TRUE)]
  d$id <- rep(paste0("r",seq_len(public_n)),each=length(grid))
  release(d,"events","rr_event_states",
    list(scope="Mathematical epsilon-LDP for complete state trajectories; public grid and cohort",
         assurance="Textbook mechanism; standard R RNG/floating point, not security-audited",epsilon=epsilon,delta=0),
    list(categories=categories,grid=grid,public_n=public_n,per_slot_epsilon=e))
}

#' Microaggregate event times within identical label-sequence strata
#'
#' Groups records by their entire ordered label sequence, optionally after a
#' public label map. Strata smaller than k are suppressed. Within every remaining
#' stratum, numeric time vectors are microaggregated in groups of size >= k and
#' replaced by the mean time vector. All labels, sequence lengths and event counts
#' are preserved for retained subjects. Time variance and waiting-time distributions
#' can change. At least k complete released signatures coincide, but no DP,
#' sensitive-attribute or repeated-release protection is provided. This is a
#' transparent stratified microaggregation baseline, not FCLA.
#' @param x Events la_data with strictly ordered distinct times per subject.
#' @param k Minimum group size, at least two.
#' @param event_map Optional public named label map covering every event.
#' @return An events la_release, with private suppression diagnostics and no ID map.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:6,each=2),time=rep(c(1,4),6)+rep(1:6/10,each=2),
#'                 value=rep(c("admission","therapy"),6))
#' anonymize_event_times(la_data(d,"events"),k=2)
anonymize_event_times <- function(x,k=5L,event_map=NULL) {
  x <- assert_data(x,"events"); scalar(k,"k",2,TRUE,FALSE)
  d <- x$data
  if(!is.null(event_map)) {
    if(!is.character(event_map)||is.null(names(event_map))||anyDuplicated(names(event_map))||
       anyNA(event_map)||any(!nzchar(event_map))||!all(d$value %in% names(event_map)))
      stop("event_map must unambiguously cover every event.")
    d$value <- unname(event_map[d$value])
  }
  parts <- split(d,d$id)
  signature <- vapply(parts,function(z) paste(as.integer(serialize(z$value,NULL,version=2)),
                                              collapse=","),character(1))
  strata <- split(seq_along(parts),signature)
  out <- list(); counter <- 0L
  for(stratum in strata) {
    if(length(stratum)<k) next
    times <- do.call(rbind,lapply(parts[stratum],function(z) z$time))
    labels <- parts[[stratum[1L]]]$value
    for(g in curve_groups(times,k)) {
      mu <- colMeans(times[g,,drop=FALSE])
      if(any(!is.finite(mu))||is.unsorted(mu,strictly=TRUE))
        stop("Mean times overflow or collapse numerically; rescale time units.")
      ids <- paste0("r",counter+seq_along(g))
      out[[length(out)+1L]] <- data.frame(id=rep(ids,each=length(mu)),
        time=rep(mu,length(g)),value=rep(labels,length(g)))
      counter <- counter+length(g)
    }
  }
  output <- if(length(out)) do.call(rbind,out) else d[FALSE,,drop=FALSE]
  rownames(output) <- NULL
  release(output,"events","stratified_event_time_microaggregation",
    list(scope="k-anonymity of complete released labels and averaged-time signatures only",k=k),
    list(k=k,event_map=event_map))
}
