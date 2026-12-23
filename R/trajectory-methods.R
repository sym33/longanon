#' Microaggregate complete numeric trajectories using temporal distances
#'
#' Native fixed-size MDAV with Euclidean or short-time-series (STS) distance.
#' STS compares slopes over the actual common time grid. Patient-specific grids
#' must first be explicitly modelled/interpolated; no interpolation is performed
#' here. The terminal remainder is merged so no group is smaller than k.
#' This implements a documented MDAV tail convention, not a literal transcription
#' of the ambiguous terminal condition printed in Nin and Torra's pseudocode.
#' @param x Numeric regular or irregular la_data with an identical time grid.
#' @param k Minimum group size, at least two.
#' @param distance Euclidean values or sts slopes.
#' @param return_audit FALSE returns only the release. TRUE returns a PRIVATE
#'   list release,audit containing original-person origin sets; never publish audit.
#' @return Individual la_release (or separate PRIVATE release/audit list) with checked full-curve k
#'   multiplicity. No DP, attribute-diversity or repeated-release guarantee.
#' @references Nin and Torra (2006), Extending Microaggregation Procedures for
#'   Time Series Protection. https://www.iiia.csic.es/media/filer_public/22/79/2279d3d9-0662-427a-8b84-60693109ef8a/iiia-2006-1368.pdf
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:8,each=4),time=rep(0:3,8),value=1:32))
#' anonymize_trajectories(x,k=2,distance="sts")
anonymize_trajectories <- function(x,k=5L,distance=c("euclidean","sts"),return_audit=FALSE) {
  if(!is.logical(return_audit)||length(return_audit)!=1||is.na(return_audit)) stop("return_audit must be TRUE or FALSE.")
  x <- assert_data(x,c("regular","irregular")); distance <- match.arg(distance)
  scalar(k,"k",2,TRUE,FALSE)
  parts <- split(x$data,x$data$id); grid <- parts[[1]]$time
  if(length(grid)<2L || !all(vapply(parts,function(d) identical(d$time,grid),logical(1))))
    stop("Require one identical grid per patient; explicitly regularise differing grids first.")
  values <- do.call(rbind,lapply(parts,`[[`,"value")); n <- nrow(values)
  if(k>n) stop("k exceeds cohort size.")
  features <- if(distance=="sts") sweep(values[,-1L,drop=FALSE]-values[,-ncol(values),drop=FALSE],
    2,diff(grid),"/") else values
  if(any(!is.finite(features))) stop("Temporal distance overflow; rescale inputs.")
  scale <- max(abs(features)); if(scale>0) features <- features/scale
  remaining <- seq_len(n); groups <- list()
  nearest <- function(anchor,ids) ids[order(rowSums(sweep(features[ids,,drop=FALSE],2,
    features[anchor,])^2),ids)][seq_len(k)]
  while(length(remaining)>=3L*k) {
    centered <- sweep(features[remaining,,drop=FALSE],2,colMeans(features[remaining,,drop=FALSE]))
    a <- remaining[which.max(rowSums(centered^2))]
    b <- remaining[which.max(rowSums(sweep(features[remaining,,drop=FALSE],2,features[a,])^2))]
    ga <- nearest(a,remaining); remaining <- setdiff(remaining,ga)
    # In a degenerate tied geometry b may already have been assigned.
    if(!b %in% remaining) b <- remaining[1]
    gb <- nearest(b,remaining); remaining <- setdiff(remaining,gb)
    groups <- c(groups,list(ga,gb))
  }
  if(length(remaining)>=2L*k) {
    centered <- sweep(features[remaining,,drop=FALSE],2,colMeans(features[remaining,,drop=FALSE]))
    a <- remaining[which.max(rowSums(centered^2))]
    g <- nearest(a,remaining); groups <- c(groups,list(g)); remaining <- setdiff(remaining,g)
  }
  groups <- c(groups,list(remaining))
  stopifnot(all(lengths(groups)>=k),identical(sort(unlist(groups)),seq_len(n)))
  out <- do.call(rbind,lapply(groups,function(g)
    matrix(rep(colMeans(values[g,,drop=FALSE]),each=length(g)),nrow=length(g))))
  permutation<-sample.int(n)
  out <- out[permutation,,drop=FALSE]
  d <- data.frame(id=rep(paste0("r",seq_len(n)),each=length(grid)),time=rep(grid,n),value=as.vector(t(out)))
  r <- release(d,x$type,paste0("native_mdav_",distance),
    list(k=k,scope="k multiplicity of complete emitted curves only; no DP or attribute protection"),
    list(k=k,distance=distance,tail_convention="two-anchor MDAV with terminal minimum-k groups"))
  if(audit_signatures(r)$minimum_multiplicity<k) stop("Complete trajectory verification failed.")
  if(return_audit) {
    origin<-unlist(lapply(groups,function(g) rep(list(names(parts)[g]),length(g))),recursive=FALSE)
    origin<-origin[permutation];names(origin)<-paste0("r",seq_len(n))
    return(list(release=r,audit=list(origins=origin,scope="PRIVATE original-person sets; never publish audit with release")))
  }
  r
}

#' Shift patient timelines and optionally truncate a public release window
#'
#' A common offset is drawn independently for each patient. Date shifting alone
#' does not establish anonymity: gaps can identify people. Optional truncation
#' follows the shift-and-truncate construction on a complete public source window:
#' source times in `[a,b]`, shifts in `[0,w)`, released times in `[a+w,b]`. Times outside
#' the release window disappear, and the full roster retains empty histories.
#' No general identity, sensitive-attribute or DP guarantee is asserted. A real
#' clinical source window may be incomplete for other reasons; that is not fixed.
#' @param x A numeric or event la_data.
#' @param width Positive public shift range in the input's time unit.
#' @param window NULL for simple shifting; otherwise public source boundaries.
#' @return la_timeline_release with canonical data and release-local roster.
#'   No source identifiers, offsets or source-to-release mapping are returned.
#' @references Hripcsak et al. (2016), doi:10.1093/jamia/ocw001.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:4,each=3),time=rep(c(0,5,10),4),value=1:12))
#' shift_timelines(x,width=2,window=c(0,10))
shift_timelines <- function(x,width,window=NULL) {
  x <- assert_data(x); scalar(width,"width")
  if(!is.null(window) && (!is.numeric(window)||length(window)!=2L||any(!is.finite(window))||
    diff(window)<=width||any(x$data$time<window[1]|x$data$time>window[2])))
    stop("Provide public source boundaries covering all events with span greater than width.")
  ids <- unique(x$data$id); offsets <- stats::runif(length(ids),0,width)
  d <- x$data; d$time <- d$time+offsets[match(d$id,ids)]
  if(any(!is.finite(d$time))) stop("Shift overflow; rescale time units.")
  if(!is.null(window)) d <- d[d$time>=window[1]+width & d$time<=window[2],,drop=FALSE]
  local <- paste0("r",sample.int(length(ids)))
  d$id <- local[match(d$id,ids)]; d <- d[order(d$id,d$time),,drop=FALSE]; rownames(d)<-NULL
  structure(list(data=d,subjects=data.frame(id=sort(local)),type=x$type,
    method=if(is.null(window)) "patient_date_shift" else "shift_and_truncate",
    parameters=list(width=width,source_window=window,
      release_window=if(is.null(window)) NULL else c(window[1]+width,window[2])),
    privacy=list(scope="Temporal masking only; no general anonymity or DP guarantee")),class="la_timeline_release")
}

#' Variable-size MDAV for complete numeric patient vectors
#'
#' The centroid is fixed once. Groups start with k nearest records around the
#' farthest unassigned record; at most k-1 more records are admitted when their
#' minimum within-group distance is less than gamma times their nearest other
#' unassigned-record distance. A terminal remainder joins the nearest existing
#' group, using minimum member distance. This last distance convention is made
#' explicit because source descriptions do not uniquely specify it.
#' @param x Numeric la_data on one identical grid per patient.
#' @param k Minimum group size.
#' @param gamma Positive public growth threshold.
#' @return Individual la_release, checked for full-curve k multiplicity.
#' @references Solanas and Martinez-Balleste, V-MDAV (2006); algorithm also
#'   described in Privacy in Statistical Databases: k-Anonymity Through
#'   Microaggregation. https://crises-deim.urv.cat/web/docs/publications/conferences/208.pdf
#' @export
anonymize_vmdav <- function(x,k=5L,gamma=.2) {
  x<-assert_data(x,c("regular","irregular"));scalar(k,"k",2,TRUE,FALSE);scalar(gamma,"gamma")
  parts<-split(x$data,x$data$id);grid<-parts[[1]]$time
  if(!all(vapply(parts,function(d) identical(d$time,grid),logical(1)))) stop("Require identical patient grids.")
  values<-do.call(rbind,lapply(parts,`[[`,"value"));n<-nrow(values)
  if(n<k) stop("k exceeds subject count.")
  scale<-max(abs(values));z<-if(scale>0) values/scale else values
  distances<-as.matrix(stats::dist(z));center<-colMeans(z)
  from_center<-rowSums(sweep(z,2,center)^2)
  remaining<-seq_len(n);groups<-list()
  while(length(remaining)>=k) {
    anchor<-remaining[which.max(from_center[remaining])]
    g<-remaining[order(distances[anchor,remaining],remaining)][seq_len(k)]
    remaining<-setdiff(remaining,g)
    for(j in seq_len(k-1L)) {
      if(!length(remaining)) break
      into<-vapply(remaining,function(i) min(distances[i,g]),numeric(1))
      chosen<-which.min(into);candidate<-remaining[chosen];others<-setdiff(remaining,candidate)
      outside<-if(length(others)) min(distances[candidate,others]) else Inf
      if(into[chosen]<gamma*outside) {g<-c(g,candidate);remaining<-others} else break
    }
    groups<-c(groups,list(g))
  }
  if(length(remaining)) for(i in remaining) {
    closest<-which.min(vapply(groups,function(g) min(distances[i,g]),numeric(1)))
    groups[[closest]]<-c(groups[[closest]],i)
  }
  if(!all(lengths(groups)>=k)) stop("Invalid variable-size partition.")
  out<-do.call(rbind,lapply(groups,function(g)
    matrix(rep(colMeans(values[g,,drop=FALSE]),each=length(g)),nrow=length(g))))
  out<-out[sample.int(n),,drop=FALSE]
  r<-release(data.frame(id=rep(paste0("r",seq_len(n)),each=length(grid)),
    time=rep(grid,n),value=as.vector(t(out))),x$type,"vmdav_minmember_tail",
    list(k=k,scope="k multiplicity of complete curves only; no attribute or DP guarantee"),
    list(k=k,gamma=gamma,tail_distance="minimum member distance; explicit convention"))
  if(audit_signatures(r)$minimum_multiplicity<k) stop("Complete curve verification failed.")
  r
}
