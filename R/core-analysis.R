#' Quantify ordered progression without imputing generalized categories
#'
#' For each released history, definite means some ordered pair certainly has
#' the specified from/to states; possible means at least one pair is compatible.
#' These are bounds on the RELEASED history only. Deleted source events are not
#' recovered, and the bounds are not confidence intervals for source prevalence.
#' Exact source prevalence is computed by the same function on original leaves.
#' @param x longitudinal_sequences or a hierarchy-coded sequence release.
#' @param state Name of hierarchy-coded state QID.
#' @param from,to Public leaf state codes for the ordered subsequence.
#' @param time Optional hierarchy-coded temporal QID.
#' @param max_gap Optional positive maximum elapsed time, in time_bounds units.
#' @param time_bounds Public data frame code,lower,upper for every time leaf.
#'   Generalized nodes use conservative hulls; no midpoint substitution.
#' @return Named proportions definite, possible, ambiguity, event retention counts.
#' @export
progression_bounds <- function(x,state,from,to,time=NULL,max_gap=NULL,time_bounds=NULL) {
  if(!is.list(x)||is.null(x$hierarchies[[state]])||!all(c("id","position",state) %in% names(x$data))||is.null(x$subjects$id))
    stop("Require hierarchy-coded histories and the complete subject roster.")
  h<-generalization_hierarchy(x$hierarchies[[state]]$edges)
  if(length(from)!=1L||length(to)!=1L||!from %in% h$leaves||!to %in% h$leaves||from==to) stop("Declare distinct public from/to leaves.")
  ids<-as.character(x$subjects$id)
  if(!length(ids)||anyNA(ids)||anyDuplicated(ids)||!all(x$data$id %in% ids)||anyNA(x$data[state])) stop("Invalid roster or states.")
  codes<-as.character(x$data[[state]]);if(!all(codes %in% names(h$descendants))) stop("Unknown state code.")
  timed<-!is.null(time)
  if(timed) {
    scalar(max_gap,"max_gap")
    if(length(time)!=1L||is.null(x$hierarchies[[time]])||!time %in% names(x$data)) stop("Declare a temporal QID hierarchy.")
    ht<-generalization_hierarchy(x$hierarchies[[time]]$edges)
    if(!is.data.frame(time_bounds)||!all(c("code","lower","upper") %in% names(time_bounds))||
      anyNA(time_bounds)||anyDuplicated(time_bounds$code)||!setequal(as.character(time_bounds$code),ht$leaves)||
      !is.numeric(time_bounds$lower)||!is.numeric(time_bounds$upper)||
      any(!is.finite(c(time_bounds$lower,time_bounds$upper)))||any(time_bounds$upper<time_bounds$lower)) stop("Complete public finite time-leaf bounds required.")
    temporal<-lapply(ht$descendants,function(leaves) {
      rows<-match(leaves,as.character(time_bounds$code));c(min(time_bounds$lower[rows]),max(time_bounds$upper[rows]))
    })
    if(!all(as.character(x$data[[time]]) %in% names(temporal))) stop("Unknown temporal QID code.")
  } else if(!is.null(max_gap)||!is.null(time_bounds)) stop("Specify time with its bounds and maximum gap.")
  bounds<-vapply(ids,function(id) {
    d<-x$data[x$data$id==id,,drop=FALSE];d<-d[order(d$position),,drop=FALSE]
    if(timed) {
      definite<-possible<-FALSE
      if(nrow(d)>1) for(j in 2:nrow(d)) for(i in seq_len(j-1L)) {
        a<-h$descendants[[as.character(d[[state]][i])]];b<-h$descendants[[as.character(d[[state]][j])]]
        ta<-temporal[[as.character(d[[time]][i])]];tb<-temporal[[as.character(d[[time]][j])]]
        possible<-possible||(from %in% a&&to %in% b&&tb[2]>=ta[1]&&max(0,tb[1]-ta[2])<=max_gap)
        definite<-definite||(identical(a,from)&&identical(b,to)&&tb[2]-ta[1]<=max_gap)
      }
      return(c(definite=definite,possible=possible))
    }
    possible<-definite<-FALSE;seen_possible<-seen_definite<-FALSE
    for(code in as.character(d[[state]])) {
      leaves<-h$descendants[[code]]
      possible<-possible||(seen_possible&&to %in% leaves)
      definite<-definite||(seen_definite&&identical(leaves,to))
      seen_possible<-seen_possible||from %in% leaves
      seen_definite<-seen_definite||identical(leaves,from)
    }
    c(definite=definite,possible=possible)
  },logical(2))
  c(definite=mean(bounds[1,]),possible=mean(bounds[2,]),ambiguity=mean(bounds[2,]-bounds[1,]),
    subjects=length(ids),events=nrow(x$data),empty_histories=sum(!ids %in% x$data$id))
}

#' Descriptive temporal summaries for individual numeric trajectories
#'
#' Uses actual observation times; no extrapolation or silent time averaging.
#' Slopes use within-person OLS, AUC uses the trapezoid rule, roughness is the
#' time-weighted squared first derivative. These describe the observed window;
#' mean_span exposes changes in support. No post-anonymisation inference promise.
#' @param data Canonical id,time,value data frame or numeric la_data/release.
#' @return Named cohort summaries, including between-person slope variance.
#' @export
trajectory_summary <- function(data) {
  d<-if(is.data.frame(data)) data else data$data
  if(!is.data.frame(d)||!all(c("id","time","value") %in% names(d))||!nrow(d)||anyNA(d[c("id","time","value")])||
     !is.numeric(d$time)||!is.numeric(d$value)||any(!is.finite(c(d$time,d$value)))) stop("Require complete finite numeric trajectories.")
  parts<-split(d,as.character(d$id))
  z<-vapply(parts,function(p) {
    p<-p[order(p$time),];dt<-diff(p$time)
    if(nrow(p)<2L||any(dt<=0)) stop("Each person needs at least two distinct ordered times.")
    centered<-p$time-mean(p$time)
    c(slope=sum(centered*(p$value-mean(p$value)))/sum(centered^2),
      auc=sum(dt*(utils::head(p$value,-1)+utils::tail(p$value,-1))/2),
      roughness=sum(diff(p$value)^2/dt)/sum(dt),span=sum(dt))
  },numeric(4))
  if(ncol(z)<2L) stop("Need two people for cohort variability.")
  c(mean_slope=mean(z[1,]),slope_variance=stats::var(z[1,]),mean_auc=mean(z[2,]),
    auc_variance=stats::var(z[2,]),mean_roughness=mean(z[3,]),mean_span=mean(z[4,]),subjects=ncol(z))
}
