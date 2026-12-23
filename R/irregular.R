#' Explicitly interpolate irregular curves on a public grid
#'
#' Linear interpolation is a modelling assumption. No extrapolation or automatic
#' grid selection is allowed. Each subject must have at least two points and
#' cover the grid. Interpolation intervals exceeding max_gap are rejected when
#' they contain a requested point. This transformation alone provides no privacy.
#' @param x Irregular la_data.
#' @param grid Public finite equally spaced increasing numeric grid.
#' @param max_gap Largest permitted interpolation interval, positive or Inf.
#' @return A regular la_data with private identifiers preserved for internal use.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:4,each=3),time=rep(c(0,2,5),4),value=1:12)
#' interpolate_curves(la_data(d,"irregular"),grid=0:5,max_gap=3)
interpolate_curves <- function(x, grid, max_gap=Inf) {
  x <- assert_data(x,"irregular")
  if(!is.numeric(grid)||is.complex(grid)||length(grid)<2L||any(!is.finite(grid))||
     is.unsorted(grid,strictly=TRUE)||
     max(abs(diff(grid)-diff(grid)[1L]))>1e-8*max(1,abs(diff(grid)[1L])))
    stop("grid must be public, increasing, finite and equally spaced.")
  if(!is.numeric(max_gap)||is.complex(max_gap)||length(max_gap)!=1L||is.na(max_gap)||max_gap<=0)
    stop("max_gap must be positive.")
  parts <- split(x$data,x$data$id)
  out <- lapply(parts,function(d) {
    if(nrow(d)<2L||min(grid)<min(d$time)||max(grid)>max(d$time))
      stop("Every subject must have two points and cover the public grid.")
    interval <- findInterval(grid,d$time,all.inside=TRUE)
    exact <- grid %in% d$time
    if(any(!exact & diff(d$time)[interval]>max_gap))
      stop("An interpolation interval exceeds max_gap.")
    data.frame(id=d$id[1],time=grid,
      value=stats::approx(d$time,d$value,xout=grid,rule=1,ties="ordered")$y)
  })
  la_data(do.call(rbind,out),"regular")
}

#' Release a DP mean of irregular curves on a public grid
#'
#' Applies explicit linear interpolation, then dp_mean_curve. The domain consists
#' of trajectories covering the public grid and meeting max_gap. All release
#' parameters, including interpolation rules, must be fixed publicly. Rejection
#' or error messages are not DP outputs. Observation times and record lengths
#' are not released. The result is a regular aggregate of interpolated curves.
#' @param x Irregular la_data.
#' @param grid Public regular grid.
#' @param max_gap Maximum interpolation interval.
#' @param epsilon,delta,bound,components,public_n Parameters of dp_mean_curve.
#' @return A regular la_release. Evaluate against the explicitly interpolated
#'   original, not raw irregular points.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:4,each=3),time=rep(c(0,2,5),4),value=1:12)
#' dp_irregular_mean(la_data(d,"irregular"),0:5,3,.5,1e-6,20,3,4)
dp_irregular_mean <- function(x, grid, max_gap=Inf, epsilon, delta, bound,
                              components, public_n) {
  regular <- interpolate_curves(x,grid,max_gap)
  r <- dp_mean_curve(regular,epsilon,delta,bound,components,public_n,grid)
  r$parameters$interpolation <- "linear, without extrapolation"
  r$parameters$max_gap <- max_gap
  r
}

#' Microaggregate irregular curves through explicit public-grid interpolation
#'
#' For functional measurements whose interpolation is scientifically meaningful,
#' regularises each curve on a fixed grid, then groups and averages complete
#' curves. Output records all have the same grid. Original sampling schedules
#' and observation counts are intentionally not preserved. This avoids the
#' exact-signature sparsity problem but introduces interpolation and averaging
#' bias. All subjects must cover the chosen grid; extrapolation is forbidden.
#' The result has irregular type so it can be compared with the original numeric
#' records; a common grid is a valid special case of an irregular representation.
#' @param x Irregular la_data.
#' @param grid Public regular target grid.
#' @param k Minimum full-trajectory multiplicity.
#' @param max_gap Maximum permitted interpolation interval.
#' @return An irregular la_release with common-grid mean curves and no ID map.
#' @export
#' @examples
#' d <- data.frame(id=rep(1:6,each=3),time=rep(c(0,2,5),6),value=1:18)
#' anonymize_irregular_curves(la_data(d,"irregular"),0:5,k=2,max_gap=3)
anonymize_irregular_curves <- function(x,grid,k=5L,max_gap=Inf) {
  regular <- interpolate_curves(x,grid,max_gap)
  r <- anonymize_curves(regular,k)
  r$type <- "irregular"
  r$method <- "interpolated_curve_microaggregation"
  r$parameters$interpolation <- "linear, without extrapolation"
  r$parameters$max_gap <- max_gap
  r
}
