safe_correlation <- function(x,y) {
  if(length(x)<2L||length(x)!=length(y)) return(NA_real_)
  sx <- max(abs(x)); sy <- max(abs(y))
  if(sx==0||sy==0) return(NA_real_)
  x <- x/sx; y <- y/sy
  x <- x-mean(x); y <- y-mean(y)
  denom <- sqrt(sum(x^2)*sum(y^2))
  if(!is.finite(denom)||denom==0) return(NA_real_)
  max(-1,min(1,sum(x*y)/denom))
}

#' Evaluate channelwise utility and joint lagged dependence
#'
#' A PRIVATE audit combining per-channel evaluate_release metrics, joint
#' within-patient lagged correlations, mean-curve correlations, and scalar analysis
#' callbacks on canonical wide data. Positive lag h means channel b at t+h is
#' compared with channel a at t. Correlations are computed per subject before
#' averaging, never by joining different subjects or pooling their rows.
#' Valid-subject and overlapping-time counts accompany undefined correlations.
#' Aggregate releases cannot assess the distribution of patient-level coupling;
#' those rows are marked not_comparable_aggregate. Mean-curve coupling remains a
#' separate descriptive target. No inferential calibration or privacy certificate.
#' @param original A la_panel.
#' @param released A compatible la_panel_release with the same channels/grid.
#' @param lags Distinct integer lags with absolute value less than grid length.
#' @param analyses Uniquely named scalar functions of canonical wide data.
#' @return List with channel_metrics, cross_correlations, mean_curve_correlations,
#'   analyses, aggregate flag and private scope. Correlation differences are
#'   released minus original. Constant profiles yield NA and explicit counts.
#' @export
#' @examples
#' x <- la_panel(data.frame(id=rep(1:6,each=4),time=rep(1:4,6),a=1:24,b=24:1),c("a","b"))
#' evaluate_panel(x,anonymize_panel(x,2),lags=c(-1,0,1))$cross_correlations
evaluate_panel <- function(original,released,lags=0L,analyses=list()) {
  x <- assert_panel(original); r <- validate_panel_release(released)
  validate_analyses(analyses)
  if(!identical(x$channels,r$channels)) stop("Panel channels/order must match.")
  grid <- unique(x$data$time); target <- unique(r$data$time); tt <- length(grid)
  if(length(target)!=tt||!all(grid==target)) stop("Panel grids must match.")
  validate_panel_lags(lags,tt)
  aggregate <- r$output_unit=="aggregate"
  channels <- list()
  for(ch in x$channels) {
    a <- la_data(x$data,"regular",value=ch)
    b <- data.frame(id=r$data$id,time=r$data$time,value=r$data[[ch]])
    component <- release(b,"regular",if(aggregate) "dp_projected_mean" else "panel_component",
      r$privacy,r$parameters)
    channels[[length(channels)+1L]] <- cbind(channel=ch,evaluate_release(a,component)$metrics)
  }
  a <- panel_matrix(x); b <- panel_matrix(la_panel(r$data,r$channels))
  pairs <- utils::combn(x$channels,2L)
  rows <- list(); mean_rows <- list()
  avg <- function(v) if(all(is.na(v))) NA_real_ else mean(v,na.rm=TRUE)
  for(p in seq_len(ncol(pairs))) for(h in lags) {
    first <- match(pairs[1L,p],x$channels); second <- match(pairs[2L,p],x$channels)
    left <- if(h>=0) seq_len(tt-h) else seq.int(1L-h,tt)
    right <- left+h
    calculate <- function(m) {
      aa <- m[,(first-1L)*tt+left,drop=FALSE]
      bb <- m[,(second-1L)*tt+right,drop=FALSE]
      v <- vapply(seq_len(nrow(m)),function(i) safe_correlation(aa[i,],bb[i,]),numeric(1))
      list(values=v,mean_curve=safe_correlation(colMeans(aa),colMeans(bb)))
    }
    av <- calculate(a); bv <- calculate(b)
    row <- data.frame(channel_a=pairs[1L,p],channel_b=pairs[2L,p],lag=h,
      overlapping_times=length(left),original=avg(av$values),released=avg(bv$values),
      original_valid_subjects=sum(is.finite(av$values)),released_valid_subjects=sum(is.finite(bv$values)))
    row$difference <- row$released-row$original
    row$status <- if(is.finite(row$difference)) "ok" else "undefined"
    if(aggregate) {
      row$released <- NA_real_; row$difference <- NA_real_; row$status <- "not_comparable_aggregate"
    }
    rows[[length(rows)+1L]] <- row
    mean_row <- data.frame(channel_a=pairs[1L,p],channel_b=pairs[2L,p],lag=h,
      overlapping_times=length(left),original=av$mean_curve,released=bv$mean_curve,
      difference=bv$mean_curve-av$mean_curve)
    mean_row$status <- if(is.finite(mean_row$difference)) "ok" else "undefined"
    mean_rows[[length(mean_rows)+1L]] <- mean_row
  }
  list(channel_metrics=do.call(rbind,channels),cross_correlations=do.call(rbind,rows),
    mean_curve_correlations=do.call(rbind,mean_rows),
    analyses=analyse_pair(analyses,x$data,r$data),aggregate=aggregate,
    scope="PRIVATE descriptive multichannel audit; not covered by release privacy and not an anonymity certificate.")
}

validate_panel_lags <- function(lags,tt) {
  if(!is.numeric(lags)||is.complex(lags)||!length(lags)||any(!is.finite(lags))||
     anyDuplicated(lags)||any(lags!=floor(lags))||any(abs(lags)>=tt))
    stop("Provide distinct integer lags with abs(lag) < grid length.")
  invisible(lags)
}
