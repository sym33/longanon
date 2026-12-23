#' Evaluate patient-wise rolling one-step autoregressive forecasts
#'
#' Fits a separate AR(1) regression with intercept for each regular trajectory,
#' refitting on past observations only at every forecast origin. No test outcome
#' enters training. At least min_train observations precede every forecast.
#' Constant training lag values use the training mean. This is a simple baseline,
#' not model selection or an assessment of cross-patient transportability.
#' @param data Canonical long data frame or regular la_data.
#' @param min_train Minimum training window size, integer at least three.
#' @return One finite pooled RMSE, suitable as an evaluate_release callback.
#'   Errors if no trajectory has an eligible holdout observation.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=8),time=rep(1:8,6),
#'                         value=rep(1:8,6)))
#' forecast_rmse(x,min_train=4)
forecast_rmse <- function(data,min_train=5L) {
  scalar(min_train,"min_train",3,TRUE,FALSE)
  x <- if(inherits(data,"la_data")) assert_data(data,"regular") else
    la_data(data,"regular")
  m <- trajectory_matrix(x)
  if(ncol(m)<=min_train) stop("No holdout points after min_train.")
  errors <- numeric()
  for(i in seq_len(nrow(m))) for(t in seq.int(min_train+1L,ncol(m))) {
    past <- m[i,seq_len(t-1L)]
    lagged <- utils::head(past,-1L); response <- utils::tail(past,-1L)
    centered <- lagged-mean(lagged)
    denom <- sum(centered^2)
    prediction <- if(denom==0) mean(past) else {
      beta <- sum(centered*(response-mean(response)))/denom
      mean(response)+beta*(utils::tail(past,1)-mean(lagged))
    }
    errors <- c(errors,m[i,t]-prediction)
  }
  value <- sqrt(mean(errors^2))
  if(!is.finite(value)) stop("Forecast calculation overflow.")
  value
}
