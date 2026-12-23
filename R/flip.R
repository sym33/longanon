#' Apply a stationary FLIP filter under an explicit residual spectral model
#'
#' Implements the constant-shift randomisation in McElroy/Roy/Hore Theorem 3,
#' using a symmetric Beta CDF for R. A positive supplied spectrum defines a
#' piecewise-linear density on `[0,pi]`; its integral and maximum deviation are
#' computed for that declared model. Fourier coefficients of the all-pass
#' transfer function are integrated directly, avoiding a separate finite cepstral
#' approximation. A two-sided finite filter is applied to AR-forecast-extended
#' curves (stationary, trend order zero). This is a numerical implementation with
#' explicit spectral/boundary assumptions, NOT DP or a general anonymity promise.
#' The finite transfer function's model LIP and unit-gain approximation are
#' checked; failing the declared tolerances returns no release. Those model
#' checks do not certify finite-window privacy or protection against inversion.
#' @param x Regular numeric la_data, at least eight points per curve.
#' @param spectrum Positive finite spectral ordinates on an equally spaced
#'   `[0,pi]` grid. This is the residual spectrum conditional on the specified
#'   attacker information; estimating it and justifying that information is the
#'   caller's responsibility. Flat spectra do not support this shift subclass.
#' @param delta Model LIP shortfall in (0,1), NOT the delta of differential privacy.
#' @param shape Symmetric Beta shape >= 1, defining the published R function.
#' @param half_width Two-sided filter truncation M.
#' @param gain_tolerance Maximum numerical deviation of squared filter gain from 1.
#' @return Research individual la_release. Filter coefficients/spectrum and
#'   patient-specific model diagnostics remain private, not attached to output.
#' @references McElroy, Roy and Hore (2023), FLIP, JMLR 24(111),
#'   https://jmlr.org/papers/v24/22-0734.html.
#' @export
anonymize_flip <- function(x,spectrum,delta=.1,shape=2,half_width=20L,gain_tolerance=.05) {
  x<-assert_data(x,"regular");scalar(delta,"delta");if(delta>=1) stop("Model delta must be < 1.")
  scalar(shape,"shape",1,strict=FALSE);scalar(half_width,"half_width",1,TRUE,FALSE)
  scalar(gain_tolerance,"gain_tolerance");if(half_width>512) stop("Filter exceeds finite integration budget.")
  if(!is.numeric(spectrum)||is.complex(spectrum)||length(spectrum)<33L||any(!is.finite(spectrum))||any(spectrum<=0))
    stop("Declare at least 33 positive spectral ordinates for the residual model.")
  values<-trajectory_matrix(x);n_time<-ncol(values);if(n_time<8L) stop("FLIP requires at least eight regular time points.")
  frequency<-seq(0,pi,length.out=length(spectrum));step<-frequency[2]-frequency[1]
  area<-sum(step*(utils::head(spectrum,-1)+utils::tail(spectrum,-1))/2)
  if(!is.finite(area)||area<=0) stop("Spectral integral overflow; rescale supplied density.")
  normalized<-spectrum/area
  cumulative<-c(0,cumsum(step*(utils::head(normalized,-1)+utils::tail(normalized,-1))/2))
  cdf<-function(t) {
    where<-pmin(length(frequency)-1L,findInterval(t,frequency,all.inside=TRUE))
    dt<-t-frequency[where]
    cumulative[where]+normalized[where]*dt+
      .5*(normalized[where+1L]-normalized[where])/step*dt^2
  }
  density<-stats::approxfun(frequency,normalized,rule=2)
  derivative_bound<-if(shape==1) 1 else stats::dbeta(.5,shape,shape)
  deviation<-max(abs(pi*normalized-1))
  denominator<-derivative_bound*pi^2*deviation-pi*sqrt(delta)
  if(!is.finite(denominator)||denominator<=0) stop("Declared spectrum is too flat for the published constant-shift randomisation subclass.")
  limit<-sqrt(delta)/denominator;j<-seq.int(-half_width,half_width)
  integrate<-function(fun) stats::integrate(fun,0,pi,subdivisions=1000L,rel.tol=1e-8,stop.on.error=TRUE)$value
  filtered<-matrix(NA_real_,nrow(values),n_time)
  for(i in seq_len(nrow(values))) {
    shift<-stats::runif(1,0,limit)
    phase<-function(t) -pi*stats::pbeta(pmin(1,pmax(0,(cdf(t)+shift*t)/(1+pi*shift))),shape,shape)
    coefficients<-vapply(j,function(index) integrate(function(t) cos(phase(t)+index*t))/pi,numeric(1))
    transfer<-function(t) vapply(t,function(w) sum(coefficients*exp(-1i*j*w)),complex(1))
    weighted_real<-integrate(function(t) Re(transfer(t))*density(t))
    energy<-integrate(function(t) Mod(transfer(t))^2*density(t))
    # Even spectrum + conjugate-symmetric filter cancels the imaginary integral
    # across [-pi,pi]; LIP uses that full symmetric covariance.
    lip<-1-weighted_real^2/energy
    gain_error<-max(abs(Mod(transfer(frequency))^2-1))
    if(!is.finite(lip)||lip<1-delta||gain_error>gain_tolerance)
      stop("Finite filter fails model LIP/gain tolerance; no release returned.")
    curve<-values[i,]
    if(stats::var(curve)<=0) stop("Constant curves do not support the stationary residual fit.")
    order_max<-min(5L,floor(n_time/4))
    forward<-stats::ar(curve,method="yw",order.max=order_max,aic=TRUE)
    backward<-stats::ar(rev(curve),method="yw",order.max=order_max,aic=TRUE)
    future<-as.numeric(stats::predict(forward,n.ahead=half_width)$pred)
    past<-rev(as.numeric(stats::predict(backward,n.ahead=half_width)$pred))
    extended<-c(past,curve,future)
    filtered[i,]<-vapply(seq_len(n_time),function(t) sum(coefficients*extended[half_width+t-j]),numeric(1))
  }
  if(any(!is.finite(filtered))) stop("Finite filter/forecast overflow.")
  filtered<-filtered[sample.int(nrow(filtered)),,drop=FALSE];grid<-unique(x$data$time)
  release(data.frame(id=rep(paste0("r",seq_len(nrow(filtered))),each=n_time),time=rep(grid,nrow(filtered)),
    value=as.vector(t(filtered))),"regular","flip_stationary_finite_filter",
    list(scope="Model-based FLIP/LIP under supplied residual spectrum; finite filter and forecast approximations; no DP, k or general identity guarantee",
      assurance="Stationary trend-zero implementation; model transfer checks are not finite-window security certification"),
    list(model_lip_shortfall=delta,shape=shape,half_width=half_width,gain_tolerance=gain_tolerance,
      boundary="forward/backward Yule-Walker AR forecasts",spectral_model="supplied positive piecewise-linear residual spectrum"))
}
