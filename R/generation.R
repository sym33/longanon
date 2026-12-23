#' Generate new functions from a shrinkage Gaussian coefficient model
#'
#' Fits subject-specific functions at observed times, then estimates a Gaussian
#' distribution of their integrated-L2 coordinates. Covariance is shrunk toward
#' an isotropic matrix with the same trace: (1-shrinkage) S + shrinkage tr(S)/q I.
#' New independent model draws are reconstructed on the declared grid. This is
#' a single-component working model, not a claim of multimodal/rare-path fidelity.
#' No observation times or missingness process are generated. Fits and covariance
#' are private and are not retained in the output. SYNTHETIC DOES NOT MEAN PRIVATE:
#' there is no DP, k, membership or attribute-disclosure guarantee. Conditional
#' independence of draws does not create additional independent patient evidence.
#' @param x Numeric regular or irregular la_data.
#' @param spec Public functional_spec.
#' @param grid Explicit output grid within the domain.
#' @param n Number of model-generated functions.
#' @param shrinkage Public covariance shrinkage weight between zero and one.
#' @param extrapolation Explicit support policy as in anonymize_functional.
#' @return la_release with method gaussian_functional_synthesis; no protection claim.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(c(0,.5,1),6),value=1:18),"irregular")
#' synthesize_functional(x,functional_spec(c(0,1),6),seq(0,1,length.out=5),n=8)
synthesize_functional <- function(x,spec,grid,n,shrinkage=.1,extrapolation=c("error","model")) {
  scalar(n,"n",1,TRUE,FALSE); scalar(shrinkage,"shrinkage",0,strict=FALSE)
  if(shrinkage>1) stop("shrinkage must be <= 1.")
  fit <- fit_functional(x,spec)
  b <- functional_grid(fit,grid,match.arg(extrapolation))
  z <- fit$coordinates; if(nrow(z)<2) stop("At least two original subjects are required.")
  q <- ncol(z); covariance <- stats::cov(z)
  covariance <- (1-shrinkage)*covariance+diag(shrinkage*sum(diag(covariance))/q,q)
  eig <- eigen(covariance,symmetric=TRUE)
  if(min(eig$values)< -1e-10*max(1,max(abs(eig$values)))) stop("Invalid estimated covariance.")
  root <- sweep(eig$vectors,2,sqrt(pmax(0,eig$values)),"*")
  generated <- sweep(matrix(stats::rnorm(n*q),n,q)%*%t(root),2,colMeans(z),"+")
  coefficients <- t(backsolve(fit$spec$chol_gram,t(generated)))
  curves <- coefficients%*%t(b)
  if(any(!is.finite(curves))) stop("Generated values overflow; rescale measurements.")
  release(data.frame(id=rep(paste0("s",seq_len(n)),each=length(grid)),
    time=rep(grid,n),value=as.vector(t(curves))),"irregular","gaussian_functional_synthesis",
    list(scope="Unprotected model-generated functions: no anonymity or DP guarantee"),
    list(spec=fit$spec,grid=grid,n=n,shrinkage=shrinkage,extrapolation=match.arg(extrapolation)))
}

#' Augment regular trajectories by shared Fourier phase randomisation
#'
#' For each source trajectory, randomises conjugate Fourier phases, preserving
#' the DC and real Nyquist terms. For a multichannel panel the SAME phase is used
#' across channels at each frequency: this preserves the complete complex cross
#' periodogram, not merely each channel's power. Output has exact circular
#' second-order structure up to floating-point error. Ordinary edge-truncated
#' lag correlations, marginal ranks, nonlinearity, localized events, trends and
#' labels are not generally preserved. Intended for stationary periodic working
#' models; it can be harmful for regime changes. Source means and spectra remain
#' exposed: this is augmentation, NOT anonymisation or a DP mechanism. The number
#' of generated trajectories is not an independent patient sample size.
#' @param x Regular la_data or aligned la_panel.
#' @param copies Number of augmented draws per original subject.
#' @return la_release or la_panel_release, augmented records only, with no source
#'   identifiers/mapping attached and no protection claim.
#' @references Prichard and Theiler (1994), doi:10.1103/PhysRevLett.73.951.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=8),time=rep(1:8,6),value=sin(1:48)))
#' augment_phase(x,copies=2)
augment_phase <- function(x,copies=1L) {
  scalar(copies,"copies",1,TRUE,FALSE)
  panel <- inherits(x,"la_panel")
  x <- if(panel) assert_panel(x) else assert_data(x,"regular")
  channels <- if(panel) x$channels else "value"
  grid <- unique(x$data$time); tt <- length(grid)
  if(tt<3) stop("At least three time points are needed for phase randomisation.")
  ids <- unique(x$data$id); blocks <- vector("list",length(ids)*copies); at <- 0L
  for(id in ids) {
    original <- as.matrix(x$data[x$data$id==id,channels,drop=FALSE])
    transformed <- apply(original,2,stats::fft)
    for(draw in seq_len(copies)) {
      phase <- rep(1+0i,tt); positive <- seq_len(floor((tt-1L)/2L))+1L
      phase[positive] <- exp(1i*stats::runif(length(positive),-pi,pi))
      phase[tt-positive+2L] <- Conj(phase[positive])
      values <- apply(transformed*phase,2,function(v) Re(stats::fft(v,inverse=TRUE))/tt)
      at <- at+1L; blocks[[at]] <- values
    }
  }
  blocks <- blocks[sample.int(length(blocks))]
  d <- data.frame(id=rep(paste0("a",seq_along(blocks)),each=tt),time=rep(grid,length(blocks)))
  values <- do.call(rbind,blocks)
  for(j in seq_along(channels)) d[[channels[j]]] <- values[,j]
  privacy <- list(scope="Unprotected phase augmentation; source spectra/means exposed; no DP or k guarantee")
  settings <- list(copies=copies,structure="circular auto/cross periodograms; shared channel phases")
  if(panel) panel_release(d,channels,"shared_phase_augmentation",privacy,settings)
  else release(d,"regular","phase_augmentation",privacy,settings)
}
