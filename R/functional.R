#' Specify a public penalised functional basis
#'
#' Open uniform B-splines with an order-difference P-spline penalty, evaluated on
#' the declared physical-time domain. The exact L2 Gram matrix is assembled by
#' Gaussian quadrature on each knot interval (degree+1 nodes integrate degree
#' 2*degree products exactly in real arithmetic). Its Cholesky factor defines
#' functional distances and a common clipping norm, not an arbitrary coefficient
#' Euclidean norm. All tuning must be public for subsequent DP claims.
#' @param domain Two finite increasing public time boundaries.
#' @param n_basis Number of B-spline basis functions, at least degree+1.
#' @param degree Polynomial degree, integer 1 to 5.
#' @param lambda Public nonnegative coefficient-difference penalty strength.
#' @param penalty_order Difference order, positive integer less than n_basis.
#' @param ridge Public strictly positive ridge term ensuring a unique sparse fit.
#' @return la_functional_spec, a public model specification.
#' @references Eilers and Marx (1996), Flexible Smoothing with B-Splines and
#'   Penalties. doi:10.1214/ss/1038425655.
#' @export
#' @examples
#' functional_spec(c(0,1),n_basis=6,lambda=.01)
functional_spec <- function(domain,n_basis=8L,degree=3L,lambda=.01,penalty_order=2L,ridge=1e-8) {
  if(!is.numeric(domain)||is.complex(domain)||length(domain)!=2L||any(!is.finite(domain))||
     domain[2]<=domain[1]||!is.finite(diff(domain))) stop("Provide two finite increasing domain boundaries.")
  scalar(degree,"degree",1,TRUE,FALSE); if(degree>5) stop("degree must be <= 5.")
  scalar(n_basis,"n_basis",degree+1,TRUE,FALSE)
  scalar(lambda,"lambda",0,strict=FALSE); scalar(ridge,"ridge")
  scalar(penalty_order,"penalty_order",1,TRUE,FALSE)
  if(penalty_order>=n_basis) stop("penalty_order must be < n_basis.")
  internal <- n_basis-degree-1L
  knots <- c(rep(domain[1],degree+1L),
    if(internal) seq(domain[1],domain[2],length.out=internal+2L)[-c(1L,internal+2L)] else numeric(),
    rep(domain[2],degree+1L))
  spec <- list(domain=as.numeric(domain),n_basis=n_basis,degree=degree,lambda=lambda,
               penalty_order=penalty_order,ridge=ridge,knots=knots)
  quad <- gaussian_quadrature(degree+1L)
  bounds <- sort(unique(knots)); gram <- matrix(0,n_basis,n_basis)
  for(j in seq_len(length(bounds)-1L)) {
    half <- (bounds[j+1L]-bounds[j])/2
    nodes <- bounds[j]+half*(quad$nodes+1)
    b <- functional_design(spec,nodes)
    gram <- gram+crossprod(b,b*(half*quad$weights))
  }
  if(any(!is.finite(gram))) stop("Gram matrix overflow; rescale domain.")
  spec$gram <- gram
  spec$chol_gram <- chol(gram)
  d <- diff(diag(n_basis),differences=penalty_order)
  spec$penalty <- lambda*crossprod(d)+diag(ridge,n_basis)
  structure(spec,class="la_functional_spec")
}
gaussian_quadrature <- function(n) {
  j <- matrix(0,n,n)
  if(n>1L) {
    i <- seq_len(n-1L); off <- i/sqrt(4*i^2-1)
    j[cbind(i,i+1L)] <- off; j[cbind(i+1L,i)] <- off
  }
  e <- eigen(j,symmetric=TRUE)
  list(nodes=e$values,weights=2*e$vectors[1L,]^2)
}
functional_design <- function(spec,time) {
  splines::splineDesign(spec$knots,time,ord=spec$degree+1L,outer.ok=TRUE)
}
assert_functional_spec <- function(spec) {
  if(!inherits(spec,"la_functional_spec")) stop("Expected functional_spec.")
  # Rebuild derived geometry, so mutable cached matrices cannot falsify a norm.
  functional_spec(spec$domain,spec$n_basis,spec$degree,spec$lambda,spec$penalty_order,spec$ridge)
}

#' Fit private functional trajectories at their actual observation times
#'
#' Per subject minimises mean squared observed residual plus the public
#' coefficient-difference and ridge penalties. Observation counts therefore do
#' not change the scale of lambda. This is a modelling step, NOT anonymisation.
#' Sparse fits are possible because of the ridge, not because missing values
#' have become observed. Informative sampling can bias the fitted population.
#' @param x Numeric regular or irregular la_data.
#' @param spec Public functional_spec.
#' @return PRIVATE la_functional_fit containing coefficients, L2 coordinates,
#'   subject identifiers, observed support and fit diagnostics. Never publish it
#'   as a protected release. No source data rows are copied into the object.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:4,each=3),time=rep(c(0,.3,1),4),value=1:12),"irregular")
#' fit_functional(x,functional_spec(c(0,1),6))
fit_functional <- function(x,spec) {
  x <- assert_data(x,c("regular","irregular")); spec <- assert_functional_spec(spec)
  if(any(x$data$time<spec$domain[1]|x$data$time>spec$domain[2]))
    stop("All observation times must lie in the declared public domain.")
  parts <- split(x$data,x$data$id)
  coefficients <- matrix(0,length(parts),spec$n_basis)
  diagnostics <- vector("list",length(parts))
  for(i in seq_along(parts)) {
    z <- parts[[i]]; b <- functional_design(spec,z$time)
    a <- crossprod(b)/nrow(z)+spec$penalty
    rhs <- crossprod(b,z$value)/nrow(z)
    r <- chol(a)
    coef <- backsolve(r,forwardsolve(t(r),rhs))
    if(any(!is.finite(coef))) stop("Functional fit overflow; rescale measurements.")
    coefficients[i,] <- coef
    residual <- z$value-as.vector(b%*%coef)
    diagnostics[[i]] <- data.frame(id=z$id[1L],observations=nrow(z),
      start=min(z$time),end=max(z$time),observed_rmse=sqrt(mean(residual^2)),
      effective_df=sum(diag(backsolve(r,forwardsolve(t(r),crossprod(b)/nrow(z))))))
  }
  coordinates <- coefficients%*%t(spec$chol_gram)
  if(any(!is.finite(coordinates))) stop("Functional geometry overflow; rescale units.")
  structure(list(coefficients=coefficients,coordinates=coordinates,spec=spec,
    diagnostics=do.call(rbind,diagnostics),ids=names(parts),type=x$type,
    scope="PRIVATE fitted model, not an anonymised release."),class="la_functional_fit")
}
#' @export
#' @rdname fit_functional
#' @param ... Unused.
print.la_functional_fit <- function(x,...) {
  cat("PRIVATE functional fit:",nrow(x$coefficients),"subjects,",ncol(x$coefficients),"basis functions\n")
  cat("Not an anonymised release. Use a release mechanism before disclosure.\n")
  invisible(x)
}
functional_grid <- function(fit,grid,extrapolation) {
  check_grid(grid)
  if(any(grid<fit$spec$domain[1]|grid>fit$spec$domain[2])) stop("Grid must lie within public model domain.")
  if(extrapolation=="error" && any(min(grid)<fit$diagnostics$start|max(grid)>fit$diagnostics$end))
    stop("Grid extends beyond individual observed support; choose extrapolation='model' explicitly if justified.")
  functional_design(fit$spec,grid)
}

#' Microaggregate modelled functions using integrated L2 distance
#'
#' Fits at actual observation times, groups L2-whitened coefficients and emits
#' repeated group-mean functions on a public grid. This changes both values and
#' sampling representation. k applies to the complete emitted curves only.
#' @param x Numeric regular or irregular la_data.
#' @param spec Public functional_spec.
#' @param grid Explicit increasing public reconstruction grid.
#' @param k Minimum full-curve multiplicity.
#' @param extrapolation Either error (default) or model. Model permits predictions
#'   beyond individual observed support inside the public domain; it is a strong
#'   modelling assumption, not recovered data or privacy protection.
#' @return Numeric irregular la_release (a common grid is a special case).
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(c(0,.3,1),6),value=1:18),"irregular")
#' anonymize_functional(x,functional_spec(c(0,1),6),seq(0,1,length.out=5),k=2)
anonymize_functional <- function(x,spec,grid,k=5L,extrapolation=c("error","model")) {
  extrapolation <- match.arg(extrapolation); scalar(k,"k",2,TRUE,FALSE)
  fit <- fit_functional(x,spec); b <- functional_grid(fit,grid,extrapolation)
  n <- nrow(fit$coefficients); if(k>n) stop("k exceeds subject count.")
  groups <- curve_groups(fit$coordinates,k)
  curves <- do.call(rbind,lapply(groups,function(g) {
    mean_curve <- as.vector(b%*%colMeans(fit$coefficients[g,,drop=FALSE]))
    matrix(rep(mean_curve,times=length(g)),nrow=length(g),byrow=TRUE)
  }))
  if(any(!is.finite(curves))) stop("Functional reconstruction overflow.")
  data <- data.frame(id=rep(paste0("r",seq_len(n)),each=length(grid)),
    time=rep(grid,n),value=as.vector(t(curves)))
  release(data,"irregular","functional_l2_microaggregation",
    list(scope="k-anonymity of emitted modelled curve signatures only",k=k),
    list(k=k,spec=fit$spec,grid=grid,extrapolation=extrapolation))
}

#' Release a bounded Gaussian mean of modelled irregular functions
#'
#' One patient's entire irregular history maps to a fitted coefficient vector.
#' Cholesky Gram coordinates have Euclidean norm equal to the model function's
#' integrated L2 norm. Clipping each vector to C gives mean sensitivity 2C/n;
#' Gaussian noise is added once in these coordinates, then reconstructed. No
#' pooled private fit/basis selection occurs. The target is the mean of clipped
#' penalised fitted functions, not the unobserved latent mean without assumptions.
#' @param x Numeric regular or irregular la_data.
#' @param spec Public functional_spec, including fixed domain and penalties.
#' @param grid Public reconstruction grid inside the model domain.
#' @param epsilon,delta,bound,public_n Gaussian mechanism parameters as in dp_mean_curve.
#' @param extrapolation Explicit observed-support policy as in anonymize_functional.
#' @return Numeric irregular aggregate la_release. The mathematical mechanism
#'   protects complete patient values/times in a fixed public cohort. Standard R
#'   RNG/floating-point implementation is not security-audited. Diagnostics private.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(c(0,.3,1),6),value=1:18),"irregular")
#' dp_functional_mean(x,functional_spec(c(0,1),6),seq(0,1,length.out=5),.5,1e-6,20,6)
dp_functional_mean <- function(x,spec,grid,epsilon,delta,bound,public_n,
                               extrapolation=c("error","model")) {
  extrapolation <- match.arg(extrapolation)
  scalar(epsilon,"epsilon"); scalar(delta,"delta"); scalar(bound,"bound")
  scalar(public_n,"public_n",1,TRUE,FALSE)
  if(epsilon>=1||delta>=1) stop("Require epsilon < 1 and delta < 1.")
  fit <- fit_functional(x,spec)
  if(nrow(fit$coefficients)!=public_n) stop("Input size does not match public_n.")
  b <- functional_grid(fit,grid,extrapolation)
  z <- clip_coefficients(fit$coordinates,bound)
  sigma <- gaussian_noise_scale(epsilon,delta,bound,public_n)
  noisy <- colMeans(z)+stats::rnorm(ncol(z),sd=sigma)
  coefficients <- backsolve(fit$spec$chol_gram,noisy)
  value <- as.vector(b%*%coefficients)
  if(any(!is.finite(value))) stop("Functional reconstruction overflow.")
  release(data.frame(id="aggregate",time=grid,value=value),"irregular","dp_functional_mean",
    list(scope="Mathematical whole-patient replace-one DP functional mean; fixed public model/cohort",
      assurance="Textbook Gaussian mechanism; standard R RNG/floating point, not security-audited",
      epsilon=epsilon,delta=delta),
    list(spec=fit$spec,grid=grid,bound=bound,public_n=public_n,sigma=sigma,extrapolation=extrapolation))
}

#' @export
#' @rdname fit_functional
#' @param object A private fitted functional model.
#' @param newdata Numeric prediction grid inside the public model domain.
#' @param extrapolation Prediction support policy: error or explicit model.
#' @return predict returns PRIVATE canonical long fitted values; summary returns
#'   PRIVATE fit diagnostics; plot invisibly returns private prediction data.
predict.la_functional_fit <- function(object,newdata,extrapolation=c("error","model"),...) {
  extrapolation <- match.arg(extrapolation)
  if(!inherits(object,"la_functional_fit")) stop("Expected private functional fit.")
  b <- functional_grid(object,newdata,extrapolation)
  values <- object$coefficients%*%t(b)
  data.frame(id=rep(object$ids,each=length(newdata)),time=rep(newdata,length(object$ids)),
             value=as.vector(t(values)))
}
#' @export
#' @rdname fit_functional
summary.la_functional_fit <- function(object,...) {
  out <- object$diagnostics
  attr(out,"scope") <- "PRIVATE fitted-model diagnostics, not release data."
  out
}
#' @export
#' @rdname fit_functional
#' @param y Unused, for the plot generic.
#' @param grid Numeric prediction grid, default 51 points on the declared domain.
plot.la_functional_fit <- function(x,y=NULL,grid=seq(x$spec$domain[1],x$spec$domain[2],length.out=51),
                                   extrapolation=c("error","model"),...) {
  extrapolation <- match.arg(extrapolation)
  d <- stats::predict(x,newdata=grid,extrapolation=extrapolation)
  m <- matrix(d$value,nrow=length(x$ids),byrow=TRUE)
  graphics::matplot(grid,t(m),type="l",lty=1,xlab="Time",ylab="Fitted measurement",
                   main="Private fitted functions",...)
  invisible(d)
}
