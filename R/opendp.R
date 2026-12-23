#' Release a functional mean through an explicit local OpenDP backend
#'
#' Fits the public functional model privately, then sends the coefficient columns
#' in Gram coordinates to a local Python/OpenDP process. Each column is bounded
#' and averaged by OpenDP's clamp/mean/Laplace chain with fixed public n. Relation
#' checks use symmetric distance two for one patient replacement. Epsilon/q per
#' coordinate composes conservatively across the entire patient vector. Rust
#' noise generation is independent of R's random seed. This is a DIFFERENT
#' coordinate-clipped pure-DP mechanism from joint-L2-clipped Gaussian release.
#'
#' This adapter does not turn the complete R/Python pipeline into a certified
#' privacy service. In OpenDP versions requiring contrib features, the caller must
#' explicitly opt in; such functions have not completed all proof/vetting stages.
#' Public fitting settings, cohort/domain validity, private transport/errors and
#' postprocessing assumptions remain part of the contract. No private audits,
#' input coefficients, identifiers or temporary paths are stored in the release.
#' @param x Numeric regular or irregular la_data.
#' @param spec Public functional_spec.
#' @param grid Public prediction grid.
#' @param epsilon Positive whole-patient pure-DP budget.
#' @param bound Public per-coordinate bound in Gram geometry.
#' @param public_n Fixed public patient count.
#' @param python Path to a local Python executable containing opendp.
#' @param module_path Optional public local directory containing the opendp module.
#' @param allow_contrib Explicit feature opt-in, default FALSE.
#' @param extrapolation Support policy as in anonymize_functional.
#' @return Irregular aggregate la_release with backend version, feature status
#'   and checked budget. It estimates a coordinate-clipped model mean; model bias
#'   and input-domain errors are not protected by publishing a diagnostic log.
#' @export
opendp_functional_mean <- function(x,spec,grid,epsilon,bound,public_n,
  python=Sys.which("python3"),module_path=NULL,allow_contrib=FALSE,
  extrapolation=c("error","model")) {
  extrapolation <- match.arg(extrapolation)
  scalar(epsilon,"epsilon"); scalar(bound,"bound"); scalar(public_n,"public_n",1,TRUE,FALSE)
  if(!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite for local OpenDP transport.")
  if(!is.character(python)||length(python)!=1L||is.na(python)||!nzchar(python)) stop("Provide a local Python executable.")
  if(!is.logical(allow_contrib)||length(allow_contrib)!=1L||is.na(allow_contrib)) stop("allow_contrib must be TRUE/FALSE.")
  if(!is.null(module_path) && (!is.character(module_path)||length(module_path)!=1L||!dir.exists(module_path)))
    stop("module_path must be a local directory.")
  fit <- fit_functional(x,spec)
  if(nrow(fit$coefficients)!=public_n) stop("Input size does not match public_n.")
  b <- functional_grid(fit,grid,extrapolation)
  helper <- system.file("python","opendp_mean.py",package="longanon")
  if(!nzchar(helper)) stop("Installed OpenDP bridge not found; install the built package.")
  input <- tempfile("longanon-private-input-",fileext=".json")
  output <- tempfile("longanon-dp-output-",fileext=".json")
  errors <- tempfile("longanon-private-errors-",fileext=".log")
  on.exit(unlink(c(input,output,errors)),add=TRUE)
  file.create(input); Sys.chmod(input,"0600")
  jsonlite::write_json(list(values=fit$coordinates,public_n=public_n,bound=bound,
    epsilon=epsilon,allow_contrib=allow_contrib),input,auto_unbox=TRUE,digits=NA)
  env <- if(is.null(module_path)) character() else
    paste0("PYTHONPATH=",shQuote(normalizePath(module_path)))
  status <- system2(python,shQuote(helper),stdin=input,stdout=output,stderr=errors,env=env)
  if(status!=0L) {
    stop("Local OpenDP failed. No release returned; private error/input logs were removed. Check installation, feature opt-in and public settings.")
  }
  result <- jsonlite::fromJSON(output)
  if(!isTRUE(result$relation_checked)||length(result$means)!=fit$spec$n_basis||
     any(!is.finite(result$means))||!is.finite(result$checked_epsilon)||result$checked_epsilon>epsilon)
    stop("Invalid OpenDP response; no release returned.")
  coefficients <- backsolve(fit$spec$chol_gram,result$means)
  value <- as.vector(b%*%coefficients)
  if(any(!is.finite(value))) stop("Functional postprocessing overflow; no release returned.")
  release(data.frame(id="aggregate",time=grid,value=value),"irregular","opendp_functional_mean",
    list(scope="Whole-patient coordinate-composed pure DP under the documented fixed-model/domain contract",
      assurance=paste0("OpenDP ",result$opendp_version," relation-checked components; contrib=",result$contrib_enabled,
                       "; whole integration not independently security-audited"),epsilon=epsilon,delta=0),
    list(spec=fit$spec,grid=grid,bound=bound,public_n=public_n,
      extrapolation=extrapolation,backend_version=result$opendp_version,
      contrib_enabled=result$contrib_enabled,checked_epsilon=result$checked_epsilon,
      coordinate_clipping=TRUE,replace_one_distance=2))
}
