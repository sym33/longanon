check_functions <- function(x,what) {
  if(!is.list(x)||!length(x)||is.null(names(x))||anyNA(names(x))||
     any(!nzchar(names(x)))||anyDuplicated(names(x))||
     !all(vapply(x,is.function,logical(1))))
    stop(paste(what,"must be a nonempty uniquely named list of functions."))
}
capture_call <- function(expr) {
  warnings <- character(); error <- ""
  value <- tryCatch(withCallingHandlers(expr,warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
  }),error=function(e) { error <<- conditionMessage(e); NULL })
  list(value=value,error=error,warnings=warnings)
}
parse_estimate <- function(v) {
  if(!is.numeric(v)||is.complex(v)||!length(v)||any(!is.finite(v)))
    stop("Estimator must return finite numeric estimate and optional lower/upper.")
  if(length(v)==1L && (is.null(names(v))||identical(names(v),"estimate")))
    return(c(estimate=unname(v),lower=NA_real_,upper=NA_real_))
  if(is.null(names(v))||anyNA(names(v))||anyDuplicated(names(v))||
     !setequal(names(v),c("estimate","lower","upper"))||v[["lower"]]>v[["upper"]])
    stop("Return a scalar or c(estimate=..., lower=..., upper=...).")
  v[c("estimate","lower","upper")]
}

#' Study bias and interval coverage with nested anonymisation runs
#'
#' Draws independent datasets from generator, evaluates the original and each
#' anonymisation method, and compares estimators with known population targets.
#' Outer datasets, not repeated releases, are the independent Monte Carlo units.
#' Records method, generator, estimator failures and warnings without discarding
#' them. This is a PRIVATE research study, not a privacy-preserving output.
#' No seed is set internally. Each DP call spends a fresh privacy budget.
#' @param generator Function taking outer repetition index and returning la_data
#'   or la_panel.
#' @param methods Named functions taking the data object and returning compatible
#'   la_release or la_panel_release. Names must not contain original.
#' @param estimators Named functions taking canonical long data and returning a
#'   finite scalar estimate, or c(estimate=..., lower=..., upper=...). Intervals
#'   are judged as supplied; the package does not make them valid for a release.
#' @param truth Named finite numeric vector, one population target per estimator.
#' @param repetitions Positive number of independent datasets.
#' @param rng_seed Optional private research seed. With a seed, independent outer
#'   RNG streams are preallocated so method count/order and release repetitions
#'   cannot change the generated cohorts. The caller's RNG state is restored.
#'   Requires the Inversion normal sampler; never publish real-release seeds.
#' @param releases Positive number of method calls per dataset. Original is
#'   evaluated once. Correlated releases from one dataset are not independent.
#' @return A la_study with run logs, estimate rows, summary and private scope.
#'   Bias/RMSE weight datasets equally, conditional on available estimates.
#'   Coverage is conditional on available intervals. Failure and interval counts
#'   remain explicit. MCSEs use between-dataset variation; they require genuinely
#'   independent generator draws. Releasing more copies cannot increase that n.
#' @export
#' @examples
#' generate <- function(i) la_data(data.frame(id=rep(1:6,each=4),
#'   time=rep(1:4,6),value=rep(1:4,6)+rep(rnorm(6),each=4)))
#' study <- study_methods(generate,list(k2=function(x) anonymize_curves(x,2)),
#'   list(mean=function(d) mean(d$value)),truth=c(mean=2.5),repetitions=3)
#' study$summary
study_methods <- function(generator,methods,estimators,truth,repetitions=100L,releases=1L,rng_seed=NULL) {
  if(!is.function(generator)) stop("generator must be a function.")
  check_functions(methods,"methods"); check_functions(estimators,"estimators")
  if("original" %in% names(methods)) stop("original is a reserved method name.")
  if(!is.numeric(truth)||is.complex(truth)||any(!is.finite(truth))||is.null(names(truth))||
     anyNA(names(truth))||anyDuplicated(names(truth))||!setequal(names(truth),names(estimators)))
    stop("truth must provide one finite named target for every estimator.")
  scalar(repetitions,"repetitions",1,TRUE,FALSE)
  scalar(releases,"releases",1,TRUE,FALSE)
  streams <- NULL
  if(!is.null(rng_seed)) {
    scalar(rng_seed,"rng_seed",0,TRUE,FALSE)
    if(rng_seed>.Machine$integer.max) stop("rng_seed exceeds integer range.")
    if(RNGkind()[2L]!="Inversion") stop("Stream isolation requires the Inversion normal sampler.")
    la_preserve_rng()
    set.seed(rng_seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
    streams <- vector("list",repetitions)
    streams[[1L]] <- rngtools::RNGseed()
    if(repetitions>1L) for(i in 2:repetitions) streams[[i]] <- parallel::nextRNGStream(streams[[i-1L]])
  }
  logs <- list(); rows <- list()
  record <- function(d,method,outer,draw,problem="",warnings=character(),elapsed=0) {
    logs[[length(logs)+1L]] <<- data.frame(dataset=outer,method=method,draw=draw,
      elapsed=elapsed,subjects=if(is.null(d)) NA_integer_ else length(unique(d$id)),
      observations=if(is.null(d)) NA_integer_ else if("observed" %in% names(d)) sum(d$observed) else nrow(d),status=if(nzchar(problem)) "error" else if(length(warnings)) "warning" else "ok",
      message=paste(c(problem,warnings)[nzchar(c(problem,warnings))],collapse="; "))
    for(nm in names(estimators)) {
      v <- c(estimate=NA_real_,lower=NA_real_,upper=NA_real_)
      error <- problem; ww <- warnings
      if(!nzchar(error)) {
        call <- capture_call(parse_estimate(estimators[[nm]](d)))
        error <- call$error; ww <- c(ww,call$warnings)
        if(!nzchar(error)) v <- call$value
      }
      target <- unname(truth[nm])
      rows[[length(rows)+1L]] <<- data.frame(dataset=outer,method=method,draw=draw,
        analysis=nm,truth=target,estimate=unname(v["estimate"]),
        lower=unname(v["lower"]),upper=unname(v["upper"]),
        covered=if(anyNA(v[c("lower","upper")])) NA else v["lower"]<=target && v["upper"]>=target,
        status=if(nzchar(error)) "error" else if(length(ww)) "warning" else "ok",
        message=paste(c(error,ww)[nzchar(c(error,ww))],collapse="; "))
    }
  }
  for(i in seq_len(repetitions)) {
    if(!is.null(streams)) rngtools::RNGseed(streams[[i]])
    g <- capture_call(assert_longitudinal(generator(i)))
    if(nzchar(g$error)) {
      record(NULL,"original",i,1L,paste("Generator:",g$error),g$warnings)
      for(nm in names(methods)) for(j in seq_len(releases))
        record(NULL,nm,i,j,paste("Generator:",g$error),g$warnings)
      next
    }
    x <- g$value
    if(!is.null(streams)) rngtools::RNGseed(parallel::nextRNGSubStream(streams[[i]]))
    record(x$data,"original",i,1L,warnings=g$warnings)
    for(nm in names(methods)) for(j in seq_len(releases)) {
      begin <- proc.time()[["elapsed"]]
      r <- capture_call({
        candidate <- if(inherits(x,"la_panel")) validate_panel_release(methods[[nm]](x)) else
          if(inherits(x,"la_event_problem")) validate_pattern_release(methods[[nm]](x)) else validate_release(methods[[nm]](x))
        if(inherits(x,"la_panel") && !identical(x$channels,candidate$channels))
          stop("Panel methods must preserve declared channels/order.")
        if(candidate$type!=x$type) stop("Method changes type; explicitly align study representation first.")
        if(identical(candidate$method,"rr_event_states")) {
          grid <- candidate$parameters$grid
          if(!all(vapply(split(x$data$time,x$data$id),function(t)
            length(t)==length(grid)&&all(t==grid),logical(1))))
            stop("Use explicit event_states as study input for RR.")
        }
        candidate
      })
      record(if(nzchar(r$error)) NULL else if(inherits(r$value,"la_pattern_release")) pattern_analysis_frame(r$value) else r$value$data,nm,i,j,r$error,
             c(g$warnings,r$warnings),proc.time()[["elapsed"]]-begin)
    }
  }
  estimates <- do.call(rbind,rows); rownames(estimates) <- NULL
  out <- structure(list(runs=do.call(rbind,logs),estimates=estimates,
     settings=list(repetitions=repetitions,releases=releases,truth=truth,rng_seed=rng_seed),
     scope="PRIVATE simulation study; outer datasets are independent units; DP calls compose."),class="la_study")
  out$summary <- summarise_study(out)
  out
}

#' Summarise a nested simulation study
#' @param x A la_study from study_methods.
#' @return Data frame with conditional bias, RMSE, interval coverage, Monte Carlo
#'   standard errors and explicit failure/interval denominators. Within-dataset
#'   release SD and between-dataset SD of release means describe different sources
#'   of variation. Missing results are not imputed. Selection from failures may
#'   bias all conditional summaries.
#' @export
summarise_study <- function(x) {
  if(!inherits(x,"la_study")||!is.data.frame(x$estimates)) stop("Expected la_study.")
  e <- x$estimates
  mean_or_na <- function(v) if(!length(v)||all(is.na(v))) NA_real_ else mean(v,na.rm=TRUE)
  mcse <- function(v) { v <- v[is.finite(v)]; if(length(v)<2L) NA_real_ else stats::sd(v)/sqrt(length(v)) }
  rows <- list()
  for(method in unique(e$method)) for(analysis in unique(e$analysis)) {
    d <- e[e$method==method & e$analysis==analysis,,drop=FALSE]
    if(!nrow(d)) next
    by_dataset <- split(d,d$dataset)
    means <- vapply(by_dataset,function(z) mean_or_na(z$estimate),numeric(1))
    errors <- vapply(by_dataset,function(z) mean_or_na(z$estimate-z$truth),numeric(1))
    mse <- vapply(by_dataset,function(z) mean_or_na((z$estimate-z$truth)^2),numeric(1))
    cov <- vapply(by_dataset,function(z) mean_or_na(z$covered),numeric(1))
    widths <- vapply(by_dataset,function(z) mean_or_na(z$upper-z$lower),numeric(1))
    within <- vapply(by_dataset,function(z) {
      v <- z$estimate[is.finite(z$estimate)]; if(length(v)<2L) NA_real_ else stats::sd(v)
    },numeric(1))
    rows[[length(rows)+1L]] <- data.frame(method=method,analysis=analysis,
      datasets_attempted=length(by_dataset),datasets_estimated=sum(is.finite(means)),
      draws_attempted=nrow(d),draws_estimated=sum(is.finite(d$estimate)),
      draws_failed=sum(d$status=="error"),draws_warned=sum(d$status=="warning"),
      intervals_evaluated=sum(!is.na(d$covered)),datasets_with_intervals=sum(is.finite(cov)),
      bias=mean_or_na(errors),bias_mcse=mcse(errors),rmse=sqrt(mean_or_na(mse)),
      coverage=mean_or_na(cov),coverage_mcse=mcse(cov),mean_interval_width=mean_or_na(widths),
      between_dataset_sd_of_release_mean=stats::sd(means,na.rm=TRUE),
      mean_within_dataset_release_sd=mean_or_na(within))
  }
  result <- do.call(rbind,rows); rownames(result) <- NULL
  result
}

#' Estimate the population mean of patient-specific linear slopes
#'
#' Fits a separate least-squares slope per subject and forms a t interval across
#' these slopes. Assumes independent subjects, at least two distinct time points
#' per subject and a scientifically appropriate linear slope estimand. Informative
#' visits can bias this estimand. Microaggregate copies violate independence;
#' applying this interval to them is useful as a miscalibration experiment, not
#' a recommended inferential procedure. A single DP aggregate cannot estimate
#' between-patient uncertainty and causes an explicit error.
#' @param data Numeric canonical long data or numeric la_data.
#' @param level Confidence level strictly between zero and one.
#' @return Named estimate, lower and upper numeric vector.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=4),time=rep(1:4,6),
#'                         value=rep(1:4,6)+rep(1:6,each=4)))
#' subject_slope_estimate(x)
subject_slope_estimate <- function(data,level=.95) {
  scalar(level,"level"); if(level>=1) stop("level must be < 1.")
  x <- if(inherits(data,"la_data")) assert_data(data,c("regular","irregular")) else
    la_data(data,"irregular")
  z <- split(x$data,x$data$id)
  if(length(z)<2L) stop("At least two independent subjects are needed for a slope interval.")
  slopes <- vapply(z,function(d) {
    if(nrow(d)<2L) stop("Every subject needs two observations for a slope.")
    t <- d$time-mean(d$time)
    value <- sum(t*(d$value-mean(d$value)))/sum(t^2)
    if(!is.finite(value)) stop("Slope calculation overflow; rescale time/measurement units.")
    value
  },numeric(1))
  estimate <- mean(slopes)
  width <- stats::qt((1-level)/2,df=length(z)-1L,lower.tail=FALSE)*stats::sd(slopes)/sqrt(length(z))
  result <- c(estimate=estimate,lower=estimate-width,upper=estimate+width)
  if(any(!is.finite(result))) stop("Slope interval overflow; rescale units or reduce level.")
  result
}

assert_longitudinal <- function(x) {
  if(inherits(x,"la_panel")) assert_panel(x) else if(inherits(x,"la_event_problem"))
    event_problem(x$history,stats::setNames(x$subjects$sensitive,x$subjects$id),x$time_width) else assert_data(x)
}
