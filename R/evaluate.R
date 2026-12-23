#' Evaluate temporal structure and analysis preservation
#'
#' This is a private audit: its results depend on original records and are not
#' covered by the release's privacy guarantee. Comparisons are descriptive, not
#' calibrated tests or proof of anonymity. No subject matching is assumed.
#' Numeric metrics include mean, slope and observation count; irregular metrics
#' additionally compare gaps and trapezoidal area. Regular metrics compare the
#' mean curve, lag-one correlation and normalised periodogram. Events compare
#' event frequencies, adjacent transitions, gaps and sequence lengths. Undefined
#' metrics are NA, with a status, rather than silently replaced by zero.
#' @param original Original la_data.
#' @param released A la_release of the same type.
#' @param analyses Named list of functions taking canonical long data and
#'   returning one finite numeric estimate. Errors are reported per analysis.
#' @return A la_evaluation containing metric and analysis tables and scope.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
#' evaluate_release(x,anonymize_curves(x,2))
evaluate_release <- function(original, released, analyses=list()) {
  original <- assert_data(original)
  released <- validate_release(released)
  if (!inherits(released,"la_release") || released$type!=original$type)
    stop("Require a compatible la_release.")
  validate_analyses(analyses)
  a <- original$data; b <- released$data
  if(identical(released$method,"rr_event_states")) {
    grid <- released$parameters$grid
    matching <- vapply(split(a$time,a$id),function(t)
      length(t)==length(grid)&&all(t==grid),logical(1))
    if(!all(matching)) stop("Evaluate RR against explicit public-grid event_states, not raw events.")
  }
  rows <- list()
  add <- function(name, av, bv, difference=NULL) {
    if (length(av)!=1L || !is.finite(av)) av <- NA_real_
    if (length(bv)!=1L || !is.finite(bv)) bv <- NA_real_
    dd <- if(is.null(difference)) bv-av else difference
    if(length(dd)!=1L || !is.finite(dd)) dd <- NA_real_
    rows[[length(rows)+1L]] <<- data.frame(metric=name,original=av,released=bv,
       difference=dd,status=if(is.finite(dd)) "ok" else "undefined")
  }
  subj <- function(d) split(d,d$id)
  aa <- subj(a); bb <- subj(b)
  avg <- function(v) if(!length(v) || all(is.na(v))) NA_real_ else mean(v,na.rm=TRUE)
  gaps <- function(z) unlist(lapply(z,function(d) diff(d$time)),use.names=FALSE)
  add("subjects",length(aa),length(bb))
  add("mean_sequence_length",avg(lengths(lapply(aa,`[[`,"time"))),
      avg(lengths(lapply(bb,`[[`,"time"))))
  add("mean_time_gap",avg(gaps(aa)),avg(gaps(bb)))
  ks <- function(u,v) {
    u <- u[is.finite(u)]; v <- v[is.finite(v)]
    if(!length(u)||!length(v)) return(NA_real_)
    at <- sort(unique(c(u,v)))
    max(abs(stats::ecdf(u)(at)-stats::ecdf(v)(at)))
  }
  add("time_gap_KS",0,ks(gaps(aa),gaps(bb)))
  add("observation_time_KS",0,ks(a$time,b$time))
  starts <- function(z) vapply(z,function(d) min(d$time),numeric(1))
  ends <- function(z) vapply(z,function(d) max(d$time),numeric(1))
  add("mean_start_time",avg(starts(aa)),avg(starts(bb)))
  add("mean_end_time",avg(ends(aa)),avg(ends(bb)))
  add("mean_duration",avg(ends(aa)-starts(aa)),avg(ends(bb)-starts(bb)))
  add("sequence_length_KS",0,ks(vapply(aa,nrow,integer(1)),vapply(bb,nrow,integer(1))))
  if (original$type!="events") {
    add("mean_measurement",avg(a$value),avg(b$value))
    add("measurement_KS",0,ks(a$value,b$value))
    slopes <- function(z) vapply(z,function(d) {
      if(nrow(d)<2L) return(NA_real_)
      t <- d$time-mean(d$time)
      sum(t*(d$value-mean(d$value)))/sum(t^2)
    },numeric(1))
    add("mean_subject_slope",avg(slopes(aa)),avg(slopes(bb)))
    add("subject_slope_KS",0,ks(slopes(aa),slopes(bb)))
    if(original$type=="irregular") {
      areas <- function(z) vapply(z,function(d) if(nrow(d)<2L) NA_real_ else
        sum(diff(d$time)*(utils::head(d$value,-1)+utils::tail(d$value,-1))/2),numeric(1))
      add("mean_subject_area",avg(areas(aa)),avg(areas(bb)))
    } else if(nrow(b)) {
      bx <- la_data(b,"regular")
      ga <- unique(a$time); gb <- unique(b$time)
      if(length(ga)!=length(gb) || !all(ga==gb)) stop("Regular evaluation requires identical grids.")
      ma <- trajectory_matrix(original); mb <- trajectory_matrix(bx)
      ca <- colMeans(ma); cb <- colMeans(mb)
      add("mean_curve_rmse",0, sqrt(mean((ca-cb)^2)))
      ac <- function(m) apply(m,1,function(v) {
        if(length(v)<3L || stats::sd(utils::head(v,-1))==0 || stats::sd(utils::tail(v,-1))==0)
          return(NA_real_)
        stats::cor(utils::head(v,-1),utils::tail(v,-1))
      })
      add("mean_lag1_correlation",avg(ac(ma)),avg(ac(mb)))
      spectrum <- function(m) {
        s <- t(apply(m,1,function(v) Mod(stats::fft(v-mean(v)))^2))
        power <- colMeans(s)[seq.int(2L,floor(ncol(m)/2)+1L)]
        # One-sided power: double conjugate pairs, except the even-grid Nyquist bin.
        weights <- rep(2,length(power))
        if(ncol(m)%%2L==0L) weights[length(weights)] <- 1
        power <- power*weights
        total <- sum(power)
        if(!is.finite(total)||total<=0) rep(NA_real_,length(power)) else power/total
      }
      sa <- spectrum(ma); sb <- spectrum(mb)
      add("normalised_spectrum_L1",0,if(anyNA(c(sa,sb))) NA_real_ else sum(abs(sa-sb)))
    } else {
      add("mean_curve_rmse",0,NA_real_)
      add("mean_lag1_correlation",NA_real_,NA_real_)
      add("normalised_spectrum_L1",0,NA_real_)
    }
  } else {
    dist <- function(v) { t <- table(v); if(!length(t)) return(numeric()); t/sum(t) }
    tv <- function(u,v) {
      if(!length(u)||!length(v)) return(NA_real_)
      keys <- union(names(u),names(v))
      x <- u[keys]; y <- v[keys]; x[is.na(x)]<-0; y[is.na(y)]<-0
      sum(abs(x-y))/2
    }
    transitions <- function(z) unlist(lapply(z,function(d) {
      if(nrow(d)<2L) return(character())
      vapply(seq_len(nrow(d)-1L),function(j) paste(as.integer(serialize(
        d$value[c(j,j+1L)],NULL,version=2)),collapse=","),character(1))
    }),use.names=FALSE)
    add("event_frequency_TV",0,tv(dist(a$value),dist(b$value)))
    for(label in union(unique(a$value),unique(b$value))) {
      add(paste0("event_time_KS:",label),0,
          ks(a$time[a$value==label],b$time[b$value==label]))
    }
    add("transition_frequency_TV",0,tv(dist(transitions(aa)),dist(transitions(bb))))
  }
  result <- analyse_pair(analyses,a,b)
  metric_table <- do.call(rbind,rows)
  if(is_aggregate_release(released)) {
    idx <- metric_table$metric %in% c("measurement_KS","subject_slope_KS",
      "mean_lag1_correlation","normalised_spectrum_L1")
    metric_table$released[idx] <- NA_real_
    metric_table$difference[idx] <- NA_real_
    metric_table$status[idx] <- "not_comparable_aggregate"
  }
  structure(list(metrics=metric_table,analyses=result,
    scope="Private descriptive audit; not covered by release privacy; not an anonymity certificate.",
    aggregate=is_aggregate_release(released)),class="la_evaluation")
}

#' Compare methods across repeated runs
#'
#' Runs user-supplied methods on the same input; records elapsed time, metrics,
#' analysis estimates, and failures. Does not rank incompatible privacy models.
#' This object is private and stores neither original data nor released records.
#' Each DP call consumes its own budget; this helper is not a privacy accountant.
#' @param x A la_data or la_panel.
#' @param methods Uniquely named list of functions x -> la_release.
#' @param repetitions Positive integer, default one.
#' @param analyses Analysis callbacks as in evaluate_release or evaluate_panel.
#' @param lags Integer lags used for panel cross-correlation audits only.
#' @return A list of run, metric and analysis tables. Panel comparisons additionally
#'   include cross_correlations and mean_curve_correlations; metrics are channelwise.
#' @export
#' @examples
#' x <- la_data(data.frame(id=rep(1:6,each=3),time=rep(1:3,6),value=1:18))
#' benchmark_methods(x,list(k2=function(z) anonymize_curves(z,2)))
benchmark_methods <- function(x, methods, repetitions=1L, analyses=list(),lags=0L) {
  x <- assert_longitudinal(x); scalar(repetitions,"repetitions",1,TRUE,FALSE)
  validate_analyses(analyses)
  if(inherits(x,"la_panel")) validate_panel_lags(lags,length(unique(x$data$time)))
  if(!is.list(methods)||!length(methods)||is.null(names(methods))||anyNA(names(methods))||
     any(!nzchar(names(methods)))||anyDuplicated(names(methods))||
     !all(vapply(methods,is.function,logical(1)))) stop("Provide named method functions.")
  runs <- list(); metrics <- list(); estimates <- list(); cross <- list(); mean_cross <- list(); z <- 0L
  for(nm in names(methods)) for(i in seq_len(repetitions)) {
    z <- z+1L; start <- proc.time()[["elapsed"]]
    call <- capture_call(if(inherits(x,"la_panel"))
      evaluate_panel(x,methods[[nm]](x),lags,analyses) else if(inherits(x,"la_event_problem"))
      evaluate_event_patterns(x,methods[[nm]](x),analyses) else evaluate_release(x,methods[[nm]](x),analyses))
    e <- call$value
    ok <- !nzchar(call$error)
    runs[[z]] <- data.frame(method=nm,repetition=i,elapsed=proc.time()[["elapsed"]]-start,
       status=if(!ok) "error" else if(length(call$warnings)) "warning" else "ok",
       message=paste(c(call$error,call$warnings)[nzchar(c(call$error,call$warnings))],collapse="; "))
    if(ok) {
      metrics[[length(metrics)+1L]] <- cbind(method=nm,repetition=i,
        if(inherits(x,"la_panel")) e$channel_metrics else e$metrics)
      if(inherits(x,"la_panel")) {
        cross[[length(cross)+1L]] <- cbind(method=nm,repetition=i,e$cross_correlations)
        mean_cross[[length(mean_cross)+1L]] <- cbind(method=nm,repetition=i,e$mean_curve_correlations)
      }
      if(nrow(e$analyses)) estimates[[length(estimates)+1L]] <-
        cbind(method=nm,repetition=i,e$analyses)
    }
  }
  result <- list(runs=do.call(rbind,runs),metrics=if(length(metrics)) do.call(rbind,metrics) else data.frame(),
       analyses=if(length(estimates)) do.call(rbind,estimates) else data.frame(),
       scope="Private benchmark. Repeated DP releases compose; elapsed times are local observations.")
  if(inherits(x,"la_panel")) {
    result$cross_correlations <- if(length(cross)) do.call(rbind,cross) else data.frame()
    result$mean_curve_correlations <- if(length(mean_cross)) do.call(rbind,mean_cross) else data.frame()
  }
  result
}

validate_analyses <- function(analyses) {
  if (!is.list(analyses) || (length(analyses) &&
      (is.null(names(analyses)) || anyNA(names(analyses)) || any(!nzchar(names(analyses))) ||
       anyDuplicated(names(analyses)) || !all(vapply(analyses,is.function,logical(1))))))
    stop("analyses must be a uniquely named list of functions.")
  invisible(analyses)
}
analyse_pair <- function(analyses,a,b) {
  validate_analyses(analyses)
  run <- function(fun,d) {
    call <- capture_call({
      v <- fun(d)
      if(!is.numeric(v)||length(v)!=1L||!is.finite(v)) stop("Expected one finite numeric estimate.")
      as.numeric(v)
    })
    list(value=if(nzchar(call$error)) NA_real_ else call$value,
         error=call$error,warnings=call$warnings)
  }
  result <- data.frame(analysis=character(),original=numeric(),released=numeric(),
                        difference=numeric(),status=character(),message=character())
  for(nm in names(analyses)) {
    av <- run(analyses[[nm]],a); bv <- run(analyses[[nm]],b)
    result <- rbind(result,data.frame(analysis=nm,original=av$value,released=bv$value,
      difference=bv$value-av$value,status=if(nzchar(paste0(av$error,bv$error))) "error" else
        if(length(c(av$warnings,bv$warnings))) "warning" else "ok",
      message=paste(c(av$error,bv$error,av$warnings,bv$warnings)[
        nzchar(c(av$error,bv$error,av$warnings,bv$warnings))],collapse="; ")))
  }
  result
}
