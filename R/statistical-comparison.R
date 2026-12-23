#' Analyse a between-group difference in longitudinal change
#'
#' Fits the same prespecified scientific model before and after release. This
#' routine does not correct uncertainty introduced by anonymisation or DP.
#' Consequently intervals on transformed data are calibration diagnostics until
#' independently justified; repeated group means are not new independent people.
#' @param data Long data frame with id, time, value and group (0/1).
#' @param model mixed for random intercept/slope REML, slopes for a Welch
#'   comparison of per-person slopes, or cluster_lm for the same mean contrast
#'   using working independence and a patient-cluster CR1 sandwich variance.
#' @param level Interval level.
#' @return Named estimate, se, df, lower, upper and p_value vector.
#' @export
analyse_trajectory_effect <- function(data,model=c("mixed","slopes","cluster_lm"),level=.95) {
  model <- match.arg(model); scalar(level,"level"); if(level>=1) stop("level must be < 1.")
  if(!is.data.frame(data)||!all(c("id","time","value","group") %in% names(data))||
    !nrow(data)||anyNA(data[c("id","time","value","group")])||
    !is.numeric(data$time)||!is.numeric(data$value)||any(!is.finite(c(data$time,data$value)))||
    !all(as.character(data$group) %in% c("0","1"))) stop("Require complete id/time/value/group data.")
  d <- data; d$id <- as.character(d$id); d$group <- factor(as.character(d$group),levels=c("0","1"))
  stats::contrasts(d$group)<-stats::contr.treatment(c("0","1"))
  parts <- split(d,d$id)
  if(any(vapply(parts,function(z) length(unique(z$group))!=1L,logical(1))))
    stop("group must be constant within every patient.")
  if(model=="mixed") {
    if(!requireNamespace("nlme",quietly=TRUE)) stop("Install nlme for mixed-model analysis.")
    fit <- nlme::lme(value~time*group,random=~time|id,data=d,method="REML",
      control=nlme::lmeControl(maxIter=100,msMaxIter=200))
    tab <- summary(fit)$tTable
    row <- tab["time:group1",]; estimate<-row["Value"]; se<-row["Std.Error"]; df<-row["DF"]
    p <- row["p-value"]
  } else if(model=="slopes") {
    z <- lapply(parts,function(p) {
      tt <- p$time-mean(p$time); denominator<-sum(tt^2)
      if(nrow(p)<2L||denominator==0) stop("Every patient needs distinct times for slope analysis.")
      c(slope=sum(tt*(p$value-mean(p$value)))/denominator,group=as.numeric(p$group[1])-1)
    })
    z<-do.call(rbind,z); a<-z[z[,"group"]==1,"slope"]; b<-z[z[,"group"]==0,"slope"]
    if(length(a)<2L||length(b)<2L) stop("Need at least two patients per arm.")
    va<-stats::var(a)/length(a); vb<-stats::var(b)/length(b)
    estimate<-mean(a)-mean(b); se<-sqrt(va+vb)
    if(se<=0||!is.finite(se)) stop("Cannot estimate positive between-patient slope uncertainty.")
    df<-(va+vb)^2/(va^2/(length(a)-1)+vb^2/(length(b)-1))
    p<-2*stats::pt(-abs(estimate/se),df)
  } else {
    fit<-stats::lm(value~time*group,data=d);design<-stats::model.matrix(fit)
    if(fit$rank<ncol(design)) stop("Mean model is rank deficient.")
    clusters<-length(parts);pcount<-ncol(design);nobs<-nrow(design)
    if(clusters<=2L||nobs<=pcount) stop("Insufficient independent clusters.")
    scores<-rowsum(design*stats::residuals(fit),d$id,reorder=FALSE)
    bread<-solve(crossprod(design))
    correction<-clusters/(clusters-1)*(nobs-1)/(nobs-pcount)
    covariance<-correction*bread%*%crossprod(scores)%*%bread
    index<-match("time:group1",colnames(design));estimate<-stats::coef(fit)[index]
    se<-sqrt(covariance[index,index]);df<-clusters-2L
    if(!is.finite(se)||se<=0) stop("Cluster variance is not positive.")
    p<-2*stats::pt(-abs(estimate/se),df)
  }
  width<-stats::qt((1+level)/2,df)*se
  answer<-c(estimate=unname(estimate),se=unname(se),df=unname(df),
    lower=unname(estimate-width),upper=unname(estimate+width),p_value=unname(p))
  if(any(!is.finite(answer))) stop("Non-finite statistical analysis.")
  answer
}

#' Fit external flexsynth on whole longitudinal units
#'
#' Explicit adapter to the installed external package, with no replacement or
#' fallback generator. DP parameters must be supplied by dp_control in that
#' package; the full input domain/row cap is the caller's responsibility. The
#' external result contains private metadata and is a PRIVATE study object here.
#' Track A pooling can be evaluated with the external package's own function.
#' DP pooling is explicitly unsupported by flexsynth 0.2.1 and is not invented.
#' @param data Canonical long data frame, including any analysis covariates.
#' @param m Number of synthetic datasets.
#' @param privacy NULL or external flexsynth dp_control.
#' @param seed Private simulation seed, never a public real-release seed.
#' @param tuning NULL or external synth_control.
#' @return Actual external synth_result; never publish the full study object.
#' @export
synthesize_flexsynth <- function(data,m=5L,privacy=NULL,seed=NULL,tuning=NULL) {
  if(!requireNamespace("flexsynth",quietly=TRUE)) stop("Install optional flexsynth; no fallback is used.")
  scalar(m,"m",1,TRUE,FALSE)
  if(!is.data.frame(data)||!all(c("id","visit") %in% names(data)))
    stop("Require explicit id and ordered visit columns.")
  if(anyNA(data[c("id","visit")])||anyDuplicated(data[c("id","visit")])) stop("Invalid visit keys.")
  data <- data[order(data$id,data$visit),,drop=FALSE]
  if(is.null(tuning)) tuning<-flexsynth::synth_control()
  flexsynth::synth(data,structure=~id/visit,m=m,privacy=privacy,seed=seed,tuning=tuning)
}

#' Compare downstream inference on independently generated cohorts
#'
#' The output is a PRIVATE simulation study. Methods receive one common data
#' frame and must return either long data or an already combined named analysis
#' vector. Independent outer RNG streams keep cohorts unchanged by method order.
#' Failures and warnings remain explicit. Naive transformed-data intervals are
#' evaluated as supplied, not endorsed. Repeated synthetic fits must be combined
#' inside the method callback; do not concatenate people or multiply sample size.
#' @param generator Function taking cohort index and returning data frame.
#' @param methods Named list of callbacks, excluding reserved name original.
#' @param analysis Callback returning named estimate,se,lower,upper,p_value.
#' @param truth Known scalar population estimand.
#' @param repetitions Number of independent cohorts.
#' @param seed Private simulation seed.
#' @param alpha Nominal test size and interval noncoverage.
#' @return List with cohort estimates, run logs and summary.
#' @export
compare_statistical_analyses <- function(generator,methods,analysis,truth,
                                       repetitions=100L,seed=20261118L,alpha=.05) {
  if(!is.function(generator)||!is.function(analysis)) stop("Require generator and analysis functions.")
  check_functions(methods,"methods"); if("original" %in% names(methods)) stop("original is reserved.")
  scalar(truth,"truth",-Inf); scalar(repetitions,"repetitions",2,TRUE,FALSE)
  scalar(seed,"seed",0,TRUE,FALSE); if(seed>.Machine$integer.max) stop("Seed exceeds integer range.")
  scalar(alpha,"alpha"); if(alpha>=1) stop("alpha must be < 1.")
  la_preserve_rng()
  set.seed(seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
  streams<-vector("list",repetitions);streams[[1]]<-rngtools::RNGseed()
  for(i in 2:repetitions) streams[[i]]<-parallel::nextRNGStream(streams[[i-1]])
  names_all<-c("original",names(methods)); method_index<-match(names_all,sort(names_all))
  estimates<-list(); logs<-list()
  for(i in seq_len(repetitions)) {
    rngtools::RNGseed(streams[[i]])
    generated<-capture_call(generator(i))
    for(j in seq_along(names_all)) {
      nm<-names_all[j]; rstream<-streams[[i]]
      for(z in seq_len(method_index[j])) rstream<-parallel::nextRNGSubStream(rstream)
      rngtools::RNGseed(rstream)
      begin<-proc.time()[["elapsed"]]
      call<-if(nzchar(generated$error)) generated else capture_call({
        value<-if(nm=="original") generated$value else methods[[nm]](generated$value)
        v<-if(is.data.frame(value)) analysis(value) else value
        required<-c("estimate","se","lower","upper","p_value")
        if(!is.numeric(v)||is.complex(v)||is.null(names(v))||anyDuplicated(names(v))||
          !all(required %in% names(v))||!is.finite(v["estimate"])) stop("Invalid analysis result.")
        # A point estimate may remain useful when a method cannot supply valid
        # intervals. Missing inferential fields are reported, never filled in.
        if(any(!is.na(v[required]) & !is.finite(v[required]))) stop("Infinite analysis result.")
        if(!is.na(v["se"]) && v["se"]<0) stop("Negative standard error.")
        if(!anyNA(v[c("lower","upper")]) && v["lower"]>v["upper"]) stop("Reversed interval.")
        if(!is.na(v["p_value"]) && (v["p_value"]<0||v["p_value"]>1)) stop("Invalid p value.")
        v[required]
      })
      failed<-nzchar(call$error); warning_text<-unique(c(generated$warnings,call$warnings))
      logs[[length(logs)+1L]]<-data.frame(cohort=i,method=nm,
        status=if(failed) "error" else if(length(warning_text)) "warning" else "ok",
        message=paste(c(call$error,warning_text)[nzchar(c(call$error,warning_text))],collapse="; "),
        elapsed=proc.time()[["elapsed"]]-begin)
      v<-if(failed) rep(NA_real_,5) else as.numeric(call$value)
      estimates[[length(estimates)+1L]]<-data.frame(cohort=i,method=nm,truth=truth,
        estimate=v[1],se=v[2],lower=v[3],upper=v[4],p_value=v[5])
    }
  }
  e<-do.call(rbind,estimates); l<-do.call(rbind,logs)
  wilson<-function(success,total) {
    if(!total) return(c(lower=NA_real_,upper=NA_real_))
    z<-stats::qnorm(.975);p<-success/total;denom<-1+z^2/total
    center<-(p+z^2/(2*total))/denom
    half<-z*sqrt(p*(1-p)/total+z^2/(4*total^2))/denom
    c(lower=center-half,upper=center+half)
  }
  summary<-do.call(rbind,lapply(split(e,e$method),function(d) {
    error<-d$estimate-d$truth; okay<-is.finite(error)
    intervals<-!is.na(d$lower)&!is.na(d$upper); tests<-!is.na(d$p_value)
    coverage<-if(any(intervals)) mean(d$lower[intervals]<=truth & truth<=d$upper[intervals]) else NA_real_
    rejection<-if(any(tests)) mean(d$p_value[tests]<alpha) else NA_real_
    ci<-wilson(sum(d$lower[intervals]<=truth & truth<=d$upper[intervals]),sum(intervals))
    ri<-wilson(sum(d$p_value[tests]<alpha),sum(tests))
    mean_na<-function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
    data.frame(method=d$method[1],attempted=nrow(d),estimated=sum(okay),intervals=sum(intervals),tests=sum(tests),
      failed=sum(l$status[l$method==d$method[1]]=="error"),warned=sum(l$status[l$method==d$method[1]]=="warning"),
      bias=mean_na(error),rmse=sqrt(mean_na(error^2)),empirical_sd=stats::sd(d$estimate,na.rm=TRUE),
      bias_mcse=if(sum(okay)>1) stats::sd(error[okay])/sqrt(sum(okay)) else NA_real_,
      mean_reported_se=mean_na(d$se),coverage=coverage,
      coverage_mcse=if(any(intervals)) sqrt(coverage*(1-coverage)/sum(intervals)) else NA_real_,
      coverage_lower=ci[1],coverage_upper=ci[2],
      mean_interval_width=mean_na(d$upper-d$lower),rejection_rate=rejection,
      rejection_mcse=if(any(tests)) sqrt(rejection*(1-rejection)/sum(tests)) else NA_real_,
      rejection_lower=ri[1],rejection_upper=ri[2],
      test_interpretation=if(truth==0) "type_I_error" else "power")
  }))
  list(estimates=e,runs=l,summary=summary,settings=list(truth=truth,repetitions=repetitions,seed=seed,alpha=alpha),
    scope="PRIVATE simulation; cohort-level replication; supplied intervals are tested, not certified; privacy models differ")
}
