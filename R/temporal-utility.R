#' Describe dependence over multiple real time intervals
#'
#' Numeric within-person pairs are assigned to public elapsed-time bins. Reports
#' semivariograms and pooled within-person-centred pair correlation, not an ACF
#' invented by interpolation. Pairs and represented people accompany every bin.
#' @param x Numeric la_data or individual la_release.
#' @param breaks Public finite increasing nonnegative time-bin boundaries.
#' @param max_pairs Finite allocation guard across the cohort.
#' @return Private bin-level table; empty or degenerate bins have NA metrics.
#' @export
temporal_dependence <- function(x,breaks,max_pairs=1e6) {
  d<-if(inherits(x,"la_data")) assert_data(x,c("regular","irregular"))$data else {
    r<-la_individual_audit_release(x)
    if(r$type=="events"||is_aggregate_release(r)) stop("Require individual numeric histories.")
    r$data
  }
  check_grid(breaks);if(length(breaks)<2||min(breaks)<0) stop("Declare at least two nonnegative time boundaries.")
  scalar(max_pairs,"max_pairs",1,TRUE,FALSE)
  parts<-split(d,d$id);count<-sum(vapply(parts,function(p) nrow(p)*(nrow(p)-1)/2,numeric(1)))
  if(count>max_pairs) stop("Pair budget exceeded; choose an explicit subsampling design externally.")
  pairs<-lapply(parts,function(p) {
    if(nrow(p)<2) return(NULL)
    ij<-utils::combn(nrow(p),2);mean<-mean(p$value)
    data.frame(id=p$id[1],dt=p$time[ij[2,]]-p$time[ij[1,]],
      a=p$value[ij[1,]]-mean,b=p$value[ij[2,]]-mean,
      semivariance=(p$value[ij[2,]]-p$value[ij[1,]])^2/2)
  });pairs<-do.call(rbind,pairs)
  do.call(rbind,lapply(seq_len(length(breaks)-1L),function(i) {
    p<-if(is.null(pairs)) NULL else pairs[pairs$dt>breaks[i]&pairs$dt<=breaks[i+1],,drop=FALSE]
    n<-if(is.null(p)) 0L else nrow(p)
    correlation<-if(n>1&&stats::sd(p$a)>0&&stats::sd(p$b)>0) stats::cor(p$a,p$b) else NA_real_
    data.frame(lower=breaks[i],upper=breaks[i+1],pairs=n,
      subjects=if(n) length(unique(p$id)) else 0L,
      semivariance=if(n) mean(p$semivariance) else NA_real_,
      centred_pair_correlation=correlation,status=if(n) "observed_pairs" else "empty_bin")
  }))
}

#' Extract nonlinear individual trajectory features on actual observation times
#' @param x Numeric la_data or individual numeric la_release.
#' @return Private person-level quadratic coefficient, linear residual variation,
#'   slope-change magnitude/time and observed support; no change-point test.
#' @export
trajectory_features <- function(x) {
  if(inherits(x,"la_data")) x<-assert_data(x,c("regular","irregular")) else {
    x<-la_individual_audit_release(x);if(x$type=="events"||is_aggregate_release(x)) stop("Require numeric individual curves.")
  }
  do.call(rbind,lapply(split(x$data,x$data$id),function(p) {
    t<-p$time-mean(p$time);n<-nrow(p)
    linear<-if(n>=2) stats::lm.fit(cbind(1,t),p$value) else NULL
    quadratic<-if(n>=3) stats::lm.fit(cbind(1,t,t^2),p$value)$coefficients[3] else NA_real_
    change<-if(n>=3) diff(diff(p$value)/diff(p$time)) else numeric()
    peak<-if(length(change)) which.max(abs(change)) else NA_integer_
    data.frame(id=p$id[1],observations=n,start=min(p$time),end=max(p$time),
      quadratic=quadratic,linear_residual_variance=if(n>2) sum(linear$residuals^2)/(n-2) else NA_real_,
      slope_change=if(length(change)) max(abs(change)) else NA_real_,
      slope_change_time=if(length(change)) p$time[peak+1L] else NA_real_)
  }))
}

#' Audit associations in the longitudinal observation process
#'
#' Correlations describe observed visit processes, not causal effects or a test
#' that missing observations are MAR. Dropout means observed last time below the
#' declared horizon minus a public grace period, not a clinical dropout diagnosis.
#' @param x Numeric la_data or numeric individual release.
#' @param horizon Public end of follow-up.
#' @param grace Nonnegative administrative end tolerance.
#' @return Private associations of counts/gaps/end observation with observed values.
#' @export
observation_process <- function(x,horizon,grace=0) {
  if(inherits(x,"la_data")) x<-assert_data(x,c("regular","irregular")) else {
    x<-la_individual_audit_release(x);if(x$type=="events"||is_aggregate_release(x)) stop("Require numeric individual histories.")
  }
  scalar(horizon,"horizon");scalar(grace,"grace",0,strict=FALSE)
  if(any(x$data$time>horizon)) stop("Horizon must cover observed times.")
  parts<-split(x$data,x$data$id)
  if(!length(parts)) stop("No observed numeric histories.")
  z<-do.call(rbind,lapply(parts,function(p) data.frame(id=p$id[1],count=nrow(p),
    mean=mean(p$value),last=utils::tail(p$value,1),end=max(p$time),
    early_end=as.numeric(max(p$time)<horizon-grace))))
  cor<-function(a,b) if(length(a)>1&&stats::sd(a)>0&&stats::sd(b)>0) stats::cor(a,b) else NA_real_
  gap<-unlist(lapply(parts,function(p) diff(p$time)),use.names=FALSE)
  state<-unlist(lapply(parts,function(p) utils::head(p$value,-1)),use.names=FALSE)
  list(summary=c(count_value_correlation=cor(z$count,z$mean),
    gap_previous_value_correlation=cor(gap,state),
    end_last_value_correlation=cor(z$end,z$last),
    early_end_fraction=mean(z$early_end),
    early_end_last_value_correlation=cor(z$early_end,z$last)),subjects=z,
    scope="PRIVATE observed associations only; no MAR or causal interpretation; early end is an operational definition.")
}

#' Describe state residence, transitions and first passage
#'
#' Requires an explicit state-process interpretation: last observed state holds
#' until the next change or public horizon. Do not apply to arbitrary event labels.
#' Complete subjects include empty histories only when an initial state is given.
#' @param x Events la_data.
#' @param subjects Complete character person identifiers.
#' @param horizon Public follow-up end, covering all observations.
#' @param initial_state Public state at time zero; NULL requires a record at zero.
#' @param target Optional first-passage target state.
#' @return Private transitions, residence intervals and person endpoint table.
#' @export
event_dynamics <- function(x,subjects,horizon,initial_state=NULL,target=NULL) {
  x<-assert_data(x,"events");scalar(horizon,"horizon")
  subjects<-as.character(subjects)
  if(!length(subjects)||anyNA(subjects)||any(!nzchar(subjects))||anyDuplicated(subjects)||
     !all(x$data$id %in% subjects)||any(x$data$time<0|x$data$time>horizon)) stop("Invalid roster or follow-up support.")
  if(!is.null(initial_state)&&(!is.character(initial_state)||length(initial_state)!=1||is.na(initial_state)||!nzchar(initial_state))) stop("Declare a single initial state.")
  if(!is.null(target)&&(!is.character(target)||length(target)!=1||is.na(target)||!nzchar(target))) stop("Declare one target state.")
  intervals<-transitions<-endpoints<-list()
  for(id in subjects) {
    p<-x$data[x$data$id==id,,drop=FALSE]
    if(!nrow(p)||p$time[1]>0) {
      if(is.null(initial_state)) stop("Initial state at zero required for every person, including empty histories.")
      p<-rbind(data.frame(id=id,time=0,value=initial_state),p)
    }
    if(!is.null(initial_state)&&p$time[1]==0&&p$value[1]!=initial_state) stop("Initial state conflicts with observation at zero.")
    keep<-c(TRUE,utils::tail(p$value,-1)!=utils::head(p$value,-1));p<-p[keep,,drop=FALSE]
    stop<-c(utils::tail(p$time,-1),horizon)
    intervals[[id]]<-data.frame(id=id,state=p$value,start=p$time,end=stop,duration=stop-p$time,
      censored=c(rep(FALSE,nrow(p)-1),TRUE))
    if(nrow(p)>1) transitions[[id]]<-data.frame(id=id,from=utils::head(p$value,-1),
      to=utils::tail(p$value,-1),time=utils::tail(p$time,-1))
    if(!is.null(target)) {
      hit<-p$time[p$value==target]
      endpoints[[id]]<-data.frame(id=id,duration=if(length(hit)) min(hit) else horizon,event=length(hit)>0)
    }
  }
  residence<-do.call(rbind,intervals);tr<-if(length(transitions)) do.call(rbind,transitions) else
    data.frame(id=character(),from=character(),to=character(),time=numeric())
  counts<-if(nrow(tr)) as.data.frame(table(from=tr$from,to=tr$to),stringsAsFactors=FALSE) else data.frame(from=character(),to=character(),Freq=integer())
  if(nrow(counts)) {
    counts$probability<-counts$Freq/stats::ave(counts$Freq,counts$from,FUN=sum)
    exposure<-tapply(residence$duration,residence$state,sum)
    counts$rate<-counts$Freq/as.numeric(exposure[counts$from])
  }
  list(transitions=counts,residence=residence,endpoints=if(length(endpoints)) do.call(rbind,endpoints) else NULL,
    scope="PRIVATE last-state-carried-forward state-process interpretation; last residence interval right censored; no midpoint conversion.")
}

#' Fit a first-passage Cox analysis with person-level treatment
#' @param endpoints Data frame id,duration,event,group; positive duration, group 0/1.
#' @return Estimate, standard error and nominal normal interval for log hazard ratio.
#' @export
analyse_first_passage <- function(endpoints) {
  if(!requireNamespace("survival",quietly=TRUE)) stop("Install survival.")
  d<-endpoints
  if(!is.data.frame(d)||!all(c("id","duration","event","group") %in% names(d))||
     anyNA(d)||anyDuplicated(d$id)||!nrow(d)||!is.numeric(d$duration)||any(!is.finite(d$duration))||
     any(d$duration<=0)||!all(d$event %in% c(0,1))||!all(d$group %in% c(0,1))) stop("Invalid person-level first-passage analysis data.")
  fit<-survival::coxph(survival::Surv(duration,event)~group,data=d,ties="efron")
  estimate<-unname(stats::coef(fit)[1]);se<-sqrt(stats::vcov(fit)[1,1])
  if(!all(is.finite(c(estimate,se)))||se<=0) stop("Non-estimable first-passage effect.")
  c(estimate=estimate,se=se,lower=estimate-stats::qnorm(.975)*se,
    upper=estimate+stats::qnorm(.975)*se,p_value=2*stats::pnorm(-abs(estimate/se)))
}

#' Fit longitudinal mean and random-slope variance reference analyses
#'
#' Both nlminb and BFGS fit the same REML model on centred, scaled time.
#' The highest-likelihood converged candidate must also pass an independently
#' evaluated covariance score check. Optimizer failures remain in diagnostics.
#' Boundary covariance fits are flagged, not silently interpreted as regular.
#' @param data Canonical numeric data frame id,time,value,group.
#' @return Fixed interaction estimate/interval, REML covariance in original
#'   time units, and optimizer, score, Hessian and boundary diagnostics.
#' @export
analyse_longitudinal_model <- function(data) {
  if(!requireNamespace("nlme",quietly=TRUE)) stop("Install nlme.")
  if(!is.data.frame(data)||!all(c("id","time","value","group") %in% names(data))||
     anyNA(data[c("id","time","value","group")])||!all(data$group %in% c(0,1))||
     !is.numeric(data$time)||!is.numeric(data$value)||any(!is.finite(c(data$time,data$value)))) stop("Invalid longitudinal analysis frame.")
  if(length(unique(data$group))!=2L||length(unique(data$id))<6L||
     any(vapply(split(data$group,data$id),function(v) length(unique(v))!=1L,logical(1)))) stop("Require both groups and stable person-level treatment.")
  if(any(vapply(split(data$time,data$id),function(v) length(unique(v))<3L,logical(1)))) stop("Require at least three distinct times per person.")
  center<-mean(range(data$time));scale<-diff(range(data$time))/2
  if(!is.finite(scale)||scale<=0) stop("Non-varying time.")
  data$scaled_time<-(data$time-center)/scale
  data$group<-factor(data$group,levels=0:1);stats::contrasts(data$group)<-stats::contr.treatment(c("0","1"))
  parts<-lapply(split(data,data$id),function(p) {
    z<-cbind(1,p$scaled_time);g<-as.integer(p$group[1])-1L
    map<-cbind(diag(2),g*diag(2))
    list(n=nrow(p),zz=crossprod(z),zy=drop(crossprod(z,p$value)),yy=sum(p$value^2),map=map)
  })
  aa<-vapply(parts,function(p) p$zz[1,1],numeric(1));bb<-vapply(parts,function(p) p$zz[1,2],numeric(1))
  cc<-vapply(parts,function(p) p$zz[2,2],numeric(1));uu<-vapply(parts,function(p) p$zy[1],numeric(1))
  vv<-vapply(parts,function(p) p$zy[2],numeric(1));ys<-vapply(parts,`[[`,numeric(1),"yy")
  treated<-vapply(parts,function(p) p$map[1,3]==1,logical(1));total_n<-sum(aa)
  objective<-function(theta) {
    sigma2<-exp(theta[1]);r<-tanh(theta[4]);v<-exp(theta[2:3]);off<-r*sqrt(prod(v));detD<-prod(v)*(1-r^2)
    if(!all(is.finite(c(sigma2,v,detD)))||min(sigma2,detD)<=0) return(1e100)
    a<-v[2]/detD+aa/sigma2;b<--off/detD+bb/sigma2;c<-v[1]/detD+cc/sigma2
    determinant<-a*c-b*b
    if(any(!is.finite(determinant))||any(determinant<=0)) return(1e100)
    w11<-c/determinant;w12<--b/determinant;w22<-a/determinant
    A<-aa/sigma2-(aa^2*w11+2*aa*bb*w12+bb^2*w22)/sigma2^2
    B<-bb/sigma2-(aa*bb*w11+(aa*cc+bb^2)*w12+bb*cc*w22)/sigma2^2
    C<-cc/sigma2-(bb^2*w11+2*bb*cc*w12+cc^2*w22)/sigma2^2
    U<-uu/sigma2-((aa*w11+bb*w12)*uu+(aa*w12+bb*w22)*vv)/sigma2^2
    V<-vv/sigma2-((bb*w11+cc*w12)*uu+(bb*w12+cc*w22)*vv)/sigma2^2
    all<-matrix(c(sum(A),sum(B),sum(B),sum(C)),2)
    one<-matrix(c(sum(A[treated]),sum(B[treated]),sum(B[treated]),sum(C[treated])),2)
    xx<-rbind(cbind(all,one),cbind(one,one));xy<-c(sum(U),sum(V),sum(U[treated]),sum(V[treated]))
    ch<-tryCatch(chol(xx),error=function(e) NULL);if(is.null(ch)) return(1e100)
    yy<-sum(ys/sigma2-(w11*uu^2+2*w12*uu*vv+w22*vv^2)/sigma2^2)
    ld<-total_n*log(sigma2)+length(parts)*log(detD)+sum(log(determinant))
    (ld+2*sum(log(diag(ch)))+yy-sum(xy*solve(xx,xy)))/2
  }
  candidates<-list();attempts<-list()
  for(optimizer in c("nlminb","optim")) {
    warnings<-character()
    fit<-tryCatch(withCallingHandlers(nlme::lme(value~scaled_time*group,random=~scaled_time|id,data=data,method="REML",
      control=nlme::lmeControl(maxIter=200,msMaxIter=400,msMaxEval=1000,opt=optimizer,optimMethod="BFGS")),
      warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=identity)
    good<-!inherits(fit,"error")&&!length(warnings)
    attempts[[optimizer]]<-data.frame(optimizer=optimizer,converged=good,
      log_likelihood=if(good) as.numeric(stats::logLik(fit)) else NA_real_,
      message=if(inherits(fit,"error")) conditionMessage(fit) else paste(warnings,collapse="; "))
    if(good) candidates[[optimizer]]<-fit
  }
  attempts<-do.call(rbind,attempts);rownames(attempts)<-NULL
  if(!length(candidates)) stop(paste("Both REML optimizers failed:",paste(attempts$message,collapse=" | ")))
  ordering<-order(vapply(candidates,function(f) as.numeric(stats::logLik(f)),numeric(1)),decreasing=TRUE)
  selected<-NULL
  for(at in ordering) {
    fit<-candidates[[at]];D<-as.matrix(nlme::getVarCov(fit,type="random.effects"))
    correlation<-D[1,2]/sqrt(D[1,1]*D[2,2]);correlation<-max(-1+1e-10,min(1-1e-10,correlation))
    theta<-c(log(fit$sigma^2),log(diag(D)),atanh(correlation));h<-1e-4
    step<-diag(h,4);gradient<-vapply(1:4,function(j) (objective(theta+step[,j])-objective(theta-step[,j]))/(2*h),numeric(1))
    score<-max(abs(gradient))/length(parts)
    if(is.finite(score)&&score<=1e-3) {selected<-at;break}
  }
  if(is.null(selected)) stop("Converged optimizers failed independent REML covariance score check.")
  hessian<-matrix(0,4,4);base<-objective(theta)
  for(i in 1:4) for(j in i:4) {
    v<-if(i==j) (objective(theta+step[,i])-2*base+objective(theta-step[,i]))/h^2 else
      (objective(theta+step[,i]+step[,j])-objective(theta+step[,i]-step[,j])-objective(theta-step[,i]+step[,j])+objective(theta-step[,i]-step[,j]))/(4*h^2)
    hessian[i,j]<-hessian[j,i]<-v
  }
  eigenvalues<-eigen(hessian,symmetric=TRUE,only.values=TRUE)$values
  tab<-summary(fit)$tTable["scaled_time:group1",];estimate<-unname(tab["Value"])/scale;se<-unname(tab["Std.Error"])/scale
  width<-stats::qt(.975,tab["DF"])*se
  transform<-matrix(c(1,0,-center/scale,1/scale),2)
  covariance<-transform%*%D%*%t(transform)
  boundary<-min(diag(D))/fit$sigma^2<1e-6||abs(correlation)>.9999
  list(fixed=c(estimate=estimate,se=se,lower=estimate-width,upper=estimate+width,p_value=unname(tab["p-value"])),
    random_intercept_variance=covariance[1,1],random_slope_variance=covariance[2,2],
    intercept_slope_covariance=covariance[1,2],residual_variance=fit$sigma^2,
    diagnostics=list(optimizer=names(candidates)[selected],attempts=attempts,
      score_per_person=score,covariance_objective=base,score_vector=gradient,hessian_min_eigenvalue=min(eigenvalues),boundary=boundary,
      covariance_hessian_positive=min(eigenvalues)>0,time_center=center,time_scale=scale),
    scope="Naive transformed-data REML diagnostic; intervals need outer-cohort calibration; no correction for anonymisation dependence.")
}

#' Bound state residence in generalized retained histories
#'
#' Computes exact finite-grid extrema of residence in a declared target state
#' over public hierarchy descendants and time intervals with chronological order.
#' The last retained state holds to horizon. Suppressed transitions are NOT
#' recovered: bounds describe the released retained-log interpretation, not
#' identification bounds for unobserved original histories.
#' @param x Hierarchy-coded sequence object with complete subjects.
#' @param state,time Names of state and time hierarchies/QIDs.
#' @param target Public target state leaf.
#' @param time_bounds Public leaf code,lower,upper table for the time hierarchy.
#' @param horizon Public follow-up end.
#' @param initial_state Public state at zero before the first retained event.
#' @return Private per-person minimum/maximum retained-log residence.
#' @export
generalized_residence_bounds <- function(x,state,time,target,time_bounds,horizon,initial_state) {
  scalar(horizon,"horizon")
  if(!is.list(x)||is.null(x$hierarchies[[state]])||is.null(x$hierarchies[[time]])||
     !all(c('id','position',state,time) %in% names(x$data))||is.null(x$subjects$id)) stop("Require generalized state/time histories and complete roster.")
  hs<-generalization_hierarchy(x$hierarchies[[state]]$edges);ht<-generalization_hierarchy(x$hierarchies[[time]]$edges)
  if(!target %in% hs$leaves||!initial_state %in% hs$leaves||length(target)!=1||length(initial_state)!=1) stop("Declare single public target and initial leaves.")
  if(!is.data.frame(time_bounds)||!all(c('code','lower','upper') %in% names(time_bounds))||anyNA(time_bounds)||
     anyDuplicated(time_bounds$code)||!setequal(as.character(time_bounds$code),ht$leaves)||
     !is.numeric(time_bounds$lower)||!is.numeric(time_bounds$upper)||
     any(!is.finite(c(time_bounds$lower,time_bounds$upper)))||any(time_bounds$lower<0|time_bounds$upper>horizon|time_bounds$lower>time_bounds$upper)) stop("Complete finite public time bounds required.")
  tb<-lapply(ht$descendants,function(leaves) {at<-match(leaves,time_bounds$code);c(min(time_bounds$lower[at]),max(time_bounds$upper[at]))})
  grid<-sort(unique(c(0,horizon,time_bounds$lower,time_bounds$upper)))
  do.call(rbind,lapply(as.character(x$subjects$id),function(id) {
    p<-x$data[x$data$id==id,,drop=FALSE];p<-p[order(p$position),]
    if(!all(as.character(p[[state]]) %in% names(hs$descendants))||!all(as.character(p[[time]]) %in% names(tb))) stop("Unknown generalized code.")
    states<-c(list(initial_state),unname(hs$descendants[as.character(p[[state]])]))
    windows<-c(list(c(0,0)),unname(tb[as.character(p[[time]])]))
    solve<-function(maximum) {
      weights<-vapply(states,function(s) if(maximum) as.numeric(target %in% s) else as.numeric(length(s)==1&&s==target),numeric(1))
      future<-rep(if(maximum) -Inf else Inf,length(grid));future[length(grid)]<-0
      allowed_next<-which(grid==horizon)
      for(j in rev(seq_along(states))) {
        at<-which(grid>=windows[[j]][1]&grid<=windows[[j]][2]);current<-rep(if(maximum) -Inf else Inf,length(grid))
        for(k in at) {
          nexts<-allowed_next[grid[allowed_next]>=grid[k]]
          if(length(nexts)) {
            values<-weights[j]*(grid[nexts]-grid[k])+future[nexts]
            current[k]<-if(maximum) max(values) else min(values)
          }
        }
        future<-current;allowed_next<-at
      }
      future[grid==0]
    }
    a<-solve(FALSE);b<-solve(TRUE)
    if(!all(is.finite(c(a,b)))) stop("Infeasible chronological time intervals.")
    data.frame(id=id,lower=a,upper=b,width=b-a,
      scope="Retained-log residence bounds; suppressed original changes not recovered")
  }))
}
